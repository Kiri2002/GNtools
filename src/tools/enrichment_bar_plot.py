# enrichment_bar_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Enrichment Bar Plot: horizontal -log10(p-value) bars for enrichment result
# tables (TBtools Barplot port, rendered with matplotlib as a PNG).

import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

_GRAPH_MODES = ("Normal", "TextOnLeft", "BarOnLeft")


def _read_table(path):
    with open(path, "r", encoding="utf-8", errors="replace") as reader:
        lines = [line.rstrip("\n") for line in reader if line.strip()]
    if not lines:
        raise ValueError("The enrichment table is empty.")
    header = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:]]
    return header, rows


def enrichment_bar_plot(table_path, out_png, term_col="GO_Name",
                        class_col="Class", pvalue_col="P_value",
                        xlab="-log10(P-value)", ylab="GO Term",
                        max_terms=0, value_format="0.00",
                        graph_mode="Normal", width=600, height=None,
                        log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Enrichment table not found: {table_path}")
    if graph_mode not in _GRAPH_MODES:
        raise ValueError(
            f"Unknown graph mode {graph_mode!r}; expected one of "
            f"{', '.join(_GRAPH_MODES)}."
        )
    try:
        max_terms = int(max_terms)
    except (TypeError, ValueError):
        raise ValueError("Max terms must be an integer.") from None
    if max_terms < 0:
        raise ValueError("Max terms must not be negative.")

    header, rows = _read_table(table_path)
    for column in (term_col, pvalue_col):
        if column not in header:
            raise ValueError(f"Column not found in the table: {column}")
    has_class = class_col in header
    term_index = header.index(term_col)
    pvalue_index = header.index(pvalue_col)
    class_index = header.index(class_col) if has_class else None

    parsed = []
    for row in rows:
        if len(row) <= max(term_index, pvalue_index):
            continue
        try:
            p_value = float(row[pvalue_index])
        except ValueError:
            continue
        parsed.append({
            "term": row[term_index],
            "p": p_value,
            "class": row[class_index] if class_index is not None else "",
        })
    if not parsed:
        raise ValueError("No numeric p-values were found in the table.")

    parsed.sort(key=lambda item: item["p"])
    if max_terms and len(parsed) >= max_terms:
        cutoff = parsed[max_terms - 1]["p"]
        parsed = [item for item in parsed if item["p"] <= cutoff]
        parsed = parsed[:max_terms]

    positive = [item["p"] for item in parsed if item["p"] > 0]
    min_positive = min(positive) if positive else None
    for item in parsed:
        if item["p"] > 0:
            item["score"] = -math.log10(item["p"])
        elif min_positive is not None:
            item["score"] = -math.log10(min_positive / 10.0)
        else:
            item["score"] = 0.0

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    classes = []
    for item in parsed:
        if item["class"] not in classes:
            classes.append(item["class"])
    palette = plt.get_cmap("tab10").colors
    class_colors = {
        value: palette[index % len(palette)]
        for index, value in enumerate(classes)
    }

    count = len(parsed)
    figure_height = max(3.0, 16 * count / 150.0) if height is None else height / 150.0
    figure, axes = plt.subplots(
        figsize=(max(5.0, width / 150.0), figure_height)
    )
    positions = list(range(count))
    scores = [item["score"] for item in parsed]
    colors = [class_colors[item["class"]] for item in parsed]
    axes.barh(positions, scores, color=colors, height=0.7)
    axes.set_yticks(positions)
    axes.set_yticklabels([item["term"] for item in parsed], fontsize=6)
    axes.invert_yaxis()
    axes.set_xlim(0.0, max(scores) * 1.1 if scores else 1.0)
    if graph_mode == "BarOnLeft":
        axes.invert_xaxis()
    axes.set_xlabel(xlab)
    axes.set_ylabel(ylab)
    axes.set_title("Enrichment bar plot")
    if len(classes) > 1 or (classes and classes[0]):
        handles = [
            plt.Rectangle((0, 0), 1, 1, color=class_colors[value])
            for value in classes
        ]
        axes.legend(handles, classes, fontsize=6, title="Class",
                    loc="lower right")
    axes.grid(True, axis="x", alpha=0.3)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[EnrichBar] Plotted {count} term(s) -> {out_png}")
    return {
        "out_path": out_png,
        "terms": count,
        "max_terms": max_terms,
        "graph_mode": graph_mode,
        "classes": len(classes),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class EnrichmentBarPlotController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.term_entry = self.builder.get_object("term_entry")
        self.class_entry = self.builder.get_object("class_entry")
        self.pvalue_entry = self.builder.get_object("pvalue_entry")
        self.xlab_entry = self.builder.get_object("xlab_entry")
        self.ylab_entry = self.builder.get_object("ylab_entry")
        self.max_terms_spin = self.builder.get_object("max_terms_spin")
        self.value_format_entry = self.builder.get_object("value_format_entry")
        self.mode_combo = self.builder.get_object("mode_combo")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Enrichment Result Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Bar Plot PNG",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        table_path = self.input_entry.get_text().strip()
        if not table_path or not os.path.isfile(table_path):
            self._append_log("[EnrichBar] Error: set a valid enrichment table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table_path) or "."
            output = os.path.join(directory, "EnrichmentBarPlot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[EnrichBar] Starting -> {output}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[EnrichBar] Error: {error}")
                self._set_result(f"# Enrichment Bar Plot\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[EnrichBar] Done: {stats['terms']} term(s), "
                f"{stats['classes']} class(es)."
            )
            self._set_result(
                "# Enrichment Bar Plot\n"
                f"Terms plotted: {stats['terms']}\n"
                f"Max terms filter: {stats['max_terms'] or 'all'}\n"
                f"Graph mode: {stats['graph_mode']}\n"
                f"Classes: {stats['classes']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: enrichment_bar_plot(
                table_path, output,
                term_col=self.term_entry.get_text().strip() or "GO_Name",
                class_col=self.class_entry.get_text().strip() or "Class",
                pvalue_col=self.pvalue_entry.get_text().strip() or "P_value",
                xlab=self.xlab_entry.get_text().strip() or "-log10(P-value)",
                ylab=self.ylab_entry.get_text().strip() or "GO Term",
                max_terms=int(self.max_terms_spin.get_value()),
                value_format=self.value_format_entry.get_text().strip()
                or "0.00",
                graph_mode=self.mode_combo.get_active_id() or "Normal",
                log=self._append_log,
            ),
            done,
        )
