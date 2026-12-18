# volcano_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Volcano Plot: fold change against p-value with significance cut-offs,
# rendered with matplotlib (a new GTK/matplotlib implementation of TBtools'
# "Fancy Volcano Plot").

import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

_MIN_PVALUE = 1.0e-300


def _read_rows(path, gene_col, fc_col, p_col):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = [line.rstrip("\n") for line in handle]
    lines = [line for line in lines
             if line.strip() and not line.startswith("#")]
    if len(lines) < 2:
        raise ValueError("The table needs a header and at least one data row.")
    rows = []
    for line_number, line in enumerate(lines[1:], start=2):
        columns = line.split("\t")
        needed = max(gene_col, fc_col, p_col)
        if len(columns) <= needed:
            raise ValueError(
                f"Line {line_number} has too few columns ({len(columns)})."
            )
        try:
            fold_change = float(columns[fc_col])
            pvalue = float(columns[p_col])
        except ValueError:
            raise ValueError(
                f"Non-numeric value on line {line_number}."
            ) from None
        rows.append((columns[gene_col], fold_change, pvalue))
    return rows


def volcano_plot(table_path, out_png, gene_col=0, fc_col=1, p_col=2,
                 log2_fold_change=False, neg_log_p=True, p_cutoff=0.01,
                 fc_cutoff=2.0, top_labels=10, dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Table not found: {table_path}")
    try:
        gene_col = int(gene_col)
        fc_col = int(fc_col)
        p_col = int(p_col)
        top_labels = int(top_labels)
        p_cutoff = float(p_cutoff)
        fc_cutoff = float(fc_cutoff)
    except (TypeError, ValueError):
        raise ValueError("Column indexes and cut-offs must be numeric.") \
            from None
    if min(gene_col, fc_col, p_col) < 0:
        raise ValueError("Column indexes must not be negative.")
    if p_cutoff <= 0.0 or p_cutoff >= 1.0:
        raise ValueError("The p-value cut-off must be between 0 and 1.")
    if fc_cutoff <= 0.0:
        raise ValueError("The fold-change cut-off must be positive.")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = _read_rows(table_path, gene_col, fc_col, p_col)
    x_values = []
    y_values = []
    names = []
    for name, fold_change, pvalue in rows:
        if log2_fold_change:
            x = math.log(fold_change, 2.0) if fold_change > 0 else 0.0
        else:
            x = fold_change
        y = (-math.log10(max(pvalue, _MIN_PVALUE))
             if neg_log_p else pvalue)
        x_values.append(x)
        y_values.append(y)
        names.append(name)

    fc_boundary = (
        math.log(fc_cutoff, 2.0) if log2_fold_change else fc_cutoff
    )
    p_boundary = (
        -math.log10(p_cutoff) if neg_log_p else p_cutoff
    )
    up_x, up_y, down_x, down_y, ns_x, ns_y = [], [], [], [], [], []
    significant = []
    for index, (name, fold_change, pvalue) in enumerate(rows):
        x = x_values[index]
        y = y_values[index]
        if pvalue < p_cutoff and abs(x) > fc_boundary:
            significant.append((pvalue, abs(x), index))
            if x > 0:
                up_x.append(x)
                up_y.append(y)
            else:
                down_x.append(x)
                down_y.append(y)
        else:
            ns_x.append(x)
            ns_y.append(y)

    figure, axis = plt.subplots(figsize=(6.8, 5.6))
    axis.scatter(ns_x, ns_y, s=12, c="#9a9996", alpha=0.7,
                 edgecolors="none", label="Not significant")
    axis.scatter(down_x, down_y, s=20, c="#1c71d8", alpha=0.85,
                 edgecolors="none", label="Down")
    axis.scatter(up_x, up_y, s=20, c="#e01b24", alpha=0.85,
                 edgecolors="none", label="Up")
    axis.axvline(fc_boundary, color="#77767b", linestyle="--", linewidth=0.8)
    axis.axvline(-fc_boundary, color="#77767b", linestyle="--", linewidth=0.8)
    axis.axhline(p_boundary, color="#77767b", linestyle="--", linewidth=0.8)
    if top_labels > 0 and significant:
        significant.sort()
        for _pvalue, _abs_fc, index in significant[:top_labels]:
            axis.annotate(
                names[index], (x_values[index], y_values[index]),
                xytext=(4, 4), textcoords="offset points", fontsize=7,
            )
    axis.set_xlabel(
        "log2(Fold Change)" if log2_fold_change else "Fold Change"
    )
    axis.set_ylabel("-log10(p-value)" if neg_log_p else "p-value")
    axis.set_title("Volcano Plot")
    axis.legend(frameon=False, fontsize=8)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[Volcano] Up: {len(up_x)}, down: {len(down_x)}, "
        f"not significant: {len(ns_x)}")
    log(f"[Volcano] Wrote {out_png}")
    return {
        "out_path": out_png,
        "points": len(rows),
        "up": len(up_x),
        "down": len(down_x),
        "ns": len(ns_x),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class VolcanoPlotController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.gene_spin = self.builder.get_object("gene_spin")
        self.fc_spin = self.builder.get_object("fc_spin")
        self.p_spin = self.builder.get_object("p_spin")
        self.log2_check = self.builder.get_object("log2_check")
        self.neglogp_check = self.builder.get_object("neglogp_check")
        self.pcut_spin = self.builder.get_object("pcut_spin")
        self.fccut_spin = self.builder.get_object("fccut_spin")
        self.top_spin = self.builder.get_object("top_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Data Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Volcano Plot PNG",
        )
        for entry in (self.input_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, _target, value, _x, _y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if path:
            entry.set_text(path)
            return True
        return False

    def _on_run_clicked(self, _button):
        table = self.input_entry.get_text().strip()
        if not table or not os.path.isfile(table):
            self._append_log("[Volcano] Error: select a data table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "VolcanoPlot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[Volcano] Plotting {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Volcano] Error: {error}")
                self._set_result(f"# Volcano Plot\n\nError:\n{error}\n")
                return
            self._append_log("[Volcano] Done.")
            self._set_result(
                "# Volcano Plot\n"
                f"Points: {stats['points']}\n"
                f"Up: {stats['up']}\n"
                f"Down: {stats['down']}\n"
                f"Not significant: {stats['ns']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: volcano_plot(
                table, output,
                gene_col=int(self.gene_spin.get_value()),
                fc_col=int(self.fc_spin.get_value()),
                p_col=int(self.p_spin.get_value()),
                log2_fold_change=self.log2_check.get_active(),
                neg_log_p=self.neglogp_check.get_active(),
                p_cutoff=self.pcut_spin.get_value(),
                fc_cutoff=self.fccut_spin.get_value(),
                top_labels=int(self.top_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
