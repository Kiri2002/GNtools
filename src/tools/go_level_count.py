# go_level_count.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GO Level Count: counts annotated genes per GO term at one GO level and
# writes the level table plus an optional bar chart (TBtools LevelCounter).

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

from gntools.tools.go_enrichment import (
    GoEnrichment,
    GoLevelGetter,
    format_go_num,
    parse_obo,
)


def _bar_chart(rows, level, out_png, width=1400, height=400, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {
        "molecular_function": "#1f77b4",
        "biological_process": "#2ca02c",
        "cellular_component": "#ff7f0e",
    }
    labels = [row[1] for row in rows]
    counts = [row[3] for row in rows]
    palette = [colors.get(row[2], "#7f7f7f") for row in rows]
    figure, axes = plt.subplots(figsize=(max(6.0, width / 150.0),
                                        max(2.5, height / 150.0)))
    axes.bar(range(len(rows)), counts, color=palette)
    axes.set_yscale("log")
    axes.set_xticks(range(len(rows)))
    axes.set_xticklabels(labels, rotation=90, fontsize=6)
    axes.set_ylabel("Annotated genes (log10)")
    axes.set_title(f"GO Classification At Level {level}")
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[LevelCount] Chart written: {out_png}")


def go_level_count(obo_path, query2go_path, out_dir, level=2,
                   make_chart=True, width=1400, height=400, log=None):
    """Writes `<query2GO>.Level<N>.count.xls` (+ .png when make_chart)."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(obo_path):
        raise ValueError(f"go-basic.obo file not found: {obo_path}")
    if not os.path.isfile(query2go_path):
        raise ValueError(f"query2GO file not found: {query2go_path}")
    try:
        level = int(level)
    except (TypeError, ValueError):
        raise ValueError("The GO level must be an integer.") from None
    if level < 1:
        raise ValueError("The GO level must be at least 1.")
    os.makedirs(out_dir, exist_ok=True)

    log("[LevelCount] Parsing GO obo database file ...")
    database = parse_obo(obo_path)
    level_getter = GoLevelGetter(database)
    log("[LevelCount] Parsing query2GO background file ...")
    enrichment = GoEnrichment(level_getter)
    enrichment.read_gene2go(query2go_path, log=log)
    enrichment.parse_all_go(log=log)

    rows = []
    for go_num in enrichment.parsed_go2genes:
        if level_getter.get_level(go_num) != level:
            continue
        term = database.get(go_num)
        if term is None:
            continue
        rows.append((
            go_num, term.name, term.namespace,
            len(enrichment.parsed_go2genes[go_num]),
        ))
    rows.sort(key=lambda row: (row[2], row[1]))
    out_path = os.path.join(
        out_dir, f"{os.path.basename(query2go_path)}.Level{level}.count.xls"
    )
    total_go = len(enrichment.parsed_go2genes)
    total_genes = len(enrichment.parsed_gene2go)
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(
            "GOid\tDescription\tClass\tCounts\tTotalGOid\tTotalGeneAnnotated\n"
        )
        for go_num, name, namespace, counts in rows:
            writer.write(
                f"{format_go_num(go_num)}\t{name}\t{namespace}\t{counts}\t"
                f"{total_go}\t{total_genes}\n"
            )
    log(f"[LevelCount] Wrote {len(rows)} GO terms at level {level} -> {out_path}")
    chart_path = None
    if make_chart and rows:
        chart_path = out_path + ".png"
        _bar_chart(rows, level, chart_path, width=width, height=height, log=log)
    return {
        "out_path": out_path,
        "chart_path": chart_path,
        "rows": len(rows),
        "level": level,
        "terms": total_go,
        "genes": total_genes,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GoLevelCountController(GxfPageController):
    def setup(self):
        self.obo_entry = self.builder.get_object("obo_entry")
        self.obo_btn = self.builder.get_object("obo_btn")
        self.query2go_entry = self.builder.get_object("query2go_entry")
        self.query2go_btn = self.builder.get_object("query2go_btn")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")
        self.level_spin = self.builder.get_object("level_spin")
        self.chart_check = self.builder.get_object("chart_check")

        bind_file_chooser(
            self.obo_btn, self.obo_entry, self.window,
            mode="open", title="Select go-basic.obo File",
        )
        bind_file_chooser(
            self.query2go_btn, self.query2go_entry, self.window,
            mode="open", title="Select query2GO File",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        obo_path = self.obo_entry.get_text().strip()
        query2go = self.query2go_entry.get_text().strip()
        if not obo_path or not os.path.isfile(obo_path):
            self._append_log("[LevelCount] Error: set a valid go-basic.obo file.")
            return
        if not query2go or not os.path.isfile(query2go):
            self._append_log("[LevelCount] Error: set a valid query2GO file.")
            return
        out_dir = self.output_dir_entry.get_text().strip()
        if not out_dir:
            out_dir = os.path.dirname(query2go) or "."
        self._append_log(f"[LevelCount] Starting -> {out_dir}")
        level = int(self.level_spin.get_value())
        make_chart = self.chart_check.get_active()

        def done(stats, error):
            if error is not None:
                self._append_log(f"[LevelCount] Error: {error}")
                self._set_result(f"# GO Level Count\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[LevelCount] Done: {stats['rows']} terms at level "
                f"{stats['level']}."
            )
            preview = ""
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(200000)
            except OSError:
                pass
            chart = stats["chart_path"] or "(not generated)"
            self._set_result(
                "# GO Level Count\n"
                f"GO level: {stats['level']}\n"
                f"Terms at level: {stats['rows']}\n"
                f"Total terms: {stats['terms']}\n"
                f"Total annotated genes: {stats['genes']}\n"
                f"Table: {stats['out_path']}\n"
                f"Chart: {chart}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: go_level_count(
                obo_path, query2go, out_dir, level=level,
                make_chart=make_chart, log=self._append_log,
            ),
            done,
        )
