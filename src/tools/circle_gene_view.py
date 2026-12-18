# circle_gene_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Circle Gene View: circular ideogram of chromosomes with gene ticks, drawn
# with matplotlib from the same chromosome/start/end/ID table as the basic
# gene-location view.

import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def circle_gene_view(table_path, out_png, has_header=True, show_labels=True,
                     title="Circle Gene View", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Table not found: {table_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from gntools.tools.gene_location_basic import read_genes

    genes = read_genes(table_path, has_header=has_header, log=log)
    chromosomes = []
    lengths = {}
    for gene in genes:
        name = gene["chromosome"]
        if name not in lengths:
            chromosomes.append(name)
            lengths[name] = 0
        lengths[name] = max(lengths[name], gene["end"])
    total = sum(max(length, 1) for length in lengths.values())
    gap = math.radians(2.0) if len(chromosomes) > 1 else 0.0
    available = 2.0 * math.pi - gap * len(chromosomes)
    figure, axis = plt.subplots(figsize=(7.2, 7.2),
                                subplot_kw={"projection": "polar"})
    start_angle = math.pi / 2
    for name in chromosomes:
        span = available * (max(lengths[name], 1) / total)
        end_angle = start_angle + span
        axis.bar(start_angle, 1.0, width=span, bottom=0.0,
                 color="#deddda", edgecolor="#77767b", linewidth=0.8,
                 align="edge")
        for gene in genes:
            if gene["chromosome"] != name:
                continue
            middle = (gene["start"] + gene["end"]) / 2.0
            fraction = middle / max(lengths[name], 1)
            angle = start_angle + span * fraction
            axis.plot([angle, angle], [1.0, 1.12], color="#1c71d8",
                      linewidth=1.2)
            if show_labels:
                axis.text(angle, 1.22, gene["id"], rotation=math.degrees(
                    -angle) + 90, ha="center", va="bottom", fontsize=4.5,
                    color="#1a5fb4")
        label_angle = start_angle + span / 2.0
        axis.text(label_angle, 1.38, name, ha="center", va="center",
                  fontsize=7, fontweight="bold")
        start_angle = end_angle + gap
    axis.set_ylim(0.0, 1.55)
    axis.set_theta_zero_location("N")
    axis.set_theta_direction(-1)
    axis.set_axis_off()
    if title:
        axis.set_title(title, pad=16)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    log(f"[CircleGeneView] {len(genes)} gene(s) on {len(chromosomes)} "
        f"chromosome(s)")
    log(f"[CircleGeneView] Wrote {out_png}")
    return {
        "out_path": out_png,
        "genes": len(genes),
        "chromosomes": len(chromosomes),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class CircleGeneViewController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.header_check = self.builder.get_object("header_check")
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Gene Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Circle Gene View PNG",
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
            self._append_log("[CircleGeneView] Error: select a gene table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "CircleGeneView.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[CircleGeneView] Drawing {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[CircleGeneView] Error: {error}")
                self._set_result(
                    f"# Circle Gene View\n\nError:\n{error}\n"
                )
                return
            self._append_log("[CircleGeneView] Done.")
            self._set_result(
                "# Circle Gene View\n"
                f"Genes: {stats['genes']}\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: circle_gene_view(
                table, output,
                has_header=self.header_check.get_active(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
