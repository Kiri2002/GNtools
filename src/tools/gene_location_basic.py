# gene_location_basic.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Gene Location Visualize (Basic): chromosome bars with gene marks drawn from a
# chr/start/end/ID table, rendered with matplotlib.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_genes(path, has_header=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    genes = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        first = True
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            if first:
                first = False
                if has_header:
                    continue
            columns = line.split("\t")
            if len(columns) < 4:
                log(f"[GeneLocation] Skip short line {line_number}")
                continue
            try:
                start = int(float(columns[1]))
                end = int(float(columns[2]))
            except ValueError:
                log(f"[GeneLocation] Skip non-numeric line {line_number}")
                continue
            if end < start:
                start, end = end, start
            genes.append({
                "chromosome": columns[0],
                "start": min(start, end),
                "end": max(start, end),
                "id": columns[3],
            })
    if not genes:
        raise ValueError(
            "No gene rows found (need chromosome, start, end and ID columns)."
        )
    return genes


def gene_location_basic(table_path, out_png, has_header=True,
                        show_labels=True, title="Gene Location",
                        dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Table not found: {table_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    genes = read_genes(table_path, has_header=has_header, log=log)
    chromosomes = []
    lengths = {}
    for gene in genes:
        name = gene["chromosome"]
        if name not in lengths:
            chromosomes.append(name)
            lengths[name] = 0
        lengths[name] = max(lengths[name], gene["end"])
    row_height = 0.8
    figure_height = max(2.4, len(chromosomes) * row_height + 1.4)
    figure, axis = plt.subplots(figsize=(10.0, figure_height))
    for row, name in enumerate(chromosomes):
        y = len(chromosomes) - row - 1
        length = max(lengths[name], 1)
        axis.add_patch(Rectangle((0, y - 0.18), length, 0.36,
                                 facecolor="#deddda",
                                 edgecolor="#77767b", linewidth=0.8))
        for gene in genes:
            if gene["chromosome"] != name:
                continue
            position = (gene["start"] + gene["end"]) / 2.0
            axis.plot([position, position], [y - 0.18, y + 0.18],
                      color="#1c71d8", linewidth=1.6)
            if show_labels:
                axis.text(position, y + 0.28, gene["id"], rotation=45,
                          ha="left", va="bottom", fontsize=6,
                          color="#1a5fb4", clip_on=False)
        axis.text(-length * 0.01, y, name, ha="right", va="center",
                  fontsize=9)
    axis.set_xlim(0, max(lengths.values()) * 1.02)
    axis.set_ylim(-0.7, len(chromosomes) - 0.2)
    axis.set_yticks([])
    axis.set_xlabel("Position (bp)")
    if title:
        axis.set_title(title)
    for side in ("top", "right", "left"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GeneLocation] {len(genes)} gene(s) on {len(chromosomes)} "
        f"chromosome(s)")
    log(f"[GeneLocation] Wrote {out_png}")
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


class GeneLocationBasicController(GxfPageController):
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
            mode="save", title="Save Gene Location PNG",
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
            self._append_log("[GeneLocation] Error: select a gene table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "GeneLocation.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[GeneLocation] Drawing {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GeneLocation] Error: {error}")
                self._set_result(
                    f"# Gene Location Visualize (Basic)\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GeneLocation] Done.")
            self._set_result(
                "# Gene Location Visualize (Basic)\n"
                f"Genes: {stats['genes']}\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gene_location_basic(
                table, output,
                has_header=self.header_check.get_active(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
