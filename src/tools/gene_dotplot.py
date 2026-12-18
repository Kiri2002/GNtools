# gene_dotplot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Genome Gene Dotplot: gene-rank dot plot between two genomes, with
# confidence-coloured gene pairs and optional highlighted genes.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_gene_table(path):
    chromosomes = []
    genes = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 4:
                continue
            chromosome = columns[0]
            name = columns[1]
            try:
                start = int(columns[2])
            except ValueError:
                continue
            if name in genes:
                continue
            genes[name] = (chromosome, start)
            if chromosome not in chromosomes:
                chromosomes.append(chromosome)
    if not genes:
        raise ValueError("The gene table has no usable four-column rows.")
    return chromosomes, genes


def read_layout(path, chromosomes):
    if not path:
        return {"Genome": list(chromosomes)}
    layout = {}
    order = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            if ":" not in line:
                continue
            genome, names = line.split(":", 1)
            genome = genome.strip()
            layout[genome] = names.split()
            order.append(genome)
    if not layout:
        raise ValueError("The chromosome layout file has no 'genome: chr ...' "
                         "lines.")
    return layout


def _assign_ranks(layout_chromosomes, genes):
    positions = {}
    chromosome_bounds = []
    current = 1
    for chromosome in layout_chromosomes:
        members = [(genes[name][1], name) for name in genes
                   if genes[name][0] == chromosome]
        if not members:
            continue
        members.sort()
        for _start, name in members:
            positions[name] = current
            current += 1
        chromosome_bounds.append((chromosome, current))
    return positions, chromosome_bounds


def gene_dotplot(gene_table, pair_file, out_png, layout_file="",
                 highlight_file="", point_size=4.0, mirror=False,
                 value_column=10, high_threshold=0.95, mid_threshold=0.75,
                 high_color="#97173d", mid_color="#fdf5b8",
                 low_color="#0000ff", title="Genome Gene Dotplot",
                 dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for path, label in ((gene_table, "gene table"), (pair_file, "gene pair file")):
        if not path or not os.path.isfile(path):
            raise ValueError(f"The {label} was not found: {path}")
    chromosomes, genes = read_gene_table(gene_table)
    layout = read_layout(layout_file, chromosomes)
    genomes = list(layout)
    y_genome = genomes[0]
    x_genome = genomes[1] if len(genomes) > 1 else genomes[0]
    y_positions, y_bounds = _assign_ranks(layout[y_genome], genes)
    x_positions, x_bounds = _assign_ranks(layout[x_genome], genes)

    highlights = {}
    if highlight_file:
        if not os.path.isfile(highlight_file):
            raise ValueError(
                f"The highlight gene file was not found: {highlight_file}"
            )
        with open(highlight_file, "r", encoding="utf-8",
                  errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\r\n")
                if not line or line.startswith("#") or not line.strip():
                    continue
                columns = line.split("\t")
                color = columns[1] if len(columns) > 1 and columns[1] else "#ff0000"
                if not color.startswith("#"):
                    color = "#" + color
                highlights[columns[0]] = color

    pairs = []
    seen = set()
    with open(pair_file, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            first, second = columns[0], columns[1]
            key = tuple(sorted((first, second)))
            if key in seen:
                continue
            seen.add(key)
            value = None
            if len(columns) > value_column:
                try:
                    value = float(columns[value_column])
                except ValueError:
                    value = None
            pairs.append((first, second, value))

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not x_bounds or not y_bounds:
        raise ValueError("No genes from the pair file map onto the layout.")
    x_total = max(bound[1] for bound in x_bounds)
    y_total = max(bound[1] for bound in y_bounds)
    width = max(6.0, 8.0)
    height = width * y_total / max(x_total, 1) + 1.5
    figure, axis = plt.subplots(figsize=(width, height))
    for _chromosome, bound in y_bounds:
        axis.axhline(bound, color="#deddda", linewidth=0.6, zorder=0)
    for _chromosome, bound in x_bounds:
        axis.axvline(bound, color="#deddda", linewidth=0.6, zorder=0)
    previous = 0
    for chromosome, bound in x_bounds:
        start = previous + 1
        previous = bound
        axis.text((start + bound - 1) / 2.0, -y_total * 0.02, chromosome,
                  rotation=30, ha="right", va="top", fontsize=7)
    previous = 0
    for chromosome, bound in y_bounds:
        start = previous + 1
        previous = bound
        axis.text(-x_total * 0.02, (start + bound - 1) / 2.0, chromosome,
                  ha="right", va="center", fontsize=7)
    for gene, color in highlights.items():
        if gene in x_positions:
            axis.axvline(x_positions[gene], color=color, linewidth=0.7,
                         alpha=0.8, zorder=1)
            axis.text(x_positions[gene], y_total * 1.01, gene, rotation=30,
                      ha="right", va="bottom", fontsize=6, color=color)
        if gene in y_positions:
            axis.axhline(y_positions[gene], color=color, linewidth=0.7,
                         alpha=0.8, zorder=1)
            axis.text(x_total * 1.01, y_positions[gene], gene, ha="left",
                      va="center", fontsize=6, color=color)
    plotted = 0
    for first, second, value in pairs:
        if first in x_positions and second in y_positions:
            x = x_positions[first]
            y = y_positions[second]
        elif second in x_positions and first in y_positions:
            x = x_positions[second]
            y = y_positions[first]
        else:
            continue
        if value is None:
            color = "#5e5c64"
        elif value >= high_threshold:
            color = high_color
        elif value >= mid_threshold:
            color = mid_color
        else:
            color = low_color
        axis.scatter([x], [y], s=point_size, color=color, linewidths=0)
        if mirror:
            axis.scatter([y], [x], s=point_size, color=color, linewidths=0)
        plotted += 1
    if not plotted:
        raise ValueError("None of the gene pairs matched the gene table.")
    axis.set_xlim(0, x_total + 1)
    axis.set_ylim(0, y_total + 1)
    axis.set_xlabel(f"{x_genome} (gene rank)")
    axis.set_ylabel(f"{y_genome} (gene rank)")
    axis.set_xticks([])
    axis.set_yticks([])
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GeneDotplot] {plotted} pair(s) plotted")
    log(f"[GeneDotplot] Wrote {out_png}")
    return {"out_path": out_png, "pairs": plotted, "x_total": x_total,
            "y_total": y_total}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GeneDotplotController(GxfPageController):
    def setup(self):
        for name in ("genes", "pairs", "layout", "highlight", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.point_spin = self.builder.get_object("point_spin")
        self.column_spin = self.builder.get_object("column_spin")
        self.high_spin = self.builder.get_object("high_spin")
        self.mid_spin = self.builder.get_object("mid_spin")
        self.mirror_check = self.builder.get_object("mirror_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.genes_btn, self.genes_entry, self.window,
                          mode="open", title="Select Gene Table")
        bind_file_chooser(self.pairs_btn, self.pairs_entry, self.window,
                          mode="open", title="Select Gene Pair File")
        bind_file_chooser(self.layout_btn, self.layout_entry, self.window,
                          mode="open", title="Select Chromosome Layout")
        bind_file_chooser(self.highlight_btn, self.highlight_entry,
                          self.window, mode="open",
                          title="Select Highlight Gene List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Dotplot Figure")
        for name in ("genes", "pairs", "layout", "highlight", "output"):
            entry = getattr(self, f"{name}_entry")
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
        genes = self.genes_entry.get_text().strip()
        pairs = self.pairs_entry.get_text().strip()
        if not genes or not os.path.isfile(genes):
            self._append_log("[GeneDotplot] Error: select the gene table.")
            return
        if not pairs or not os.path.isfile(pairs):
            self._append_log("[GeneDotplot] Error: select the gene pair file.")
            return
        layout = self.layout_entry.get_text().strip()
        if layout and not os.path.isfile(layout):
            self._append_log("[GeneDotplot] Error: layout file not found.")
            return
        highlight = self.highlight_entry.get_text().strip()
        if highlight and not os.path.isfile(highlight):
            self._append_log(
                "[GeneDotplot] Error: highlight gene file not found."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(genes) or "."
            output = os.path.join(directory, "GenomeGeneDotplot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[GeneDotplot] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GeneDotplot] Error: {error}")
                self._set_result(
                    f"# Genome Gene Dotplot\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GeneDotplot] Done.")
            self._set_result(
                "# Genome Gene Dotplot\n"
                f"Gene pairs: {stats['pairs']}\n"
                f"Genome X genes: {stats['x_total']}\n"
                f"Genome Y genes: {stats['y_total']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gene_dotplot(
                genes, pairs, output,
                layout_file=layout, highlight_file=highlight,
                point_size=self.point_spin.get_value(),
                mirror=self.mirror_check.get_active(),
                value_column=int(self.column_spin.get_value()),
                high_threshold=self.high_spin.get_value(),
                mid_threshold=self.mid_spin.get_value(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
