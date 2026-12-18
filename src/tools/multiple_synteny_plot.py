# multiple_synteny_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Multiple Synteny Plot: stacked genome tracks with chromosome blocks and
# gene-pair links between genomes.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_layout(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"Chromosome layout not found: {path}")
    genomes = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            columns = line.split(":", 1)
            if len(columns) != 2:
                continue
            name = columns[0].strip()
            rest = columns[1].strip().split()
            color = None
            if rest and rest[0].count(",") == 2:
                color = rest[0]
                rest = rest[1:]
            reversed_set = set()
            chromosomes = []
            for chromosome in rest:
                if chromosome.startswith("-"):
                    chromosomes.append(chromosome[1:])
                    reversed_set.add(chromosome[1:])
                else:
                    chromosomes.append(chromosome)
            if chromosomes:
                genomes.append({
                    "name": name, "chromosomes": chromosomes,
                    "color": color, "reversed": reversed_set,
                })
    if not genomes:
        raise ValueError("No genome layout lines were found.")
    log(f"[MultiSynteny] {len(genomes)} genome(s) in the layout")
    return genomes


def read_genes(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"Simplified GFF not found: {path}")
    genes = {}
    lengths = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split()
            if len(columns) < 4:
                continue
            try:
                start = int(columns[2])
                end = int(columns[3])
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            genes[columns[1]] = {
                "chromosome": columns[0], "start": start, "end": end,
                "display": columns[5] if len(columns) > 5 else columns[1],
            }
            lengths[columns[0]] = max(lengths.get(columns[0], 0), end)
    if not genes:
        raise ValueError("The simplified GFF has no usable gene rows.")
    log(f"[MultiSynteny] {len(genes)} gene(s)")
    return genes, lengths


def read_pairs(path):
    if not path:
        return []
    if not os.path.isfile(path):
        raise ValueError(f"Gene pair file not found: {path}")
    pairs = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                columns = line.split()
            if len(columns) >= 2:
                pairs.append((columns[0], columns[1]))
    return pairs


def read_highlights(path):
    if not path:
        return {}
    if not os.path.isfile(path):
        raise ValueError(f"Highlight gene file not found: {path}")
    highlights = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                columns = line.split()
            if len(columns) < 2:
                continue
            parts = columns[1].split(",")
            if len(parts) == 3:
                try:
                    highlights[columns[0]] = "#%02x%02x%02x" % tuple(
                        int(part) for part in parts
                    )
                except ValueError:
                    highlights[columns[0]] = "#c01c28"
            else:
                highlights[columns[0]] = columns[1]
    return highlights


def multiple_synteny_plot(layout_path, gff_path, out_png, pair_path="",
                          highlight_path="", show_highlight_labels=True,
                          title="Multiple Synteny Plot", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    genomes = read_layout(layout_path, log=log)
    genes, lengths = read_genes(gff_path, log=log)
    pairs = read_pairs(pair_path)
    highlights = read_highlights(highlight_path)

    for genome in genomes:
        genome["blocks"] = []
        offset = 0
        gap = max(1, int(max(lengths.values() or [1]) * 0.004))
        for chromosome in genome["chromosomes"]:
            length = lengths.get(chromosome, 0)
            genome["blocks"].append({
                "chromosome": chromosome, "start": offset,
                "length": length,
            })
            offset += length + gap
        genome["total"] = max(offset, 1)

    positions = {}

    def gene_position(gene):
        entry = genes.get(gene)
        if entry is None:
            return None
        for row, genome in enumerate(genomes):
            for block in genome["blocks"]:
                if block["chromosome"] != entry["chromosome"]:
                    continue
                fraction = (entry["start"] + entry["end"]) / 2.0 / max(
                    block["length"], 1
                )
                if entry["chromosome"] in genome["reversed"]:
                    fraction = 1.0 - fraction
                return (block["start"] + fraction * block["length"], row)
        return None

    for gene in genes:
        position = gene_position(gene)
        if position is not None:
            positions[gene] = position

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    max_total = max(genome["total"] for genome in genomes)
    height = max(3.0, 1.3 * len(genomes) + 1.4)
    figure, axis = plt.subplots(figsize=(12.0, height))
    for row, genome in enumerate(genomes):
        y = len(genomes) - row - 1
        color = genome["color"] or "#9a9996"
        if color and not color.startswith("#") and "," in color:
            parts = color.split(",")
            color = "#%02x%02x%02x" % tuple(int(part) for part in parts)
        for block in genome["blocks"]:
            axis.add_patch(Rectangle(
                (block["start"], y - 0.10), max(block["length"], 1), 0.20,
                facecolor=color, edgecolor="#241f31", linewidth=0.5,
                zorder=2,
            ))
            axis.text(block["start"] + block["length"] / 2.0, y + 0.16,
                      block["chromosome"], ha="center", va="bottom",
                      fontsize=6, rotation=30)
        axis.text(-max_total * 0.005, y, genome["name"], ha="right",
                  va="center", fontsize=8)
    for gene, color in highlights.items():
        position = positions.get(gene)
        if position is None:
            continue
        x, y = position
        row_value = len(genomes) - y - 1
        axis.plot([x, x], [row_value - 0.10, row_value + 0.10],
                  color=color, linewidth=1.0, zorder=3)
        if show_highlight_labels:
            axis.text(x, row_value + 0.26, gene, color=color, fontsize=5,
                      rotation=90, ha="right", va="bottom")
    drawn = 0
    for first, second in pairs:
        first_pos = positions.get(first)
        second_pos = positions.get(second)
        if first_pos is None or second_pos is None:
            continue
        if first_pos[1] == second_pos[1]:
            continue
        x1, row1 = first_pos
        x2, row2 = second_pos
        y1 = len(genomes) - row1 - 1
        y2 = len(genomes) - row2 - 1
        color = highlights.get(first) or highlights.get(second) or "#c01c28"
        axis.annotate(
            "", xy=(x2, y2), xytext=(x1, y1),
            arrowprops={
                "arrowstyle": "-", "color": color, "alpha": 0.35,
                "linewidth": 0.6,
                "connectionstyle": "arc3,rad=0.12",
            },
        )
        drawn += 1
    axis.set_xlim(-max_total * 0.12, max_total * 1.02)
    axis.set_ylim(-0.7, len(genomes) + 0.1)
    axis.set_yticks([])
    axis.set_xlabel("Concatenated chromosome position (bp)")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[MultiSynteny] {drawn} link(s) drawn")
    log(f"[MultiSynteny] Wrote {out_png}")
    return {"out_path": out_png, "genomes": len(genomes),
            "links": drawn}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MultipleSyntenyController(GxfPageController):
    def setup(self):
        for name in ("layout", "gff", "pairs", "highlight", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.layout_btn, self.layout_entry, self.window,
                          mode="open", title="Select Chromosome Layout")
        bind_file_chooser(self.gff_btn, self.gff_entry, self.window,
                          mode="open", title="Select Simplified GFF")
        bind_file_chooser(self.pairs_btn, self.pairs_entry, self.window,
                          mode="open", title="Select Gene Pairs")
        bind_file_chooser(self.highlight_btn, self.highlight_entry,
                          self.window, mode="open",
                          title="Select Highlight Gene List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Synteny Figure")
        for name in ("layout", "gff", "pairs", "highlight", "output"):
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
        layout = self.layout_entry.get_text().strip()
        gff = self.gff_entry.get_text().strip()
        if not layout or not os.path.isfile(layout):
            self._append_log(
                "[MultiSynteny] Error: select the chromosome layout."
            )
            return
        if not gff or not os.path.isfile(gff):
            self._append_log(
                "[MultiSynteny] Error: select the simplified GFF."
            )
            return
        for label, entry in (("gene pairs", self.pairs_entry),
                             ("highlight", self.highlight_entry)):
            path = entry.get_text().strip()
            if path and not os.path.isfile(path):
                self._append_log(
                    f"[MultiSynteny] Error: {label} file not found."
                )
                return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(layout) or "."
            output = os.path.join(directory, "MultipleSynteny.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[MultiSynteny] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MultiSynteny] Error: {error}")
                self._set_result(
                    f"# Multiple Synteny Plot\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MultiSynteny] Done.")
            self._set_result(
                "# Multiple Synteny Plot\n"
                f"Genomes: {stats['genomes']}\n"
                f"Links: {stats['links']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: multiple_synteny_plot(
                layout, gff, output,
                pair_path=self.pairs_entry.get_text().strip(),
                highlight_path=self.highlight_entry.get_text().strip(),
                show_highlight_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
