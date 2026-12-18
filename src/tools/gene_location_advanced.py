# gene_location_advanced.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Gene Location Visualize (Advanced): chromosome bars with per-gene colours,
# chromosome heat strips and links between genes.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_lengths(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not path:
        return {}
    if not os.path.isfile(path):
        raise ValueError(f"Chromosome length file not found: {path}")
    lengths = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        first_line = True
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) >= 9:
                try:
                    lengths[columns[0]] = max(
                        lengths.get(columns[0], 0), int(float(columns[4]))
                    )
                except ValueError:
                    pass
                continue
            if first_line:
                first_line = False
                try:
                    int(float(columns[1]))
                except (IndexError, ValueError):
                    continue
            if len(columns) >= 2:
                try:
                    lengths[columns[0]] = int(float(columns[1]))
                except ValueError:
                    continue
    if not lengths:
        log("[GeneLocationAdv] No chromosome lengths found; using gene ends")
    return lengths


def read_colors(path):
    if not path:
        return {}
    if not os.path.isfile(path):
        raise ValueError(f"Gene colour map not found: {path}")
    colors = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            color = columns[1].strip()
            if not color.startswith("#"):
                color = "#" + color
            colors[columns[0]] = color
    return colors


def read_links(path):
    if not path:
        return []
    if not os.path.isfile(path):
        raise ValueError(f"Gene link file not found: {path}")
    links = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) >= 2:
                links.append((columns[0], columns[1]))
    return links


def read_heatmap(path):
    if not path:
        return []
    if not os.path.isfile(path):
        raise ValueError(f"Chromosome heat map file not found: {path}")
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 4:
                continue
            try:
                start = int(float(columns[1]))
                end = int(float(columns[2]))
                value = float(columns[3])
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            rows.append((columns[0], start, end, value))
    return rows


def gene_location_advanced(table_path, out_png, length_file="",
                           color_file="", link_file="", heatmap_file="",
                           has_header=True, show_labels=True,
                           title="Gene Location (Advanced)", dpi=150,
                           log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Gene table not found: {table_path}")
    from gntools.tools.gene_location_basic import read_genes

    genes = read_genes(table_path, has_header=has_header, log=log)
    lengths = read_lengths(length_file, log=log)
    colors = read_colors(color_file)
    links = read_links(link_file)
    heat = read_heatmap(heatmap_file)
    chromosomes = []
    for gene in genes:
        if gene["chromosome"] not in chromosomes:
            chromosomes.append(gene["chromosome"])
    for name in lengths:
        if name not in chromosomes:
            chromosomes.append(name)
    for name in chromosomes:
        lengths.setdefault(
            name, max(gene["end"] for gene in genes
                      if gene["chromosome"] == name) if any(
                gene["chromosome"] == name for gene in genes) else 1
        )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

    row_height = 1.0
    figure_height = max(2.6, len(chromosomes) * row_height + 1.6)
    figure, axis = plt.subplots(figsize=(12.0, figure_height))
    positions = {}
    values = [row[3] for row in heat] or [0.0, 1.0]
    minimum, maximum = min(values), max(values)
    span = maximum - minimum or 1.0
    cmap = plt.get_cmap("YlOrRd")
    for row, name in enumerate(chromosomes):
        y = len(chromosomes) - row - 1
        length = max(lengths.get(name, 1), 1)
        axis.add_patch(Rectangle((0, y - 0.14), length, 0.28,
                                 facecolor="#deddda", edgecolor="#77767b",
                                 linewidth=0.8, zorder=1))
        axis.text(-length * 0.01, y, name, ha="right", va="center",
                  fontsize=7)
        for chromosome, start, end, value in heat:
            if chromosome != name:
                continue
            axis.add_patch(Rectangle(
                (start, y - 0.30), max(end - start, 1), 0.12,
                facecolor=cmap((value - minimum) / span), edgecolor="none",
                zorder=2,
            ))
        for gene in genes:
            if gene["chromosome"] != name:
                continue
            position = (gene["start"] + gene["end"]) / 2.0
            positions[gene["id"]] = (position, y)
            color = colors.get(gene["id"], "#1c71d8")
            height = 0.20
            axis.add_patch(Polygon(
                [(position - length * 0.004, y + 0.14),
                 (position + length * 0.004, y + 0.14),
                 (position, y + 0.14 + height)],
                closed=True, facecolor=color, edgecolor="#241f31",
                linewidth=0.3, zorder=3,
            ))
            if show_labels:
                axis.text(position, y + 0.40, gene["id"], rotation=90,
                          ha="right", va="bottom", fontsize=5,
                          color=color)
    drawn_links = 0
    for first, second in links:
        if first not in positions or second not in positions:
            continue
        (x1, y1), (x2, y2) = positions[first], positions[second]
        axis.add_patch(FancyArrowPatch(
            (x1, y1 + 0.16), (x2, y2 + 0.16),
            connectionstyle="arc3,rad=0.3", arrowstyle="-", color="#c01c28",
            linewidth=0.8, alpha=0.8, zorder=2,
        ))
        drawn_links += 1
    axis.set_yticks([])
    axis.set_xlim(-max(lengths.values()) * 0.08,
                  max(lengths.values()) * 1.02)
    axis.set_ylim(-0.6, len(chromosomes) + 0.2)
    axis.set_xlabel("Genome position (bp)")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GeneLocationAdv] {len(chromosomes)} chromosome(s), "
        f"{len(genes)} gene(s), {drawn_links} link(s)")
    log(f"[GeneLocationAdv] Wrote {out_png}")
    return {"out_path": out_png, "chromosomes": len(chromosomes),
            "genes": len(genes), "links": drawn_links}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GeneLocationAdvancedController(GxfPageController):
    def setup(self):
        for name in ("table", "length", "color", "link", "heat", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.header_check = self.builder.get_object("header_check")
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.table_btn, self.table_entry, self.window,
                          mode="open", title="Select Gene Table")
        bind_file_chooser(self.length_btn, self.length_entry, self.window,
                          mode="open", title="Select Chromosome Lengths")
        bind_file_chooser(self.color_btn, self.color_entry, self.window,
                          mode="open", title="Select Gene Colour Map")
        bind_file_chooser(self.link_btn, self.link_entry, self.window,
                          mode="open", title="Select Gene Links")
        bind_file_chooser(self.heat_btn, self.heat_entry, self.window,
                          mode="open", title="Select Chromosome Heat Map")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Figure")
        for name in ("table", "length", "color", "link", "heat", "output"):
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
        table = self.table_entry.get_text().strip()
        if not table or not os.path.isfile(table):
            self._append_log(
                "[GeneLocationAdv] Error: select the gene table."
            )
            return
        for label, entry in (
            ("chromosome length", self.length_entry),
            ("gene colour", self.color_entry),
            ("gene link", self.link_entry),
            ("heat map", self.heat_entry),
        ):
            path = entry.get_text().strip()
            if path and not os.path.isfile(path):
                self._append_log(
                    f"[GeneLocationAdv] Error: {label} file not found."
                )
                return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "GeneLocationAdvanced.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[GeneLocationAdv] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GeneLocationAdv] Error: {error}")
                self._set_result(
                    f"# Gene Location Visualize (Advanced)\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GeneLocationAdv] Done.")
            self._set_result(
                "# Gene Location Visualize (Advanced)\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Genes: {stats['genes']}\n"
                f"Links: {stats['links']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gene_location_advanced(
                table, output,
                length_file=self.length_entry.get_text().strip(),
                color_file=self.color_entry.get_text().strip(),
                link_file=self.link_entry.get_text().strip(),
                heatmap_file=self.heat_entry.get_text().strip(),
                has_header=self.header_check.get_active(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
