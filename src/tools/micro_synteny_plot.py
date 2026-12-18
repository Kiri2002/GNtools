# micro_synteny_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Unlimited Synteny Plot for MCScanX: micro-synteny panels for selected genes
# across any number of genomes, with gene arrows and pairwise links.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_gxf(path):
    if not os.path.isfile(path):
        raise ValueError(f"Simplified GFF not found: {path}")
    genes = {}
    order = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 4:
                columns = line.split()
            if len(columns) < 4:
                continue
            try:
                start = int(float(columns[2]))
                end = int(float(columns[3]))
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            gene = columns[1]
            strand = columns[4] if len(columns) > 4 else "+"
            genes[gene] = {"chromosome": columns[0], "start": start,
                           "end": end, "strand": strand}
            order.setdefault(columns[0], []).append(gene)
    for chromosome in order:
        order[chromosome].sort(key=lambda name: genes[name]["start"])
    return {"genes": genes, "order": order}


def read_pairs(path):
    if not os.path.isfile(path):
        raise ValueError(f"Collinearity file not found: {path}")
    pairs = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            if "\t" in line:
                columns = [column.strip() for column in line.split("\t")]
                if len(columns) < 3:
                    continue
                first, second = columns[1], columns[2]
            else:
                columns = line.strip().split()
                if len(columns) < 4:
                    continue
                first, second = columns[2], columns[3]
            pairs.append((first, second))
    return pairs


def read_paths(list_path="", text=""):
    raw = ""
    if list_path:
        if not os.path.isfile(list_path):
            raise ValueError(f"File list not found: {list_path}")
        with open(list_path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    return [line.strip() for line in raw.splitlines()
            if line.strip() and not line.startswith("#")]


def read_gene_list(text=""):
    return [line.strip() for line in (text or "").splitlines()
            if line.strip() and not line.startswith("#")]


def unlimited_synteny_plot(gxf_paths, collinear_paths, genes, out_png,
                           flank=3, max_panels=12, dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not gxf_paths:
        raise ValueError("Provide at least one simplified GFF.")
    if not collinear_paths:
        raise ValueError("Provide at least one collinearity file.")
    if not genes:
        raise ValueError("Provide at least one gene to draw.")
    genomes = {}
    for path in gxf_paths:
        name = os.path.basename(path)
        genomes[name] = read_gxf(path)
        log(f"[UnlimitedSynteny] {name}: {len(genomes[name]['genes'])} genes")
    pairs = []
    for path in collinear_paths:
        pairs.extend(read_pairs(path))
    log(f"[UnlimitedSynteny] {len(pairs)} gene pair(s)")
    gene2genome = {}
    for name, data in genomes.items():
        for gene in data["genes"]:
            gene2genome[gene] = name

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrow, Rectangle

    blocks = []
    for gene in genes:
        if gene not in gene2genome:
            log(f"[UnlimitedSynteny] Skipped unknown gene {gene}")
            continue
        involved = []
        seen = set()
        for first, second in pairs:
            if gene not in (first, second):
                continue
            for other in (first, second):
                genome = gene2genome.get(other)
                if genome is None or genome in seen:
                    continue
                seen.add(genome)
                involved.append(genome)
        if len(involved) < 2:
            log(f"[UnlimitedSynteny] No cross-genome block for {gene}")
            continue
        windows = {}
        for genome in involved:
            data = genomes[genome]
            ranks = {}
            for chromosome, names in data["order"].items():
                for index, name in enumerate(names):
                    ranks[name] = (chromosome, index)
            candidates = [other for first, second in pairs
                          if gene in (first, second)
                          for other in (first, second)
                          if gene2genome.get(other) == genome]
            if not candidates:
                continue
            chromosomes = {ranks[name][0] for name in candidates
                           if name in ranks}
            chromosome = sorted(chromosomes)[0]
            indices = [ranks[name][1] for name in candidates
                       if name in ranks and ranks[name][0] == chromosome]
            if not indices:
                continue
            low = max(0, min(indices) - flank)
            high = min(len(data["order"][chromosome]) - 1, max(indices) + flank)
            windows[genome] = (chromosome, data["order"][chromosome][low:high + 1])
        if len(windows) < 2:
            continue
        blocks.append((gene, windows))
    if not blocks:
        raise ValueError("No block could be drawn for the selected genes.")
    blocks = blocks[:max(1, int(max_panels))]

    columns = min(2, len(blocks))
    rows = (len(blocks) + columns - 1) // columns
    figure, axes = plt.subplots(rows, columns,
                                figsize=(7.5 * columns, 3.2 * rows),
                                squeeze=False)
    drawn_links = 0
    for index, (anchor, windows) in enumerate(blocks):
        axis = axes[index // columns][index % columns]
        genome_names = list(windows)
        positions = {}
        for row_index, genome in enumerate(genome_names):
            chromosome, names = windows[genome]
            for slot, name in enumerate(names):
                positions[name] = (slot, row_index)
                info = genomes[genome]["genes"][name]
                strand = info["strand"]
                is_anchor = name == anchor
                color = "#e01b24" if is_anchor else "#3584e4"
                if strand == "-":
                    low, width = slot - 0.4, 0.8
                    axis.add_patch(FancyArrow(
                        low + width, row_index - 0.18, -width, 0.36,
                        width=0.14, head_width=0.3, head_length=0.18,
                        length_includes_head=True, facecolor=color,
                        edgecolor="#241f31", linewidth=0.4, zorder=3,
                    ))
                else:
                    axis.add_patch(FancyArrow(
                        slot - 0.4, row_index - 0.18, 0.8, 0.36,
                        width=0.14, head_width=0.3, head_length=0.18,
                        length_includes_head=True, facecolor=color,
                        edgecolor="#241f31", linewidth=0.4, zorder=3,
                    ))
                axis.text(slot, row_index - 0.36, name, rotation=45,
                          fontsize=4.5, ha="right", va="top")
            axis.text(-0.9, row_index, f"{genome} ({chromosome})",
                      fontsize=6, ha="right", va="center")
        for first, second in pairs:
            if first not in positions or second not in positions:
                continue
            x1, y1 = positions[first]
            x2, y2 = positions[second]
            if y1 == y2:
                continue
            color = "#c01c28" if anchor in (first, second) else "#77767b"
            axis.annotate("", xy=(x2, y2), xytext=(x1, y1),
                          arrowprops={"arrowstyle": "-", "color": color,
                                      "alpha": 0.6, "linewidth": 0.8,
                                      "connectionstyle": "arc3,rad=0.18"})
            drawn_links += 1
        width = max(len(names) for _chromosome, names in windows.values())
        axis.set_xlim(-1.5, width - 0.4)
        axis.set_ylim(len(genome_names) - 0.3, -1.1)
        axis.set_title(anchor, fontsize=9)
        axis.axis("off")
    for index in range(len(blocks), rows * columns):
        axes[index // columns][index % columns].axis("off")
    figure.subplots_adjust(left=0.08, right=0.98, top=0.93, bottom=0.04,
                           wspace=0.12, hspace=0.25)
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[UnlimitedSynteny] {len(blocks)} panel(s), {drawn_links} link(s)")
    log(f"[UnlimitedSynteny] Wrote {out_png}")
    return {"out_path": out_png, "panels": len(blocks),
            "links": drawn_links}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class UnlimitedSyntenyController(GxfPageController):
    def setup(self):
        self.gxf_entry = self.builder.get_object("gxf_entry")
        self.gxf_btn = self.builder.get_object("gxf_btn")
        self.gxf_textview = self.builder.get_object("gxf_textview")
        self.collinear_entry = self.builder.get_object("collinear_entry")
        self.collinear_btn = self.builder.get_object("collinear_btn")
        self.collinear_textview = self.builder.get_object("collinear_textview")
        self.genes_textview = self.builder.get_object("genes_textview")
        self.flank_spin = self.builder.get_object("flank_spin")
        self.max_spin = self.builder.get_object("max_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.gxf_btn, self.gxf_entry, self.window,
                          mode="open", title="Select Simplified GFF List")
        bind_file_chooser(self.collinear_btn, self.collinear_entry,
                          self.window, mode="open",
                          title="Select Collinearity File List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Synteny Figure")
        for entry in (self.gxf_entry, self.collinear_entry,
                      self.output_entry):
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

    def _text(self, view):
        buffer = view.get_buffer()
        return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)

    def _on_run_clicked(self, _button):
        try:
            gxf_paths = read_paths(self.gxf_entry.get_text().strip(),
                                   self._text(self.gxf_textview))
            collinear_paths = read_paths(
                self.collinear_entry.get_text().strip(),
                self._text(self.collinear_textview),
            )
        except ValueError as error:
            self._append_log(f"[UnlimitedSynteny] Error: {error}")
            return
        genes = read_gene_list(self._text(self.genes_textview))
        if not gxf_paths or not collinear_paths or not genes:
            self._append_log(
                "[UnlimitedSynteny] Error: provide GFFs, collinearity files "
                "and at least one gene."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(gxf_paths[0]) or "."
            output = os.path.join(directory, "UnlimitedSynteny.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[UnlimitedSynteny] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[UnlimitedSynteny] Error: {error}")
                self._set_result(
                    f"# Unlimited Synteny Plot for MCScanX\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[UnlimitedSynteny] Done.")
            self._set_result(
                "# Unlimited Synteny Plot for MCScanX\n"
                f"Panels: {stats['panels']}\n"
                f"Links: {stats['links']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: unlimited_synteny_plot(
                gxf_paths, collinear_paths, genes, output,
                flank=int(self.flank_spin.get_value()),
                max_panels=int(self.max_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
