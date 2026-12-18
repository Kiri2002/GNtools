# synteny_path.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Find Gene Block Evolutionary Path by Gene Pairs: walks gene-pair links
# across several genomes and draws the regions/blocks reached at each step.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_gff(path):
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
    if not genes:
        raise ValueError("The simplified GFF has no usable gene rows.")
    return genes, order


def read_pairs(path):
    if not os.path.isfile(path):
        raise ValueError(f"Gene pair file not found: {path}")
    mapping = {}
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
            first, second = columns[0], columns[1]
            mapping.setdefault(first, set()).add(second)
            mapping.setdefault(second, set()).add(first)
    return mapping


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


def _genes_in_region(genes, order_map, chromosome, start, end):
    return [name for name in order_map.get(chromosome, [])
            if genes[name]["end"] >= start and genes[name]["start"] <= end]


def _parse_query(region, genes, order_map, flank=5):
    parts = [part for part in region.split("#") if part != ""]
    if len(parts) == 3:
        chromosome = parts[0]
        try:
            start, end = int(parts[1]), int(parts[2])
        except ValueError:
            raise ValueError("Region coordinates must be integers.") from None
        if start > end:
            start, end = end, start
        return chromosome, start, end
    if len(parts) == 2:
        first, second = parts
        if first not in genes or second not in genes:
            raise ValueError("Both genes in the region must exist in GFF 1.")
        if genes[first]["chromosome"] != genes[second]["chromosome"]:
            raise ValueError("The two genes are not on the same chromosome.")
        chromosome = genes[first]["chromosome"]
        start = min(genes[first]["start"], genes[second]["start"])
        end = max(genes[first]["end"], genes[second]["end"])
        return chromosome, start, end
    if len(parts) == 1:
        gene = parts[0]
        if gene not in genes:
            raise ValueError(f"Gene {gene} is not in GFF 1.")
        chromosome = genes[gene]["chromosome"]
        names = order_map[chromosome]
        index = names.index(gene)
        low = max(0, index - flank)
        high = min(len(names) - 1, index + flank)
        return chromosome, genes[names[low]]["start"], genes[names[high]]["end"]
    raise ValueError("Set a region like chr#start#end or geneA#geneB or gene.")


def find_path(gxf_paths, pair_map, region, max_rank_dist=10,
              min_block_size=5, flank=5, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    genomes = []
    for path in gxf_paths:
        genes, order = read_gff(path)
        genomes.append({"name": os.path.basename(path), "genes": genes,
                        "order": order})
    if not genomes:
        raise ValueError("Provide at least one simplified GFF.")
    first = genomes[0]
    chromosome, start, end = _parse_query(region, first["genes"],
                                          first["order"], flank=flank)
    layers = [{
        "name": first["name"], "regions": [{
            "chromosome": chromosome, "start": start, "end": end,
            "genes": _genes_in_region(first["genes"], first["order"],
                                      chromosome, start, end),
        }],
    }]
    links = {}
    for index in range(len(genomes) - 1):
        current = layers[-1]
        target = genomes[index + 1]
        partner_genes = set()
        for region_data in current["regions"]:
            for gene in region_data["genes"]:
                for partner in pair_map.get(gene, ()):
                    if partner in target["genes"]:
                        partner_genes.add(partner)
        if not partner_genes:
            log(f"[SyntenyPath] No links to {target['name']}")
            break
        groups = []
        by_chromosome = {}
        for gene in partner_genes:
            info = target["genes"][gene]
            by_chromosome.setdefault(info["chromosome"], []).append(gene)
        for chromosome_name, names in by_chromosome.items():
            ranks = {name: target["order"][chromosome_name].index(name)
                     for name in names}
            ordered = sorted(names, key=lambda name: ranks[name])
            group = [ordered[0]]
            for gene in ordered[1:]:
                if ranks[gene] - ranks[group[-1]] <= max_rank_dist:
                    group.append(gene)
                else:
                    groups.append((chromosome_name, group))
                    group = [gene]
            groups.append((chromosome_name, group))
        regions = []
        for chromosome_name, group in groups:
            if len(group) < max(1, int(min_block_size)):
                continue
            ordered = sorted(group, key=lambda name: target["order"][
                chromosome_name].index(name))
            positions = [target["genes"][name]["start"] for name in ordered]
            regions.append({
                "chromosome": chromosome_name, "start": min(positions),
                "end": max(positions), "genes": ordered,
            })
        if not regions:
            log(f"[SyntenyPath] No block reached {target['name']}")
            break
        layers.append({"name": target["name"], "regions": regions})
        links[index] = True
    return layers


def synteny_path_plot(gxf_paths, pair_path, region, out_png,
                      max_rank_dist=10, min_block_size=5, flank=5,
                      log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    pair_map = read_pairs(pair_path)
    layers = find_path(gxf_paths, pair_map, region,
                       max_rank_dist=max_rank_dist,
                       min_block_size=min_block_size, flank=flank, log=log)
    if len(layers) < 2:
        raise ValueError("No evolutionary path reached another genome.")
    genomes = []
    for path in gxf_paths:
        genes, order = read_gff(path)
        genomes.append({"genes": genes, "order": order})
    layer_index = [os.path.basename(path) for path in gxf_paths]

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    figure, axis = plt.subplots(figsize=(12.0, 1.6 * len(layers) + 1.0))
    positions = {}
    for row, layer in enumerate(layers):
        y = len(layers) - row - 1
        x_offset = 0.0
        for region_data in layer["regions"]:
            for slot, gene in enumerate(region_data["genes"]):
                x = x_offset + slot
                positions[(row, gene)] = (x, y)
                color = "#3584e4" if row % 2 == 0 else "#26a269"
                axis.add_patch(Rectangle((x - 0.38, y - 0.14), 0.76, 0.28,
                                         facecolor=color,
                                         edgecolor="#241f31", linewidth=0.4,
                                         zorder=2))
                axis.text(x, y - 0.24, gene, rotation=45, fontsize=6,
                          ha="right", va="top")
            x_offset += len(region_data["genes"]) + 2.0
        chromosome_names = sorted({region["chromosome"]
                                   for region in layer["regions"]})
        axis.text(-0.8, y, f"{layer['name']}\n({', '.join(chromosome_names)})",
                  fontsize=6, ha="right", va="center")
    drawn = 0
    for row in range(len(layers) - 1):
        for (current_row, gene), (x1, y1) in list(positions.items()):
            if current_row != row:
                continue
            for partner in pair_map.get(gene, ()):
                position = positions.get((row + 1, partner))
                if position is None:
                    continue
                x2, y2 = position
                axis.annotate("", xy=(x2, y2), xytext=(x1, y1),
                              arrowprops={"arrowstyle": "-", "color": "#77767b",
                                          "alpha": 0.6, "linewidth": 0.7,
                                          "connectionstyle": "arc3,rad=0.15"})
                drawn += 1
    max_x = max((x for x, _y in positions.values()), default=10.0)
    axis.set_xlim(-5.5, max_x + 2.5)
    axis.set_ylim(-1.0, len(layers))
    axis.axis("off")
    axis.set_title("Gene Block Evolutionary Path", fontsize=10)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[SyntenyPath] {len(layers)} layer(s), {drawn} link(s)")
    log(f"[SyntenyPath] Wrote {out_png}")
    return {"out_path": out_png, "layers": len(layers), "links": drawn}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SyntenyPathController(GxfPageController):
    def setup(self):
        self.gxf_entry = self.builder.get_object("gxf_entry")
        self.gxf_btn = self.builder.get_object("gxf_btn")
        self.gxf_textview = self.builder.get_object("gxf_textview")
        self.pairs_entry = self.builder.get_object("pairs_entry")
        self.pairs_btn = self.builder.get_object("pairs_btn")
        self.region_entry = self.builder.get_object("region_entry")
        self.rank_spin = self.builder.get_object("rank_spin")
        self.block_spin = self.builder.get_object("block_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.gxf_btn, self.gxf_entry, self.window,
                          mode="open", title="Select Simplified GFF List")
        bind_file_chooser(self.pairs_btn, self.pairs_entry, self.window,
                          mode="open", title="Select Gene Pair Table")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Path Figure")
        for entry in (self.gxf_entry, self.pairs_entry, self.output_entry):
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
        try:
            gxf_paths = read_paths(self.gxf_entry.get_text().strip(),
                                   self._text(self.gxf_textview))
        except ValueError as error:
            self._append_log(f"[SyntenyPath] Error: {error}")
            return
        pairs = self.pairs_entry.get_text().strip()
        region = self.region_entry.get_text().strip()
        if len(gxf_paths) < 2 or not pairs or not region:
            self._append_log(
                "[SyntenyPath] Error: provide at least two GFFs, a gene pair "
                "table and a region."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(gxf_paths[0]) or "."
            output = os.path.join(directory, "SyntenyPath.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[SyntenyPath] Tracing path ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SyntenyPath] Error: {error}")
                self._set_result(
                    f"# Find Gene Block Evolutionary Path by Gene Pairs\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[SyntenyPath] Done.")
            self._set_result(
                "# Find Gene Block Evolutionary Path by Gene Pairs\n"
                f"Layers: {stats['layers']}\n"
                f"Links: {stats['links']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: synteny_path_plot(
                gxf_paths, pairs, region, output,
                max_rank_dist=int(self.rank_spin.get_value()),
                min_block_size=int(self.block_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )

    def _text(self, view):
        buffer = view.get_buffer()
        return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)
