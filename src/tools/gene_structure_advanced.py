# gene_structure_advanced.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Gene Structure View (Advanced): gene models from GFF3/GTF with optional
# protein domains, exon numbers, renaming and Newick ordering.

import colorsys
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_renaming(path):
    if not path:
        return {}
    if not os.path.isfile(path):
        raise ValueError(f"Renaming file not found: {path}")
    mapping = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) >= 2:
                mapping[columns[0]] = columns[1]
    return mapping


def read_domains(path, text):
    domains = {}
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"Domain file not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    for line in raw.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        line = line.lstrip(">")
        columns = line.split()
        if len(columns) < 3:
            continue
        try:
            start = int(columns[1])
            end = int(columns[2])
        except ValueError:
            continue
        if end < start:
            start, end = end, start
        label = " ".join(columns[3:]) or columns[0]
        domains.setdefault(columns[0], []).append((start, end, label))
    return domains


def read_tree_order(path):
    if not path:
        return []
    if not os.path.isfile(path):
        raise ValueError(f"Tree file not found: {path}")
    from Bio import Phylo

    tree = Phylo.read(path, "newick")
    return [terminal.name for terminal in tree.get_terminals()
            if terminal.name]


def _label_colors(labels):
    palette = {}
    for index, label in enumerate(sorted(labels)):
        hue = (index * 0.618033988749895) % 1.0
        red, green, blue = colorsys.hsv_to_rgb(hue, 0.6, 0.82)
        palette[label] = (red, green, blue)
    return palette


def gene_structure_advanced(gxf_path, out_png, domain_file="",
                            domain_text="", renaming_file="", tree_file="",
                            max_genes=40, show_exon_numbers=True,
                            show_strand=True, gradient=True,
                            title="Gene Structure (Advanced)", dpi=150,
                            log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(gxf_path):
        raise ValueError(f"Annotation not found: {gxf_path}")
    from gntools.tools.gene_structure_gxf import load_models

    models = load_models(gxf_path, log=log)
    renaming = read_renaming(renaming_file)
    domains = read_domains(domain_file, domain_text)
    tree_order = read_tree_order(tree_file)
    by_gene = {}
    gene_order = []
    for model in models:
        gene = model["gene"]
        if gene not in by_gene:
            by_gene[gene] = []
            gene_order.append(gene)
        by_gene[gene].append(model)
    if tree_order:
        ordered = [gene for gene in tree_order if gene in by_gene]
        ordered += [gene for gene in gene_order if gene not in ordered]
        gene_order = ordered
    if len(gene_order) > max_genes:
        log(f"[GeneStructureAdvanced] Keeping the first {max_genes} genes")
        gene_order = gene_order[:max_genes]

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle

    labels = set()
    for gene in gene_order:
        for model in by_gene[gene]:
            for transcript_id in [model["id"], model["gene"]]:
                for _start, _end, label in domains.get(transcript_id, []):
                    labels.add(label)
    palette = _label_colors(labels)
    height = max(2.5, 0.62 * len(gene_order) + 1.6)
    figure, axis = plt.subplots(figsize=(11.0, height))
    domain_rows = 0
    for row, gene in enumerate(gene_order):
        y = len(gene_order) - row
        transcripts = by_gene[gene]
        span_start = min(model["start"] for model in transcripts)
        span_end = max(model["end"] for model in transcripts)
        axis.text(span_start - (span_end - span_start) * 0.02, y,
                  renaming.get(gene, gene), ha="right", va="center",
                  fontsize=7)
        for model in transcripts:
            exon_y = y + 0.08
            for index, (start, end) in enumerate(model["exons"]):
                axis.add_patch(Rectangle(
                    (start, exon_y - 0.09), end - start, 0.18,
                    facecolor="#1c71d8", edgecolor="#1a5fb4",
                    linewidth=0.4, zorder=2))
                if show_exon_numbers:
                    axis.text((start + end) / 2.0, exon_y + 0.13,
                              str(index + 1), ha="center", va="bottom",
                              fontsize=5, color="#5e5c64")
            if len(model["exons"]) > 1:
                axis.plot([model["start"], model["end"]],
                          [exon_y, exon_y], color="#77767b", linewidth=0.7,
                          zorder=1)
                if show_strand and model["strand"] == "-":
                    for fraction in (0.3, 0.5, 0.7):
                        x = model["start"] + (model["end"] - model["start"]) * fraction
                        axis.add_patch(Polygon(
                            [(x, exon_y + 0.06), (x, exon_y - 0.06),
                             (x - (model["end"] - model["start"]) * 0.01,
                              exon_y)], closed=True, facecolor="#77767b",
                            edgecolor="none"))
            domains_for_model = (domains.get(model["id"], [])
                                 + domains.get(model["gene"], []))
            if domains_for_model:
                domain_rows += len(domains_for_model)
                coding = max(sum(end - start + 1
                                 for start, end in model["exons"]), 1)
                protein_length = max(coding // 3, 1)
                span = max(model["end"] - model["start"], 1)

                def aa_to_genome(position):
                    base = min(max(position, 1) * 3, coding)
                    walked = 0
                    for exon_start, exon_end in model["exons"]:
                        length = exon_end - exon_start + 1
                        if walked + length >= base:
                            return exon_start + (base - walked) - 1
                        walked += length
                    return model["end"]

                for start, end, label in sorted(domains_for_model):
                    start = max(1, min(start, protein_length))
                    end = max(start + 1, min(end, protein_length))
                    domain_x1 = aa_to_genome(start)
                    domain_x2 = aa_to_genome(end)
                    axis.add_patch(Rectangle(
                        (domain_x1, exon_y - 0.34),
                        max(domain_x2 - domain_x1, span * 0.01), 0.16,
                        facecolor=palette[label], edgecolor="#241f31",
                        linewidth=0.3, zorder=2,
                    ))
                    if gradient and end - start >= protein_length * 0.05:
                        axis.text((domain_x1 + domain_x2) / 2.0,
                                  exon_y - 0.38, label, ha="center",
                                  va="top", fontsize=4.5,
                                  color="#3d3846")
    axis.set_xlim(0, max(model["end"] for models in by_gene.values()
                         for model in models) * 1.02)
    axis.set_ylim(0, len(gene_order) + 1)
    axis.set_yticks([])
    axis.set_xlabel("Genome position (bp)")
    if title:
        axis.set_title(title)
    handles = [
        plt.Line2D([0], [0], marker="s", color="none",
                   markerfacecolor=palette[label], markeredgecolor="#241f31",
                   markersize=7, label=label)
        for label in sorted(palette)
    ]
    if handles:
        axis.legend(handles=handles, loc="lower right", fontsize=6,
                    frameon=False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GeneStructureAdvanced] {len(gene_order)} gene(s), "
        f"{domain_rows} domain(s)")
    log(f"[GeneStructureAdvanced] Wrote {out_png}")
    return {"out_path": out_png, "genes": len(gene_order),
            "domains": domain_rows}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GeneStructureAdvancedController(GxfPageController):
    def setup(self):
        for name in ("gxf", "domain", "renaming", "tree", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.domain_textview = self.builder.get_object("domain_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.exon_check = self.builder.get_object("exon_check")
        self.strand_check = self.builder.get_object("strand_check")
        self.gradient_check = self.builder.get_object("gradient_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.gxf_btn, self.gxf_entry, self.window,
                          mode="open", title="Select Annotation")
        bind_file_chooser(self.domain_btn, self.domain_entry, self.window,
                          mode="open", title="Select Domain List")
        bind_file_chooser(self.renaming_btn, self.renaming_entry, self.window,
                          mode="open", title="Select Renaming Map")
        bind_file_chooser(self.tree_btn, self.tree_entry, self.window,
                          mode="open", title="Select Newick Tree")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Figure")
        for name in ("gxf", "domain", "renaming", "tree", "output"):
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
        gxf = self.gxf_entry.get_text().strip()
        if not gxf or not os.path.isfile(gxf):
            self._append_log(
                "[GeneStructureAdvanced] Error: select an annotation."
            )
            return
        domain_file = self.domain_entry.get_text().strip()
        if domain_file and not os.path.isfile(domain_file):
            self._append_log(
                "[GeneStructureAdvanced] Error: domain file not found."
            )
            return
        buffer = self.domain_textview.get_buffer()
        domain_text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if domain_file:
            domain_text = ""
        renaming_file = self.renaming_entry.get_text().strip()
        if renaming_file and not os.path.isfile(renaming_file):
            self._append_log(
                "[GeneStructureAdvanced] Error: renaming file not found."
            )
            return
        tree_file = self.tree_entry.get_text().strip()
        if tree_file and not os.path.isfile(tree_file):
            self._append_log(
                "[GeneStructureAdvanced] Error: tree file not found."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(gxf) or "."
            output = os.path.join(directory, "GeneStructureAdvanced.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[GeneStructureAdvanced] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(
                    f"[GeneStructureAdvanced] Error: {error}"
                )
                self._set_result(
                    "# Gene Structure View (Advanced)\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[GeneStructureAdvanced] Done.")
            self._set_result(
                "# Gene Structure View (Advanced)\n"
                f"Genes: {stats['genes']}\n"
                f"Domains: {stats['domains']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gene_structure_advanced(
                gxf, output,
                domain_file=domain_file, domain_text=domain_text,
                renaming_file=renaming_file, tree_file=tree_file,
                max_genes=int(self.max_spin.get_value()),
                show_exon_numbers=self.exon_check.get_active(),
                show_strand=self.strand_check.get_active(),
                gradient=self.gradient_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
