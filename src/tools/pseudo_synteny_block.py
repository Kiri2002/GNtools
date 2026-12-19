# pseudo_synteny_block.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Pseudo Synteny Gene Block: mine a homologous block around a query gene by
# BLASTing its flanking genes against a subject genome.

import os
import shutil
import subprocess
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

from gntools.tools.orf_utils import reverse_complement  # noqa: E402


def read_fasta(path):
    if not os.path.isfile(path):
        raise ValueError(f"FASTA file not found: {path}")
    records = {}
    order = []
    header = None
    parts = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    records[header] = "".join(parts)
                    order.append(header)
                header = line[1:].split()[0]
                parts = []
            elif header is not None:
                parts.append(line.strip())
    if header is not None:
        records[header] = "".join(parts)
        order.append(header)
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    return records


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
    if not genes:
        raise ValueError("The simplified GFF has no usable gene rows.")
    return genes, order


def _gene_sequence(genome, info):
    sequence = genome[info["chromosome"]][info["start"] - 1:info["end"]]
    return reverse_complement(sequence) if info["strand"] == "-" else sequence


def blast_genes(query_records, subject_fasta, evalue=1e-5, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    makeblastdb = shutil.which("makeblastdb")
    blastn = shutil.which("blastn")
    if not makeblastdb or not blastn:
        raise ValueError("NCBI BLAST+ (makeblastdb/blastn) is required.")
    workdir = tempfile.mkdtemp(prefix="gntools-pseudosyn-")
    try:
        query_path = os.path.join(workdir, "query.fa")
        with open(query_path, "w", encoding="utf-8", newline="\n") as writer:
            for name, sequence in query_records:
                writer.write(f">{name}\n{sequence}\n")
        database = os.path.join(workdir, "subject")
        subprocess.run(
            [makeblastdb, "-in", subject_fasta, "-dbtype", "nucl",
             "-out", database],
            check=True, capture_output=True, text=True,
        )
        result = subprocess.run(
            [blastn, "-query", query_path, "-db", database,
             "-outfmt", "6 qseqid sseqid pident sstart send evalue bitscore",
             "-evalue", str(evalue), "-max_target_seqs", "5"],
            check=True, capture_output=True, text=True,
        )
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    best = {}
    for line in result.stdout.splitlines():
        columns = line.split("\t")
        if len(columns) < 7:
            continue
        query, subject = columns[0], columns[1]
        start, end = int(columns[3]), int(columns[4])
        if start > end:
            start, end = end, start
        record = {
            "query": query, "chromosome": subject, "start": start,
            "end": end, "identity": float(columns[2]),
            "evalue": columns[5], "bitscore": float(columns[6]),
        }
        current = best.get(query)
        if current is None or record["bitscore"] > current["bitscore"]:
            best[query] = record
    return best


def _subject_gene_for_hit(hit, subject_genes, subject_order):
    chromosome = hit["chromosome"]
    best_name = None
    best_overlap = 0
    for name in subject_order.get(chromosome, []):
        info = subject_genes[name]
        overlap = min(hit["end"], info["end"]) - max(hit["start"],
                                                      info["start"])
        if overlap > best_overlap:
            best_overlap = overlap
            best_name = name
    return best_name


def pseudo_synteny_block(query_genome, query_gxf, subject_genome, subject_gxf,
                         query_gene, out_png, flank=4, evalue=1e-5,
                         hits_path="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    query_sequences = read_fasta(query_genome)
    subject_sequences = read_fasta(subject_genome)
    query_genes, query_order = read_gxf(query_gxf)
    subject_genes, subject_order = read_gxf(subject_gxf)
    if query_gene not in query_genes:
        raise ValueError(f"Query gene {query_gene} is not in the query GFF.")
    chromosome = query_genes[query_gene]["chromosome"]
    names = query_order[chromosome]
    index = names.index(query_gene)
    low = max(0, index - flank)
    high = min(len(names) - 1, index + flank)
    window_genes = names[low:high + 1]
    query_records = []
    for name in window_genes:
        info = query_genes[name]
        if info["chromosome"] not in query_sequences:
            raise ValueError(f"Chromosome {info['chromosome']} is missing "
                             "from the query genome.")
        query_records.append((name, _gene_sequence(query_sequences, info)))
    log(f"[PseudoSynteny] BLASTing {len(query_records)} query gene(s)")
    best = blast_genes(query_records, subject_genome, evalue=evalue, log=log)
    mapped = {}
    for name, hit in best.items():
        subject_name = _subject_gene_for_hit(hit, subject_genes, subject_order)
        if subject_name is None:
            continue
        mapped[name] = (subject_name, hit)
    if not mapped:
        raise ValueError("No query gene hit a subject gene.")
    subject_names = [pair[0] for pair in mapped.values()]
    chromosomes = {subject_genes[name]["chromosome"] for name in subject_names}
    subject_chromosome = sorted(chromosomes)[0]
    ranks = [subject_order[subject_chromosome].index(name)
             for name in subject_names
             if subject_genes[name]["chromosome"] == subject_chromosome]
    subject_window = subject_order[subject_chromosome][
        max(0, min(ranks) - flank):min(len(subject_order[subject_chromosome]),
                                       max(ranks) + flank + 1)]

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    figure, axis = plt.subplots(figsize=(12.0, 3.0))
    positions = {}
    for slot, name in enumerate(window_genes):
        positions[name] = (slot, 1.0)
        color = "#c01c28" if name == query_gene else "#3584e4"
        axis.add_patch(Rectangle((slot - 0.4, 0.9), 0.8, 0.2,
                                 facecolor=color, edgecolor="#241f31",
                                 linewidth=0.4, zorder=3))
        axis.text(slot, 0.85, name, rotation=45, fontsize=6, ha="right",
                  va="top")
    for slot, name in enumerate(subject_window):
        positions[("subject", name)] = (slot, 0.0)
        hit = next((pair[1] for pair in mapped.values()
                    if pair[0] == name), None)
        color = "#26a269" if hit else "#9a9996"
        axis.add_patch(Rectangle((slot - 0.4, -0.1), 0.8, 0.2,
                                 facecolor=color, edgecolor="#241f31",
                                 linewidth=0.4, zorder=3))
        axis.text(slot, -0.15, name, rotation=45, fontsize=6, ha="right",
                  va="top")
    links = 0
    for name, (subject_name, hit) in mapped.items():
        if name not in positions or ("subject", subject_name) not in positions:
            continue
        x1, y1 = positions[name]
        x2, y2 = positions[("subject", subject_name)]
        axis.annotate("", xy=(x2, y2), xytext=(x1, y1),
                      arrowprops={"arrowstyle": "-", "color": "#77767b",
                                  "alpha": 0.7, "linewidth": 1.0,
                                  "connectionstyle": "arc3,rad=0.15"})
        links += 1
    axis.text(-0.8, 1.0, "Query", ha="right", va="center", fontsize=8)
    axis.text(-0.8, 0.0, "Subject", ha="right", va="center", fontsize=8)
    axis.set_xlim(-3.0, max(len(window_genes), len(subject_window)) + 1.0)
    axis.set_ylim(-0.8, 1.4)
    axis.axis("off")
    axis.set_title(f"Pseudo Synteny Block around {query_gene}", fontsize=10)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)

    table = ["QueryGene\tSubjectGene\tIdentity\tE-value\tBitscore"]
    for name in window_genes:
        if name not in mapped:
            continue
        subject_name, hit = mapped[name]
        table.append(f"{name}\t{subject_name}\t{hit['identity']:.2f}\t"
                     f"{hit['evalue']}\t{hit['bitscore']:g}")
    text = "\n".join(table)
    if hits_path:
        with open(hits_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(text + "\n")
        log(f"[PseudoSynteny] Wrote {hits_path}")
    log(f"[PseudoSynteny] {links} link(s)")
    log(f"[PseudoSynteny] Wrote {out_png}")
    return {"out_path": out_png, "links": links, "table": text,
            "hits_path": hits_path}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    apply_blast_defaults, evalue_float,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class PseudoSyntenyController(GxfPageController):
    def setup(self):
        for name in ("query_genome", "query_gxf", "subject_genome",
                     "subject_gxf", "gene", "table", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
        for name in ("query_genome", "query_gxf", "subject_genome",
                     "subject_gxf", "table", "output"):
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.flank_spin = self.builder.get_object("flank_spin")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        apply_blast_defaults(self.evalue_entry)

        bind_file_chooser(self.query_genome_btn, self.query_genome_entry,
                          self.window, mode="open",
                          title="Select Query Genome FASTA")
        bind_file_chooser(self.query_gxf_btn, self.query_gxf_entry,
                          self.window, mode="open",
                          title="Select Query Simplified GFF")
        bind_file_chooser(self.subject_genome_btn, self.subject_genome_entry,
                          self.window, mode="open",
                          title="Select Subject Genome FASTA")
        bind_file_chooser(self.subject_gxf_btn, self.subject_gxf_entry,
                          self.window, mode="open",
                          title="Select Subject Simplified GFF")
        bind_file_chooser(self.table_btn, self.table_entry, self.window,
                          mode="save", title="Save Hit Table")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Block Figure")
        for name in ("query_genome", "query_gxf", "subject_genome",
                     "subject_gxf", "table", "output"):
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
        paths = [self.query_genome_entry.get_text().strip(),
                 self.query_gxf_entry.get_text().strip(),
                 self.subject_genome_entry.get_text().strip(),
                 self.subject_gxf_entry.get_text().strip()]
        for path in paths:
            if not path or not os.path.isfile(path):
                self._append_log(
                    "[PseudoSynteny] Error: select the query/subject genome "
                    "and GFF files."
                )
                return
        gene = self.gene_entry.get_text().strip()
        if not gene:
            self._append_log("[PseudoSynteny] Error: enter a query gene.")
            return
        try:
            evalue = evalue_float(self.evalue_entry)
        except ValueError:
            self._append_log("[PseudoSynteny] Error: invalid E-value.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(paths[0]) or "."
            output = os.path.join(directory, "PseudoSyntenyBlock.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        table = self.table_entry.get_text().strip()
        self._append_log("[PseudoSynteny] Mining block ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PseudoSynteny] Error: {error}")
                self._set_result(
                    f"# Pseudo Synteny Gene Block\n\nError:\n{error}\n"
                )
                return
            self._append_log("[PseudoSynteny] Done.")
            preview = stats["table"]
            if len(preview) > 200000:
                preview = preview[:200000] + "\n... (see table file)"
            self._set_result(
                "# Pseudo Synteny Gene Block\n"
                f"Query gene: {gene}\n"
                f"Links: {stats['links']}\n"
                f"Image: {stats['out_path']}\n"
                + (f"Table: {stats['hits_path']}\n" if stats["hits_path"] else "")
                + "\n" + preview + "\n"
            )

        self.run_in_background(
            lambda: pseudo_synteny_block(
                paths[0], paths[1], paths[2], paths[3], gene, output,
                flank=int(self.flank_spin.get_value()),
                evalue=evalue, hits_path=table, log=self._append_log,
            ),
            done,
        )
