# map_genes_on_genome.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Map Genes on Genome from Sequence Files: BLAST gene sequences against a
# genome, keep the best hit per gene, report a table and draw a genome map.

import os
import shutil
import subprocess
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_fasta(path):
    if not os.path.isfile(path):
        raise ValueError(f"FASTA file not found: {path}")
    records = []
    header = None
    parts = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts)))
                header = line[1:].strip()
                parts = []
            elif header is not None:
                parts.append(line.strip())
    if header is not None:
        records.append((header, "".join(parts)))
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    return records


def _tool_path(name):
    path = shutil.which(name)
    if not path:
        raise ValueError(
            f"{name} was not found on PATH; install NCBI BLAST+."
        )
    return path


def blast_best_hits(gene_path, genome_path, evalue=1e-5, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    makeblastdb = _tool_path("makeblastdb")
    blastn = _tool_path("blastn")
    workdir = tempfile.mkdtemp(prefix="gntools-mapgenes-")
    try:
        database = os.path.join(workdir, "genome")
        subprocess.run(
            [makeblastdb, "-in", genome_path, "-dbtype", "nucl",
             "-out", database],
            check=True, capture_output=True, text=True,
        )
        command = [
            blastn, "-query", gene_path, "-db", database,
            "-outfmt", "6 qseqid sseqid pident length mismatch gapopen "
                       "qstart qend sstart send evalue bitscore",
            "-evalue", str(evalue), "-max_target_seqs", "25",
        ]
        result = subprocess.run(command, check=True, capture_output=True,
                                text=True)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    best = {}
    for line in result.stdout.splitlines():
        columns = line.split("\t")
        if len(columns) < 12:
            continue
        query = columns[0]
        bitscore = float(columns[11])
        identity = float(columns[2])
        record = {
            "gene": query, "chromosome": columns[1],
            "start": min(int(columns[8]), int(columns[9])),
            "end": max(int(columns[8]), int(columns[9])),
            "strand": "+" if int(columns[9]) >= int(columns[8]) else "-",
            "identity": identity, "evalue": columns[10],
            "bitscore": bitscore,
        }
        current = best.get(query)
        if current is None or (bitscore, identity) > (current["bitscore"],
                                                      current["identity"]):
            best[query] = record
    hits = [best[key] for key in best]
    hits.sort(key=lambda item: (item["chromosome"], item["start"]))
    log(f"[MapGenes] {len(hits)} gene(s) mapped")
    return hits


def map_genes_on_genome(gene_path, genome_path, out_png, hits_path="",
                        evalue=1e-5, show_labels=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    genome_records = read_fasta(genome_path)
    lengths = [(header.split()[0].split("\t")[0], len(sequence))
               for header, sequence in genome_records]
    lengths.sort(key=lambda item: (-item[1], item[0]))
    hits = blast_best_hits(gene_path, genome_path, evalue=evalue, log=log)
    if not hits:
        raise ValueError("No BLAST hit passed the E-value threshold.")

    chromosomes = [(name, length) for name, length in lengths]
    max_length = max(length for _name, length in chromosomes) or 1
    tracks = {name: index for index, (name, _length) in enumerate(chromosomes)}

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    figure, axis = plt.subplots(figsize=(12.0, max(2.5, 0.8 * len(chromosomes)
                                                   + 1.2)))
    for name, length in chromosomes:
        y = tracks[name]
        axis.add_patch(Rectangle((0, y - 0.08), length, 0.16,
                                 facecolor="#9a9996", edgecolor="#241f31",
                                 linewidth=0.5, zorder=1))
        axis.text(-max_length * 0.008, y, f"{name} ({length} bp)",
                  ha="right", va="center", fontsize=7)
    for hit in hits:
        if hit["chromosome"] not in tracks:
            continue
        y = tracks[hit["chromosome"]]
        x = (hit["start"] + hit["end"]) / 2.0
        axis.plot([x, x], [y - 0.12, y + 0.14], color="#c01c28",
                  linewidth=1.4, zorder=3)
        if show_labels:
            axis.text(x, y + 0.2, hit["gene"], fontsize=5, rotation=90,
                      ha="center", va="bottom")
    axis.set_xlim(-max_length * 0.12, max_length * 1.015)
    axis.set_ylim(len(chromosomes) - 0.4, -0.8)
    axis.set_yticks([])
    axis.set_xlabel("Chromosome position (bp)")
    axis.set_title("Genes Mapped on Genome")
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)

    rows = ["Gene\tChromosome\tStart\tEnd\tStrand\tIdentity\tE-value\tBitscore"]
    for hit in hits:
        rows.append(
            f"{hit['gene']}\t{hit['chromosome']}\t{hit['start']}\t"
            f"{hit['end']}\t{hit['strand']}\t{hit['identity']:.2f}\t"
            f"{hit['evalue']}\t{hit['bitscore']:g}"
        )
    table = "\n".join(rows)
    if hits_path:
        with open(hits_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(table + "\n")
        log(f"[MapGenes] Wrote {hits_path}")
    log(f"[MapGenes] Wrote {out_png}")
    return {"out_path": out_png, "table": table, "hits": len(hits),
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


class MapGenesOnGenomeController(GxfPageController):
    def setup(self):
        self.genes_entry = self.builder.get_object("genes_entry")
        self.genes_btn = self.builder.get_object("genes_btn")
        self.genome_entry = self.builder.get_object("genome_entry")
        self.genome_btn = self.builder.get_object("genome_btn")
        self.table_entry = self.builder.get_object("table_entry")
        self.table_btn = self.builder.get_object("table_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        apply_blast_defaults(self.evalue_entry)
        self.labels_check = self.builder.get_object("labels_check")

        bind_file_chooser(self.genes_btn, self.genes_entry, self.window,
                          mode="open", title="Select Gene Sequences")
        bind_file_chooser(self.genome_btn, self.genome_entry, self.window,
                          mode="open", title="Select Genome FASTA")
        bind_file_chooser(self.table_btn, self.table_entry, self.window,
                          mode="save", title="Save Hit Table")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Genome Map")
        for entry in (self.genes_entry, self.genome_entry, self.table_entry,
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

    def _on_run_clicked(self, _button):
        genes = self.genes_entry.get_text().strip()
        genome = self.genome_entry.get_text().strip()
        if not genes or not os.path.isfile(genes):
            self._append_log("[MapGenes] Error: select the gene sequences.")
            return
        if not genome or not os.path.isfile(genome):
            self._append_log("[MapGenes] Error: select the genome FASTA.")
            return
        try:
            evalue = evalue_float(self.evalue_entry)
        except ValueError:
            self._append_log("[MapGenes] Error: invalid E-value.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(genome) or "."
            output = os.path.join(directory, "GenesOnGenome.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        table = self.table_entry.get_text().strip()
        self._append_log("[MapGenes] Running BLAST ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MapGenes] Error: {error}")
                self._set_result(
                    f"# Map Genes on Genome from Sequence Files\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[MapGenes] Done.")
            preview = stats["table"]
            if len(preview) > 200000:
                preview = preview[:200000] + "\n... (see table file)"
            self._set_result(
                "# Map Genes on Genome from Sequence Files\n"
                f"Genes mapped: {stats['hits']}\n"
                f"Image: {stats['out_path']}\n"
                + (f"Table: {stats['hits_path']}\n" if stats["hits_path"] else "")
                + "\n" + preview + "\n"
            )

        self.run_in_background(
            lambda: map_genes_on_genome(
                genes, genome, output,
                hits_path=table,
                evalue=evalue,
                show_labels=self.labels_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
