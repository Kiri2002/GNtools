# genome_analysis_init.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Genome Analysis Init: standardise a genome + annotation into prefixed
# genome/cds/pep FASTA files and a representative GFF3.

import os
import re
import tempfile

from gntools.tools.gxf_id_prefix import prefix_gxf
from gntools.tools.gxf_representative_gxf import (
    DEFAULT_ATTACH,
    representative_gxf,
)
from gntools.tools.gxf_sequences_extract import (
    detect_gxf_file_type,
    iter_gxf_records,
)
from gntools.tools.orf_utils import (
    reverse_complement,
    translate_sequence,
    wrap_sequence,
)

_MISSING_FASTA_SUFFIX = re.compile(r"\.f(ast|n)a$", re.IGNORECASE)
_MISSING_GXF_SUFFIX = re.compile(r"\.g(t|f)f3?$", re.IGNORECASE)


def read_genome(path):
    if not os.path.isfile(path):
        raise ValueError(f"Genome FASTA not found: {path}")
    raw_lines = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        raw_lines = handle.readlines()
    records = []
    header = None
    body = []
    for line in raw_lines:
        if line.startswith(">"):
            if header is not None:
                records.append((header, body))
            header = line.rstrip("\r\n")
            body = []
        elif header is not None:
            body.append(line)
    if header is not None:
        records.append((header, body))
    if not records:
        raise ValueError("No FASTA records were found in the genome.")
    sequences = {}
    for header, body in records:
        identifier = re.sub(r"^>\s*", "", header).split()[0]
        sequences[identifier] = "".join(part.strip() for part in body)
    return records, sequences


def write_prefixed_fasta(records, path, prefix=""):
    with open(path, "w", encoding="utf-8", newline="\n") as writer:
        for header, body in records:
            identifier = re.sub(r"^>\s*", "", header).split()[0]
            writer.write(f">{prefix}{identifier}\n")
            for line in body:
                writer.write(line.rstrip("\r\n") + "\n")


def _find_attribute(attributes, keys):
    for key in keys:
        if key in attributes:
            values = attributes[key]
            if values:
                return next(iter(values))
    return None


def extract_cds(genome_sequences, gxf_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    gxf_type = detect_gxf_file_type(gxf_path)
    regions = {}
    order = []
    for record in iter_gxf_records(gxf_path, gxf_type):
        if not re.search(r"cds", record["feature"], re.IGNORECASE):
            continue
        parent = _find_attribute(record["attrs"], ("Parent", "transcript_id"))
        if not parent:
            continue
        if parent in regions:
            regions[parent].append(record)
        else:
            regions[parent] = [record]
            order.append(parent)
    sequences = []
    for parent in order:
        records = regions[parent]
        chromosome = records[0]["chrom"]
        if chromosome not in genome_sequences:
            log(f"[GAInit] Missing chromosome {chromosome} for {parent}")
            continue
        plus = records[0]["strand"] != "-"
        pieces = []
        for record in sorted(records, key=lambda item: (item["start"], item["end"])):
            pieces.append(genome_sequences[chromosome][record["start"] - 1:
                                                         record["end"]])
        sequence = "".join(pieces)
        if not plus:
            sequence = reverse_complement(sequence)
        sequences.append((parent, sequence))
    if not sequences:
        raise ValueError("No CDS features could be extracted.")
    log(f"[GAInit] Extracted {len(sequences)} CDS sequence(s)")
    return sequences


def genome_analysis_init(genome_path, gxf_path, out_dir, prefix="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(genome_path):
        raise ValueError(f"Genome FASTA not found: {genome_path}")
    if not os.path.isfile(gxf_path):
        raise ValueError(f"GXF file not found: {gxf_path}")
    os.makedirs(out_dir, exist_ok=True)
    records, sequences = read_genome(genome_path)
    log(f"[GAInit] {len(records)} genome sequence(s)")

    temp_dir = tempfile.mkdtemp(prefix="gntools-gainit-")
    representative_path = os.path.join(temp_dir, "representative.gxf")
    try:
        representative_gxf(gxf_path, representative_path, "CDS",
                           DEFAULT_ATTACH)
        log("[GAInit] Representative records selected")
        cds_records = extract_cds(sequences, representative_path, log=log)
        pep_records = [(name, wrap_sequence(translate_sequence(sequence)))
                       for name, sequence in cds_records]

        genome_stem = os.path.basename(genome_path)
        genome_stem = _MISSING_FASTA_SUFFIX.sub("", genome_stem)
        gxf_stem = os.path.basename(gxf_path)
        gxf_stem = _MISSING_GXF_SUFFIX.sub("", gxf_stem)

        genome_out = os.path.join(out_dir, f"{genome_stem}.genome.fa")
        cds_out = os.path.join(out_dir, f"{genome_stem}.cds")
        pep_out = os.path.join(out_dir, f"{genome_stem}.pep")
        gxf_out = os.path.join(out_dir, f"{gxf_stem}.representative.gff3")

        write_prefixed_fasta(records, genome_out, prefix)
        with open(cds_out, "w", encoding="utf-8", newline="\n") as writer:
            for name, sequence in cds_records:
                writer.write(f">{prefix}{name}\n")
                writer.write(wrap_sequence(sequence) + "\n")
        with open(pep_out, "w", encoding="utf-8", newline="\n") as writer:
            for name, sequence in pep_records:
                writer.write(f">{prefix}{name}\n")
                writer.write(sequence + "\n")
        if prefix:
            prefix_gxf(representative_path, gxf_out, prefix)
        else:
            with open(representative_path, "r", encoding="utf-8",
                      errors="replace") as reader:
                with open(gxf_out, "w", encoding="utf-8",
                          newline="\n") as writer:
                    writer.write(reader.read())
        log(f"[GAInit] Wrote {genome_out}")
        log(f"[GAInit] Wrote {cds_out}")
        log(f"[GAInit] Wrote {pep_out}")
        log(f"[GAInit] Wrote {gxf_out}")
        return {
            "genome": genome_out, "cds": cds_out, "pep": pep_out,
            "gxf": gxf_out, "sequences": len(records),
            "cds_count": len(cds_records),
        }
    finally:
        for name in os.listdir(temp_dir):
            try:
                os.unlink(os.path.join(temp_dir, name))
            except OSError:
                pass
        try:
            os.rmdir(temp_dir)
        except OSError:
            pass


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GenomeAnalysisInitController(GxfPageController):
    def setup(self):
        self.genome_entry = self.builder.get_object("genome_entry")
        self.genome_btn = self.builder.get_object("genome_btn")
        self.gxf_entry = self.builder.get_object("gxf_entry")
        self.gxf_btn = self.builder.get_object("gxf_btn")
        self.prefix_entry = self.builder.get_object("prefix_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.genome_btn, self.genome_entry, self.window,
                          mode="open", title="Select Genome FASTA")
        bind_file_chooser(self.gxf_btn, self.gxf_entry, self.window,
                          mode="open", title="Select GFF3/GTF")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="folder", title="Select Output Directory")
        for entry in (self.genome_entry, self.gxf_entry, self.output_entry):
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
        genome = self.genome_entry.get_text().strip()
        gxf = self.gxf_entry.get_text().strip()
        if not genome or not os.path.isfile(genome):
            self._append_log("[GAInit] Error: select the genome FASTA.")
            return
        if not gxf or not os.path.isfile(gxf):
            self._append_log("[GAInit] Error: select the GFF3/GTF file.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            output = os.path.join(os.path.dirname(genome) or ".",
                                  "GenomeAnalysisInit")
        self._append_log("[GAInit] Preparing genome files ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GAInit] Error: {error}")
                self._set_result(
                    f"# Genome Analysis Init\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GAInit] Done.")
            self._set_result(
                "# Genome Analysis Init\n"
                f"Genome: {stats['genome']}\n"
                f"CDS: {stats['cds']}\n"
                f"PEP: {stats['pep']}\n"
                f"GXF: {stats['gxf']}\n"
                f"CDS sequences: {stats['cds_count']}\n"
            )

        self.run_in_background(
            lambda: genome_analysis_init(
                genome, gxf, output,
                prefix=self.prefix_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
