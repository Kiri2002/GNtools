# bam_state_assessor.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# BAM State Assessor: genome-wide coverage/depth and per-gene expression state
# from BAM file(s) and a gene annotation.

import os
import shutil
import subprocess

from gntools.tools.blast_xml_tables import _java_double_to_string


def _samtools():
    path = shutil.which("samtools")
    if not path:
        raise ValueError("samtools was not found on PATH.")
    return path


def read_gene_regions(gff_path):
    regions = []
    with open(gff_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            text = line.rstrip("\r\n")
            if not text or text.startswith("#"):
                continue
            columns = text.split("\t")
            if len(columns) < 5:
                columns = text.split()
            if len(columns) < 5:
                continue
            if columns[2].strip().lower() != "gene":
                continue
            try:
                start = int(columns[3])
                end = int(columns[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            regions.append((columns[0], start, end))
    return regions


def _depth(path, region=None):
    command = [_samtools(), "depth", "-a"]
    if region is not None:
        command += ["-r", f"{region[0]}:{region[1]}-{region[2]}"]
    command.append(path)
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise ValueError(
            "samtools depth failed: " + (result.stderr or "").strip()
        )
    return result.stdout


def _round2(value):
    return round(value * 100.0) / 100.0


def assess_bam(bam_path, gene_regions, coverage_threshold=70.0,
               depth_threshold=10.0, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    total_bases = 0
    covered_bases = 0
    total_depth = 0
    for line in _depth(bam_path).splitlines():
        columns = line.split("\t")
        if len(columns) < 3:
            continue
        total_bases += 1
        value = int(columns[2])
        total_depth += value
        if value > 0:
            covered_bases += 1
    coverage = _round2(covered_bases * 100.0 / total_bases) if total_bases else 0.0
    depth = _round2(total_depth * 1.0 / total_bases) if total_bases else 0.0
    expressed = 0
    for chromosome, start, end in gene_regions:
        length = end - start + 1
        if length <= 0:
            continue
        covered = 0
        summed = 0
        positions = 0
        for line in _depth(bam_path, (chromosome, start, end)).splitlines():
            columns = line.split("\t")
            if len(columns) < 3:
                continue
            value = int(columns[2])
            positions += 1
            summed += value
            if value > 0:
                covered += 1
        if positions == 0:
            continue
        breadth = covered * 100.0 / positions
        mean_depth = summed * 1.0 / positions
        if mean_depth >= depth_threshold and breadth >= coverage_threshold:
            expressed += 1
    log(f"[BamState] {os.path.basename(bam_path)}: "
        f"coverage {coverage}%, depth {depth}, "
        f"{expressed}/{len(gene_regions)} expressed")
    return {"coverage": coverage, "depth": depth,
            "total_genes": len(gene_regions), "expressed": expressed}


def bam_state_assessor(gff_path, bam_path, out_path, coverage_threshold=70.0,
                       depth_threshold=10.0, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(gff_path):
        raise ValueError(f"GFF file not found: {gff_path}")
    if os.path.isdir(bam_path):
        bams = sorted(
            os.path.join(bam_path, name) for name in os.listdir(bam_path)
            if name.endswith(".bam")
        )
    elif os.path.isfile(bam_path):
        bams = [bam_path]
    else:
        raise ValueError(f"BAM path not found: {bam_path}")
    if not bams:
        raise ValueError("No BAM files found.")
    gene_regions = read_gene_regions(gff_path)
    if not gene_regions:
        raise ValueError("The GFF has no 'gene' features.")
    lines = []
    for bam in bams:
        stats = assess_bam(
            bam, gene_regions,
            coverage_threshold=float(coverage_threshold),
            depth_threshold=float(depth_threshold),
            log=log,
        )
        lines.append(
            f"The coverage(ratio) of {bam} is "
            f"{_java_double_to_string(stats['coverage'])}%"
        )
        lines.append(
            f"The depth of {bam}' is {_java_double_to_string(stats['depth'])}"
        )
        lines.append(
            f"{bam}'s total gene number are {stats['total_genes']},"
            f"expressed gene number are {stats['expressed']}"
        )
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("\n".join(lines) + "\n")
    log(f"[BamState] Wrote {out_path}")
    return {"out_path": out_path, "bams": len(bams), "genes": len(gene_regions),
            "lines": lines}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class BamStateAssessorController(GxfPageController):
    def setup(self):
        for name in ("gff_entry", "bam_entry", "output_entry"):
            setattr(self, name, self.builder.get_object(name))
        for name in ("gff_btn", "bam_btn", "output_btn"):
            setattr(self, name, self.builder.get_object(name))
        self.coverage_spin = self.builder.get_object("coverage_spin")
        self.depth_spin = self.builder.get_object("depth_spin")
        bind_file_chooser(self.gff_btn, self.gff_entry, self.window,
                          mode="open", title="Select GFF/GTF File")
        bind_file_chooser(self.bam_btn, self.bam_entry, self.window,
                          mode="open", title="Select BAM File or Folder")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Report")
        for entry in (self.gff_entry, self.bam_entry, self.output_entry):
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
        gff = self.gff_entry.get_text().strip()
        bam = self.bam_entry.get_text().strip()
        if not gff or not os.path.isfile(gff):
            self._append_log("[BamState] Error: select the GFF file.")
            return
        if not bam or not os.path.exists(bam):
            self._append_log("[BamState] Error: select a BAM file or folder.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            output = os.path.join(
                os.path.dirname(gff) or ".", "BAMStateAssessor.report.txt"
            )
        self._append_log("[BamState] Assessing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BamState] Error: {error}")
                self._set_result(f"# BAM State Assessor\n\nError:\n{error}\n")
                return
            self._append_log("[BamState] Done.")
            self._set_result(
                "# BAM State Assessor\n"
                f"BAM files: {stats['bams']}\n"
                f"Genes: {stats['genes']}\n"
                f"Report: {stats['out_path']}\n\n"
                + "\n".join(stats["lines"]) + "\n"
            )

        self.run_in_background(
            lambda: bam_state_assessor(
                gff, bam, output,
                coverage_threshold=float(self.coverage_spin.get_value()),
                depth_threshold=float(self.depth_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
