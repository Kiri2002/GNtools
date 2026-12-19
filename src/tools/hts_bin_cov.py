# hts_bin_cov.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# SAM/BAM/CRAM BIN Cov and VCF BIN Cov: count alignments/variants per fixed
# genome bin.

import gzip
import os
import re
import shutil
import subprocess

MODES = ("Overlap", "StartPos", "EndPos")


def natural_key(name):
    return [int(part) if part.isdigit() else part.lower()
            for part in re.split(r"(\d+)", name)]


def _open_text(path):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _parse_cigar_end(position, cigar):
    if not cigar or cigar == "*":
        return position
    length = 0
    for count, operator in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        if operator in "MDN=X":
            length += int(count)
    return position + max(length, 1) - 1


def _alignment_rows(sam_path):
    if not os.path.isfile(sam_path):
        raise ValueError(f"Mapping file not found: {sam_path}")
    samtools = shutil.which("samtools")
    if not samtools:
        raise ValueError("samtools was not found on PATH.")
    command = [samtools, "view", "-h", sam_path]
    try:
        result = subprocess.run(command, check=True, capture_output=True,
                                text=True)
    except subprocess.CalledProcessError as error:
        raise ValueError(
            "samtools view failed: " + (error.stderr or "").strip()
        ) from None
    for line in result.stdout.splitlines():
        if not line or line.startswith("@"):
            continue
        fields = line.split("\t")
        if len(fields) < 6:
            continue
        try:
            flag = int(fields[1])
            position = int(fields[3])
        except ValueError:
            continue
        if flag & 4 or position <= 0:
            continue
        yield fields[2], position, _parse_cigar_end(position, fields[5])


def sam_bam_bin_cov(sam_path, out_path, bin_size=100000, mode="Overlap",
                    log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    bin_size = int(bin_size)
    if bin_size <= 0:
        raise ValueError("BIN size must be a positive integer.")
    if mode not in MODES:
        raise ValueError(f"Unknown count mode: {mode}")
    bins = {}
    alignments = 0
    for chromosome, start, end in _alignment_rows(sam_path):
        alignments += 1
        per_chromosome = bins.setdefault(chromosome, {})
        start_bin = start // bin_size
        end_bin = end // bin_size
        if mode == "StartPos":
            keys = (start_bin,)
        elif mode == "EndPos":
            keys = (end_bin,)
        else:
            keys = range(start_bin, end_bin + 1)
        for key in keys:
            per_chromosome[key] = per_chromosome.get(key, 0) + 1
    _write_bins(bins, out_path, bin_size)
    log(f"[BinCov] {alignments} alignment(s), {len(bins)} chromosome(s)")
    log(f"[BinCov] Wrote {out_path}")
    return {"out_path": out_path, "alignments": alignments,
            "chromosomes": len(bins)}


def _vcf_end(fields):
    position = int(fields[1])
    info = fields[7] if len(fields) > 7 else ""
    for entry in info.split(";"):
        if entry.startswith("END="):
            try:
                return position, int(entry[4:])
            except ValueError:
                break
    reference = fields[3] if len(fields) > 3 else ""
    return position, position + max(len(reference), 1) - 1


def vcf_bin_cov(vcf_path, out_path, bin_size=100000, mode="StartPos",
                log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    bin_size = int(bin_size)
    if bin_size <= 0:
        raise ValueError("BIN size must be a positive integer.")
    if mode not in MODES:
        raise ValueError(f"Unknown count mode: {mode}")
    if not os.path.isfile(vcf_path):
        raise ValueError(f"VCF file not found: {vcf_path}")
    bins = {}
    variants = 0
    with _open_text(vcf_path) as reader:
        for line in reader:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 2:
                continue
            try:
                start, end = _vcf_end(fields)
            except ValueError:
                continue
            variants += 1
            per_chromosome = bins.setdefault(fields[0], {})
            start_bin = start // bin_size
            end_bin = end // bin_size
            if mode == "StartPos":
                keys = (start_bin,)
            elif mode == "EndPos":
                keys = (end_bin,)
            else:
                keys = range(start_bin, end_bin + 1)
            for key in keys:
                per_chromosome[key] = per_chromosome.get(key, 0) + 1
    _write_bins(bins, out_path, bin_size)
    log(f"[BinCov] {variants} variant(s), {len(bins)} chromosome(s)")
    log(f"[BinCov] Wrote {out_path}")
    return {"out_path": out_path, "variants": variants,
            "chromosomes": len(bins)}


def _write_bins(bins, out_path, bin_size):
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for chromosome in sorted(bins, key=natural_key):
            for key in sorted(bins[chromosome]):
                start = key * bin_size
                end = (key + 1) * bin_size
                writer.write(
                    f"{chromosome}\t{start}\t{end}\t{bins[chromosome][key]}\n"
                )


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class _BinCovBase(GxfPageController):
    label = "[BinCov]"

    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.bin_spin = self.builder.get_object("bin_spin")
        self.mode_combo = self.builder.get_object("mode_combo")
        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title="Select Mapping File")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save BIN Coverage Table")
        for entry in (self.input_entry, self.output_entry):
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

    def _mode(self):
        selected = self.mode_combo.get_selected()
        return MODES[selected] if selected >= 0 else MODES[0]

    def _on_run_clicked(self, _button):
        source = self.input_entry.get_text().strip()
        if not source or not os.path.isfile(source):
            self._append_log(f"{self.label} Error: select the input file.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            directory = os.path.dirname(source) or "."
            output = os.path.join(directory,
                                  os.path.basename(source) + ".BINcount.tab")
        self._append_log(f"{self.label} Counting ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"{self.label} Error: {error}")
                self._set_result(f"# {self.title}\n\nError:\n{error}\n")
                return
            self._append_log(f"{self.label} Done.")
            count = stats.get("alignments", stats.get("variants", 0))
            noun = "alignment(s)" if "alignments" in stats else "variant(s)"
            self._set_result(
                f"# {self.title}\n"
                f"Items: {count} {noun}\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: self.worker(
                source, output,
                bin_size=int(self.bin_spin.get_value()),
                mode=self._mode(),
                log=self._append_log,
            ),
            done,
        )


class SamBamBinCovController(_BinCovBase):
    title = "SAM/BAM/CRAM BIN Cov"
    label = "[SAMBinCov]"
    worker = staticmethod(sam_bam_bin_cov)


class VcfBinCovController(_BinCovBase):
    title = "VCF BIN Cov"
    label = "[VCFBinCov]"
    worker = staticmethod(vcf_bin_cov)
