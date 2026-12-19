# bam_subset.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# BAM SubSet: extract alignments overlapping BED intervals, sort and index them.

import os
import shutil
import subprocess


def _samtools():
    path = shutil.which("samtools")
    if not path:
        raise ValueError("samtools was not found on PATH.")
    return path


def read_bed(path):
    intervals = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            text = line.rstrip("\r\n")
            if not text or text.startswith(("#", "track", "browser")):
                continue
            columns = text.split("\t")
            if len(columns) < 3:
                columns = text.split()
            if len(columns) < 3:
                continue
            try:
                start = int(columns[1])
                end = int(columns[2])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            intervals.append((columns[0], start, end))
    if not intervals:
        raise ValueError("The BED file has no usable intervals.")
    return intervals


def _run(command, log, label):
    log(f"[BamSubSet] {label}")
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise ValueError(
            f"{label} failed: " + (result.stderr or "").strip()
        )
    return result


def bam_subset(bam_path, bed_path, out_bam, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for label, path in (("BAM file", bam_path), ("BED file", bed_path)):
        if not os.path.isfile(path):
            raise ValueError(f"{label} not found: {path}")
    out_bam = os.fspath(out_bam)
    if not out_bam.lower().endswith(".bam"):
        out_bam += ".bam"
    intervals = read_bed(bed_path)
    samtools = _samtools()
    directory = os.path.dirname(os.path.abspath(out_bam)) or "."
    os.makedirs(directory, exist_ok=True)
    unsorted = out_bam + ".unsorted.bam"
    _run([samtools, "view", "-b", "-L", bed_path, "-o", unsorted, bam_path],
         log, "Extracting intervals")
    count = _run([samtools, "view", "-c", unsorted], log,
                 "Counting extracted reads")
    _run([samtools, "sort", "-o", out_bam, unsorted], log, "Sorting")
    _run([samtools, "index", out_bam], log, "Indexing")
    try:
        os.unlink(unsorted)
    except OSError:
        pass
    reads = count.stdout.strip() or "0"
    log(f"[BamSubSet] {len(intervals)} interval(s), {reads} read(s)")
    log(f"[BamSubSet] Wrote {out_bam}")
    return {"out_path": out_bam, "intervals": len(intervals),
            "reads": reads, "index_path": out_bam + ".bai"}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class BamSubSetController(GxfPageController):
    def setup(self):
        self.bam_entry = self.builder.get_object("bam_entry")
        self.bam_btn = self.builder.get_object("bam_btn")
        self.bed_entry = self.builder.get_object("bed_entry")
        self.bed_btn = self.builder.get_object("bed_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        bind_file_chooser(self.bam_btn, self.bam_entry, self.window,
                          mode="open", title="Select Input BAM")
        bind_file_chooser(self.bed_btn, self.bed_entry, self.window,
                          mode="open", title="Select BED Regions")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Subset BAM")
        for entry in (self.bam_entry, self.bed_entry, self.output_entry):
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
        bam = self.bam_entry.get_text().strip()
        bed = self.bed_entry.get_text().strip()
        if not bam or not os.path.isfile(bam):
            self._append_log("[BamSubSet] Error: select the input BAM.")
            return
        if not bed or not os.path.isfile(bed):
            self._append_log("[BamSubSet] Error: select the BED file.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            stem = os.path.splitext(os.path.basename(bam))[0]
            output = os.path.join(os.path.dirname(bam) or ".",
                                  stem + ".subset.bam")
        self._append_log("[BamSubSet] Extracting ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BamSubSet] Error: {error}")
                self._set_result(f"# BAM SubSet\n\nError:\n{error}\n")
                return
            self._append_log("[BamSubSet] Done.")
            self._set_result(
                "# BAM SubSet\n"
                f"Intervals: {stats['intervals']}\n"
                f"Reads: {stats['reads']}\n"
                f"BAM: {stats['out_path']}\n"
                f"Index: {stats['index_path']}\n"
            )

        self.run_in_background(
            lambda: bam_subset(bam, bed, output, log=self._append_log),
            done,
        )
