# bam_view_wig.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# BAM File View and BAM to Wlg: inspect SAM/BAM records as text, or convert
# per-base depth to WIG.

import os
import shutil
import subprocess


def _samtools():
    path = shutil.which("samtools")
    if not path:
        raise ValueError("samtools was not found on PATH.")
    return path


def _run(command, label):
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise ValueError(f"{label} failed: " + (result.stderr or "").strip())
    return result.stdout


def bam_file_view(bam_path, max_records=1000, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(bam_path):
        raise ValueError(f"BAM file not found: {bam_path}")
    max_records = max(1, int(max_records))
    samtools = _samtools()
    header = _run([samtools, "view", "-H", bam_path], "Reading header")
    body = _run([samtools, "view", bam_path], "Reading alignments")
    lines = body.splitlines()
    shown = lines[:max_records]
    text = header + "\n".join(shown)
    if text and not text.endswith("\n"):
        text += "\n"
    total = len(lines)
    log(f"[BamView] {total} alignment(s), showing {len(shown)}")
    return {"text": text, "total": total, "shown": len(shown),
            "truncated": total > len(shown)}


def bam_to_wig(bam_path, out_wig, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(bam_path):
        raise ValueError(f"BAM file not found: {bam_path}")
    out_wig = os.fspath(out_wig)
    if not out_wig.lower().endswith(".wig"):
        out_wig += ".wig"
    samtools = _samtools()
    depth = _run([samtools, "depth", "-a", bam_path], "Computing depth")
    rows = 0
    chromosomes = 0
    last_chromosome = None
    with open(out_wig, "w", encoding="utf-8", newline="\n") as writer:
        for line in depth.splitlines():
            columns = line.split("\t")
            if len(columns) < 3:
                continue
            chromosome, position, value = columns[0], columns[1], columns[2]
            if chromosome != last_chromosome:
                writer.write(f"fixedStep chrom={chromosome} start=1 step=1\n")
                chromosomes += 1
                last_chromosome = chromosome
            writer.write(value + "\n")
            rows += 1
    log(f"[BamToWig] {chromosomes} chromosome(s), {rows} position(s)")
    log(f"[BamToWig] Wrote {out_wig}")
    return {"out_path": out_wig, "rows": rows, "chromosomes": chromosomes}


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class _BamDropMixin:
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


class BamFileViewController(GxfPageController, _BamDropMixin):
    def setup(self):
        self.bam_entry = self.builder.get_object("bam_entry")
        self.bam_btn = self.builder.get_object("bam_btn")
        self.max_spin = self.builder.get_object("max_spin")
        bind_file_chooser(self.bam_btn, self.bam_entry, self.window,
                          mode="open", title="Select BAM File")
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop, self.bam_entry)
        self.bam_entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, _button):
        bam = self.bam_entry.get_text().strip()
        if not bam or not os.path.isfile(bam):
            self._append_log("[BamView] Error: select a BAM file.")
            return
        self._append_log("[BamView] Reading ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BamView] Error: {error}")
                self._set_result(f"# BAM File View\n\nError:\n{error}\n")
                return
            self._append_log("[BamView] Done.")
            preview = stats["text"]
            if len(preview) > 200000:
                preview = preview[:200000] + "\n... (truncated preview)"
            header = (
                "# BAM File View\n"
                f"Alignments: {stats['total']}\n"
                f"Showing: {stats['shown']}\n"
                + ("Truncated: yes\n" if stats["truncated"] else "")
                + "\n"
            )
            self._set_result(header + preview)

        self.run_in_background(
            lambda: bam_file_view(
                bam, max_records=int(self.max_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )


class BamToWigController(GxfPageController, _BamDropMixin):
    def setup(self):
        self.bam_entry = self.builder.get_object("bam_entry")
        self.bam_btn = self.builder.get_object("bam_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        bind_file_chooser(self.bam_btn, self.bam_entry, self.window,
                          mode="open", title="Select BAM File")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save WIG File")
        for entry in (self.bam_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, _button):
        bam = self.bam_entry.get_text().strip()
        if not bam or not os.path.isfile(bam):
            self._append_log("[BamToWig] Error: select a BAM file.")
            return
        output = self.output_entry.get_text().strip()
        if not output:
            stem = os.path.splitext(os.path.basename(bam))[0]
            output = os.path.join(os.path.dirname(bam) or ".", stem + ".wig")
        self._append_log("[BamToWig] Computing depth ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BamToWig] Error: {error}")
                self._set_result(f"# BAM to Wlg\n\nError:\n{error}\n")
                return
            self._append_log("[BamToWig] Done.")
            self._set_result(
                "# BAM to Wlg\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Positions: {stats['rows']}\n"
                f"WIG: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: bam_to_wig(bam, output, log=self._append_log),
            done,
        )
