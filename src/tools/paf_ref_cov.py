# paf_ref_cov.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# PAF Ref. Cov Calc: reference base coverage from the CIGAR tags of a PAF
# produced by minimap2 with -c/--cs.

import os
import re

from gntools.tools.blast_xml_tables import _java_double_to_string

CIGAR_UNIT = re.compile(r"(\d+)(\D)")


def _extract_cigar(tags):
    start = tags.find("cg:Z:")
    if start == -1:
        return None
    start += 5
    end = tags.find("\t", start)
    if end == -1:
        end = len(tags)
    return tags[start:end]


def paf_ref_cov(paf_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(paf_path):
        raise ValueError(f"PAF file not found: {paf_path}")
    ranges = {}
    lengths = {}
    records = 0
    with open(paf_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line:
                continue
            columns = line.split("\t", 12)
            if len(columns) < 13:
                continue
            try:
                target = columns[5]
                target_length = int(columns[6])
                target_start = int(columns[7])
            except ValueError:
                continue
            tags = columns[12]
            cigar = _extract_cigar(tags)
            if cigar is None:
                continue
            records += 1
            ranges.setdefault(target, [])
            lengths.setdefault(target, target_length)
            position = target_start
            for match in CIGAR_UNIT.finditer(cigar):
                length = int(match.group(1))
                flag = match.group(2)
                if flag == "M":
                    start = position
                    position += length
                    ranges[target].append([start, position])
                elif flag == "D":
                    position += length
    if not records:
        raise ValueError("No PAF records with a cg:Z: CIGAR tag were found.")
    lines = []
    for reference in ranges:
        merged = []
        for segment in sorted(ranges[reference],
                              key=lambda item: (item[0], -item[1])):
            if not merged:
                merged.append(segment)
                continue
            if segment[0] <= merged[-1][1]:
                if segment[1] < merged[-1][1]:
                    continue
                merged[-1][1] = segment[1]
                continue
            merged.append(segment)
        cumulative = 0
        for start, end in merged:
            cumulative += end - start
        reference_length = lengths[reference]
        percent = cumulative * 1.0 / reference_length * 100.0
        lines.append((reference, cumulative, reference_length, percent))
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for reference, cumulative, reference_length, percent in lines:
            writer.write(
                f"{reference}\t{cumulative}\t{reference_length}\t"
                f"{_java_double_to_string(percent)}\n"
            )
    log(f"[PafCov] {records} alignment(s), {len(lines)} reference(s)")
    log(f"[PafCov] Wrote {out_path}")
    return {"out_path": out_path, "references": len(lines),
            "records": records}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class PafRefCovController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select PAF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Coverage Table",
        )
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

    def _on_run_clicked(self, _button):
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log("[PafCov] Error: select a PAF file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "PafRefCoverage.tab")
        self._append_log(f"[PafCov] Calculating coverage ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PafCov] Error: {error}")
                self._set_result(
                    f"# PAF Ref. Cov Calc\n\nError:\n{error}\n"
                )
                return
            self._append_log("[PafCov] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# PAF Ref. Cov Calc\n"
                f"Alignments: {stats['records']}\n"
                f"References: {stats['references']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: paf_ref_cov(path, output, log=self._append_log),
            done,
        )
