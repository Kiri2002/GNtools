# trans_value_sum.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Trans Value Sum: sum transcript expression values into gene values, a port
# of TBtools' TransValueSum.  Transcript order follows java.util.HashSet so
# floating-point sums stay bit-identical.

import os

from gntools.tools.blast_xml_tables import _java_double_to_string
from gntools.tools.java_collections import JavaHashSet


def _java_split(line):
    parts = line.split("\t")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def trans_value_sum_text(matrix_text, map_text, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    gene2trans = {}
    for line in map_text.splitlines():
        columns = line.split("\t")
        if len(columns) < 2:
            log(f"[TransSum] Skip map line: {line[:60]!r}")
            continue
        transcript, gene = columns[0], columns[1]
        if gene not in gene2trans:
            gene2trans[gene] = JavaHashSet()
        gene2trans[gene].add(transcript)
    lines = matrix_text.splitlines()
    if not lines:
        raise ValueError("The expression matrix is empty.")
    header = lines[0].split("\t")
    sample2values = {
        header[index]: {} for index in range(1, len(header))
    }
    for line in lines[1:]:
        columns = _java_split(line)
        transcript = columns[0]
        for index in range(1, len(header)):
            if index >= len(columns):
                raise ValueError(
                    "The expression matrix has fewer columns than the "
                    f"header on line: {line[:60]!r}"
                )
            sample2values[header[index]][transcript] = float(columns[index])
    output = ["\t".join(header)]
    not_detected = set()
    reported = False
    for gene, transcripts in gene2trans.items():
        cells = []
        for index in range(1, len(header)):
            sample = header[index]
            total = 0.0
            for transcript in transcripts:
                values = sample2values[sample]
                if transcript in values:
                    total += values[transcript]
                    continue
                if not reported:
                    log(
                        "[TransSum] Warning: Expression Matrix do not cover "
                        f"transcript:[{transcript}]"
                    )
                    reported = True
                not_detected.add(transcript)
            cells.append(_java_double_to_string(total))
        output.append(gene + "\t" + "\t".join(cells))
    log(f"[TransSum] {len(not_detected)} transcripts are not detected.")
    return "".join(line + "\n" for line in output)


def trans_value_sum(matrix_path, map_path, out_path=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for path, label in ((matrix_path, "Expression matrix"),
                        (map_path, "Transcript map")):
        if not os.path.isfile(path):
            raise ValueError(f"{label} not found: {path}")
    with open(matrix_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        matrix_text = handle.read()
    with open(map_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        map_text = handle.read()
    result = trans_value_sum_text(matrix_text, map_text, log=log)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[TransSum] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TransValueSumController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.map_entry = self.builder.get_object("map_entry")
        self.map_btn = self.builder.get_object("map_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Transcript Matrix",
        )
        bind_file_chooser(
            self.map_btn, self.map_entry, self.window,
            mode="open", title="Select Transcript-to-Gene Map",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Gene Matrix",
        )
        for entry in (self.input_entry, self.map_entry,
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
        matrix = self.input_entry.get_text().strip()
        map_path = self.map_entry.get_text().strip()
        if not matrix or not os.path.isfile(matrix):
            self._append_log(
                "[TransSum] Error: select a transcript matrix file."
            )
            return
        if not map_path or not os.path.isfile(map_path):
            self._append_log(
                "[TransSum] Error: select a transcript-to-gene map."
            )
            return
        out_path = self.output_entry.get_text().strip()
        self._append_log(f"[TransSum] Summing {matrix} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[TransSum] Error: {error}")
                self._set_result(
                    f"# Trans Value Sum\n\nError:\n{error}\n"
                )
                return
            self._append_log("[TransSum] Done.")
            heading = "# Trans Value Sum\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: trans_value_sum(
                matrix, map_path, out_path or None,
                log=self._append_log,
            ),
            done,
        )
