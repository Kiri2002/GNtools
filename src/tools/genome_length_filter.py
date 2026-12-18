# genome_length_filter.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Genome Length Filter: report sequence lengths and keep sequences of at
# least a minimum length, with optional GXF chromosome filtering.

import os

from gntools.tools.fasta_id_utils import format_fasta_record


def read_fasta(path, text=""):
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"FASTA file not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
        if raw and not raw.lstrip().startswith(">"):
            raw = ">TBtoolsInSeq\n" + raw
    records = []
    header = None
    parts = []
    for line in raw.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts)))
            header = line[1:]
            parts = []
        elif header is not None:
            parts.append(line.strip())
    if header is not None:
        records.append((header, "".join(parts)))
    if not records:
        raise ValueError("No FASTA records were found.")
    return records


def sequence_lengths(path, text="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    records = read_fasta(path, text)
    lengths = [(header.split()[0] if header.split() else header,
                len(sequence)) for header, sequence in records]
    lengths.sort(key=lambda item: (-item[1], item[0]))
    log(f"[LengthFilter] {len(lengths)} sequence(s)")
    return lengths


def genome_length_filter(path, output, min_length, text="", gxf_path="",
                         log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    records = read_fasta(path, text)
    retained = []
    for header, sequence in records:
        identifier = header.split()[0] if header.split() else header
        if len(sequence) >= min_length:
            retained.append((header, sequence))
    with open(output, "w", encoding="utf-8", newline="\n") as writer:
        for header, sequence in retained:
            identifier = header.split()[0] if header.split() else header
            writer.write(format_fasta_record(identifier, sequence))
    kept_ids = {header.split()[0] if header.split() else header
                for header, _sequence in retained}
    gxf_output = ""
    if gxf_path:
        if not os.path.isfile(gxf_path):
            raise ValueError(f"GXF file not found: {gxf_path}")
        gxf_output = output + ".gxf"
        with open(gxf_path, "r", encoding="utf-8", errors="replace") as reader:
            with open(gxf_output, "w", encoding="utf-8",
                      newline="\n") as writer:
                for line in reader:
                    chromosome = line.split("\t", 1)[0].strip()
                    if chromosome in kept_ids:
                        writer.write(line if line.endswith("\n") else line + "\n")
    log(f"[LengthFilter] Kept {len(retained)} of {len(records)} sequence(s) "
        f">= {min_length} bp")
    log(f"[LengthFilter] Wrote {output}")
    if gxf_output:
        log(f"[LengthFilter] Wrote {gxf_output}")
    return {"out_path": output, "gxf_path": gxf_output,
            "kept": len(retained), "total": len(records)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GenomeLengthFilterController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.input_textview = self.builder.get_object("input_textview")
        self.lengths_button = self.builder.get_object("lengths_button")
        self.min_spin = self.builder.get_object("min_spin")
        self.gxf_entry = self.builder.get_object("gxf_entry")
        self.gxf_btn = self.builder.get_object("gxf_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title="Select Genome FASTA")
        bind_file_chooser(self.gxf_btn, self.gxf_entry, self.window,
                          mode="open", title="Select Optional GXF")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Filtered FASTA")
        for entry in (self.input_entry, self.gxf_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.lengths_button.connect("clicked", lambda _b: self._lengths())
        self.run_btn.connect("clicked", lambda _b: self._filter())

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

    def _text(self):
        buffer = self.input_textview.get_buffer()
        return buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )

    def _lengths(self):
        path = self.input_entry.get_text().strip()
        if path and not os.path.isfile(path):
            self._append_log("[LengthFilter] Error: FASTA not found.")
            return
        try:
            lengths = sequence_lengths(
                path, self._text() if not path else "",
                log=self._append_log,
            )
        except ValueError as error:
            self._append_log(f"[LengthFilter] Error: {error}")
            return
        preview = "\n".join(f"{name}\t{length}" for name, length in lengths)
        self._set_result(
            "# Genome Length Filter\n"
            f"Sequences: {len(lengths)}\n\n{preview[:200000]}"
        )

    def _filter(self):
        path = self.input_entry.get_text().strip()
        if path and not os.path.isfile(path):
            self._append_log("[LengthFilter] Error: FASTA not found.")
            return
        gxf = self.gxf_entry.get_text().strip()
        if gxf and not os.path.isfile(gxf):
            self._append_log("[LengthFilter] Error: GXF not found.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or (os.path.dirname(path) if path else ".") or "."
            output = os.path.join(directory, "LengthFiltered.fasta")
        self._append_log("[LengthFilter] Filtering ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[LengthFilter] Error: {error}")
                self._set_result(f"# Genome Length Filter\n\nError:\n{error}\n")
                return
            self._append_log("[LengthFilter] Done.")
            self._set_result(
                "# Genome Length Filter\n"
                f"Sequences kept: {stats['kept']} / {stats['total']}\n"
                f"Output: {stats['out_path']}\n"
                + (f"GXF: {stats['gxf_path']}\n" if stats["gxf_path"] else "")
            )

        self.run_in_background(
            lambda: genome_length_filter(
                path, output, int(self.min_spin.get_value()),
                text=self._text() if not path else "", gxf_path=gxf,
                log=self._append_log,
            ),
            done,
        )
