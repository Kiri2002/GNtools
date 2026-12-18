# msa_trim.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Multiple Alignment Trimming: drop alignment columns whose non-gap fraction
# is below a threshold (port of TBtools' trimMSA).

import os
import struct


def _f32(value):
    return struct.unpack("f", struct.pack("f", float(value)))[0]


def _format_sequence(sequence, length=60):
    buffer = []
    count = 0
    for character in sequence:
        if character in "\n\r\t ":
            continue
        buffer.append(character)
        count += 1
        if count % length == 0:
            buffer.append("\n")
    if not buffer:
        return ""
    if buffer[-1] == "\n":
        buffer.pop()
    return "".join(buffer)


def read_fasta(path):
    records = []
    name = None
    parts = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts)))
                header = line[1:].strip()
                name = header.split()[0] if header.split() else header
                parts = []
            else:
                parts.append(line.strip())
        if name is not None:
            records.append((name, "".join(parts)))
    return records


def msa_trim(input_path, out_path, ratio=0.95, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(input_path):
        raise ValueError(f"Alignment file not found: {input_path}")
    ratio = _f32(ratio)
    records = read_fasta(input_path)
    if not records:
        raise ValueError("The alignment file has no FASTA records.")
    lengths = {len(sequence) for _name, sequence in records}
    if len(lengths) > 1:
        raise ValueError(
            "Sequence lengths differ; provide an alignment: "
            + ", ".join(str(value) for value in sorted(lengths))
        )
    total_site = len(records[0][1])
    mapping = {}
    duplicate_count = 1
    for name, sequence in records:
        if name in mapping:
            name = name + str(duplicate_count)
            duplicate_count += 1
        mapping[name] = sequence
    exists = [0] * total_site
    for sequence in mapping.values():
        for position in range(total_site):
            if sequence[position] != "-":
                exists[position] += 1
    number = len(mapping)
    keep = [
        _f32(_f32(exists[position]) / _f32(number)) >= ratio
        for position in range(total_site)
    ]
    kept_sites = sum(1 for flag in keep if flag)
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for name, sequence in mapping.items():
            trimmed = "".join(sequence[position] for position in range(total_site)
                              if keep[position])
            writer.write(f">{name}\n{_format_sequence(trimmed)}\n")
    log(f"[MSATrim] {number} sequence(s), {total_site} -> {kept_sites} "
        "column(s)")
    log(f"[MSATrim] Wrote {out_path}")
    return {"out_path": out_path, "sequences": number,
            "sites": total_site, "kept": kept_sites}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MsaTrimController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.ratio_spin = self.builder.get_object("ratio_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Alignment",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Trimmed Alignment",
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
            self._append_log("[MSATrim] Error: select an alignment file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            base = os.path.splitext(os.path.basename(path))[0]
            output = os.path.join(directory, base + "_trimmed.fasta")
        self._append_log("[MSATrim] Trimming ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MSATrim] Error: {error}")
                self._set_result(
                    f"# Multiple Alignment Trimming\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MSATrim] Done.")
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as handle:
                    preview = handle.read(200000)
            except OSError:
                preview = ""
            self._set_result(
                "# Multiple Alignment Trimming\n"
                f"Sequences: {stats['sequences']}\n"
                f"Columns: {stats['sites']} -> {stats['kept']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: msa_trim(
                path, output, ratio=self.ratio_spin.get_value(),
                log=self._append_log,
            ),
            done,
        )
