# needleman_wunsch.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Needleman Wunsch (Global Alignment): port of TBtools' affine-gap global
# aligner with EMBOSS and FASTA output.

import os

from gntools.tools.blosum62_data import BLOSUM62
from gntools.tools.dnafull_data import DNAFULL
from gntools.tools.protein_similarity_matrix import (
    _f32,
    _format_percent,
    align,
)


def _java_float(value):
    value = _f32(value)
    if value == int(value) and abs(value) < 1e7:
        return f"{int(value)}.0"
    return repr(value)


def _read_sequence(path, text, log):
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"Sequence file not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            content = handle.read()
    else:
        content = text
    content = content.strip()
    if not content:
        raise ValueError("One of the input sequences is empty.")
    identifier = "Query"
    sequence = content
    if content.startswith(">"):
        header, _, remainder = content[1:].partition("\n")
        identifier = header.strip() or "Query"
        sequence = "".join(remainder.split())
    else:
        sequence = "".join(content.split())
    if not sequence:
        raise ValueError("One of the input sequences has no residues.")
    return identifier, sequence


def needleman_wunsch(first_path, first_text, second_path, second_text,
                     out_path, mode="Protein", out_format="EMBOSS",
                     gap_open=10.0, gap_extension=0.5, end_gap_open=10.0,
                     end_gap_extend=0.5, end_weight=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    first_id, first_seq = _read_sequence(first_path, first_text, log)
    second_id, second_seq = _read_sequence(second_path, second_text, log)
    if first_id == "Query" and first_path:
        first_id = os.path.splitext(os.path.basename(first_path))[0]
    if second_id == "Subject" and second_path:
        second_id = os.path.splitext(os.path.basename(second_path))[0]
    matrix = BLOSUM62 if mode == "Protein" else DNAFULL
    # TBtools always frees end gaps when end weighting is off.
    effective_end_open = float(end_gap_open) if end_weight else 0.0
    effective_end_extend = float(end_gap_extend) if end_weight else 0.0
    result = align(
        first_seq, second_seq,
        gap_open=float(gap_open), gap_extension=float(gap_extension),
        matrix=matrix, end_gap_open=effective_end_open,
        end_gap_extend=effective_end_extend,
    )
    x_aln = result["x_alignment"]
    y_aln = result["y_alignment"]
    length = result["length"]
    gaps = sum(1 for char in x_aln if char == "-") + \
        sum(1 for char in y_aln if char == "-")
    identity = result["identity"]
    similarity = result["similarity"]
    score = result["score"]
    if out_format == "FASTA":
        text = (f">{first_id}\n{x_aln}\n>{second_id}\n{y_aln}\n")
    else:
        identity_pct = _format_percent(
            _f32(_f32(identity) / _f32(length) * 100.0)
        )
        similarity_pct = _format_percent(
            _f32(_f32(similarity) / _f32(length) * 100.0)
        )
        gap_pct = _format_percent(
            _f32(_f32(gaps) / _f32(length) * 100.0)
        )
        lines = [
            f"#      Score: {_java_float(score)}",
            f"#  Align Len: {length}",
            f"#   Identity: {identity}/{length} ({identity_pct}%)",
            f"# Similarity: {similarity}/{length} ({similarity_pct}%)",
            f"#  Gap Count: {gaps}/{length} ({gap_pct}%)",
        ]
        marker = []
        for x_char, y_char in zip(x_aln, y_aln):
            if x_char == y_char:
                marker.append("|")
            elif x_char == "-" or y_char == "-":
                marker.append(" ")
            elif _score_for(x_char, y_char, matrix) > 0.0:
                marker.append(":")
            else:
                marker.append(".")
        marker = "".join(marker)
        id_width = max(len(first_id), len(second_id)) + 1
        x_id_string = f"{first_id:>{id_width}} "
        y_id_string = f"{second_id:>{id_width}} "
        space_string = f"{'':>{id_width}} "
        step = 50
        position = 0
        x_pos = 1
        y_pos = 1
        while position + step < length:
            block = slice(position, position + step)
            x_block = x_aln[block]
            y_block = y_aln[block]
            x_hit = sum(1 for char in x_block if char != "-")
            y_hit = sum(1 for char in y_block if char != "-")
            lines.append(
                f"{x_id_string}{x_pos:>5} {x_block} "
                f"{x_pos + x_hit - 1:<5}"
            )
            lines.append(f"{space_string}{'':>5} {marker[block]}")
            lines.append(
                f"{y_id_string}{y_pos:>5} {y_block} "
                f"{y_pos + y_hit - 1:<5}"
            )
            lines.append("")
            x_pos += x_hit
            y_pos += y_hit
            position += step
        if position < length:
            block = slice(position, length)
            x_block = x_aln[block]
            y_block = y_aln[block]
            x_hit = sum(1 for char in x_block if char != "-")
            y_hit = sum(1 for char in y_block if char != "-")
            lines.append(
                f"{x_id_string}{x_pos:>5} {x_block} "
                f"{x_pos + x_hit - 1:<5}"
            )
            lines.append(f"{space_string}{'':>5} {marker[block]}")
            lines.append(
                f"{y_id_string}{y_pos:>5} {y_block} "
                f"{y_pos + y_hit - 1:<5}"
            )
        text = "\n".join(lines) + "\n"
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    log(f"[NW] {first_id} vs {second_id}: {length} columns, "
        f"score {_java_float(score)}")
    log(f"[NW] Wrote {out_path}")
    return {"out_path": out_path, "length": length, "score": score}


def _score_for(first, second, matrix):
    value = matrix.get(f"{first}-{second}")
    if value is not None:
        return value
    return matrix.get("*-*", -4)


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class NeedlemanWunschController(GxfPageController):
    def setup(self):
        self.first_entry = self.builder.get_object("first_entry")
        self.first_btn = self.builder.get_object("first_btn")
        self.first_textview = self.builder.get_object("first_textview")
        self.second_entry = self.builder.get_object("second_entry")
        self.second_btn = self.builder.get_object("second_btn")
        self.second_textview = self.builder.get_object("second_textview")
        self.mode_combo = self.builder.get_object("mode_combo")
        self.format_combo = self.builder.get_object("format_combo")
        self.gap_open_spin = self.builder.get_object("gap_open_spin")
        self.gap_extend_spin = self.builder.get_object("gap_extend_spin")
        self.end_gap_open_spin = self.builder.get_object("end_gap_open_spin")
        self.end_gap_extend_spin = self.builder.get_object(
            "end_gap_extend_spin"
        )
        self.end_weight_check = self.builder.get_object("end_weight_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.first_btn, self.first_entry, self.window,
            mode="open", title="Select First Sequence",
        )
        bind_file_chooser(
            self.second_btn, self.second_entry, self.window,
            mode="open", title="Select Second Sequence",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Alignment",
        )
        self.mode_combo.append_text("Protein")
        self.mode_combo.append_text("DNA")
        self.mode_combo.set_active(0)
        self.format_combo.append_text("EMBOSS")
        self.format_combo.append_text("FASTA")
        self.format_combo.set_active(0)
        for entry in (self.first_entry, self.second_entry,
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

    def _view_text(self, textview):
        buffer = textview.get_buffer()
        return buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )

    def _on_run_clicked(self, _button):
        first_path = self.first_entry.get_text().strip()
        second_path = self.second_entry.get_text().strip()
        first_text = self._view_text(self.first_textview).strip()
        second_text = self._view_text(self.second_textview).strip()
        if not first_path and not first_text:
            self._append_log("[NW] Error: provide the first sequence.")
            return
        if not second_path and not second_text:
            self._append_log("[NW] Error: provide the second sequence.")
            return
        if first_path and not os.path.isfile(first_path):
            self._append_log("[NW] Error: first sequence file not found.")
            return
        if second_path and not os.path.isfile(second_path):
            self._append_log("[NW] Error: second sequence file not found.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(first_path) or "."
            output = os.path.join(directory, "NeedlemanWunsch.aln")
        mode = self.mode_combo.get_active_text() or "Protein"
        out_format = self.format_combo.get_active_text() or "EMBOSS"
        self._append_log(f"[NW] Aligning ({mode}, {out_format}) ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[NW] Error: {error}")
                self._set_result(
                    f"# Needleman Wunsch\n\nError:\n{error}\n"
                )
                return
            self._append_log("[NW] Done.")
            with open(stats["out_path"], "r", encoding="utf-8",
                      errors="replace") as handle:
                preview = handle.read(200000)
            self._set_result(
                "# Needleman Wunsch (Global Alignment)\n"
                f"Alignment length: {stats['length']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: needleman_wunsch(
                first_path, first_text, second_path, second_text, output,
                mode=mode, out_format=out_format,
                gap_open=self.gap_open_spin.get_value(),
                gap_extension=self.gap_extend_spin.get_value(),
                end_gap_open=self.end_gap_open_spin.get_value(),
                end_gap_extend=self.end_gap_extend_spin.get_value(),
                end_weight=self.end_weight_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
