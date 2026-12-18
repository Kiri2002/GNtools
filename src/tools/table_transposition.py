# table_transposition.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Transposition: rotate a table (columns become rows), a port of
# TBtools' TableTransposer.

import os
import re

_BLANK = re.compile(r"\s*", re.ASCII)


def _normalize_separator(value, output=False):
    """The panel's default is the two-character ``\\t``; output tabs differ."""
    if value == "":
        return "\t"
    if output and value == "\\t":
        return "\t"
    return value


def java_split(line, separator):
    """Splits like Java's ``String.split`` (trailing empty strings removed)."""
    parts = re.split(separator, line)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def read_table(path, separator="\\t", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    in_sep = _normalize_separator(separator)
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace",
              newline=None) as reader:
        for line in reader:
            line = line.rstrip("\n")
            if line.startswith("#") or _BLANK.fullmatch(line):
                continue
            try:
                columns = java_split(line, in_sep)
            except re.error as error:
                raise ValueError(
                    f"Invalid input separator {separator!r}: {error}"
                ) from None
            if columns:
                rows.append(columns)
    return rows


def transpose_rows(rows, out_sep="\t"):
    """Returns the output lines exactly as TableTransposer writes them."""
    max_columns = max((len(row) for row in rows), default=0)
    lines = []
    for index in range(max_columns):
        text = "".join(
            row[index] + out_sep for row in rows if len(row) > index
        )
        if text:
            text = text[:-1]
        lines.append(text)
    return lines


def transpose_table(in_path, out_path=None, in_sep="\\t", out_sep="\\t",
                    log=None):
    """Transposes a table and writes it (or returns the text)."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    rows = read_table(in_path, separator=in_sep, log=log)
    output_sep = _normalize_separator(out_sep, output=True)
    lines = transpose_rows(rows, out_sep=output_sep)
    text = "".join(line + "\n" for line in lines)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(text)
        log(f"[Transpose] Wrote {len(lines)} row(s) to {out_path}")
    else:
        log(f"[Transpose] {len(rows)} input row(s), {len(lines)} output row(s)")
    return text


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableTranspositionController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.in_sep_entry = self.builder.get_object("in_sep_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.out_sep_entry = self.builder.get_object("out_sep_entry")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Transposed Table",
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
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log("[Transpose] Error: select an input table file.")
            return
        out_path = self.output_entry.get_text().strip()
        if out_path and os.path.isdir(out_path):
            stem, _ext = os.path.splitext(os.path.basename(in_path))
            out_path = os.path.join(out_path, stem + ".transposed.xls")
        in_sep = self.in_sep_entry.get_text()
        out_sep = self.out_sep_entry.get_text()
        self._append_log(
            f"[Transpose] Input {in_path} (separator {in_sep!r}) ..."
        )

        def done(text, error):
            if error is not None:
                self._append_log(f"[Transpose] Error: {error}")
                self._set_result(f"# Table Transposition\n\nError:\n{error}\n")
                return
            self._append_log("[Transpose] Done.")
            heading = "# Table Transposition\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + text)

        self.run_in_background(
            lambda: transpose_table(
                in_path, out_path or None,
                in_sep=in_sep, out_sep=out_sep,
                log=self._append_log,
            ),
            done,
        )
