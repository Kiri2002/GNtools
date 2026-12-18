# file_line_count.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# File Line Count: count the lines of a text file (optionally gzip-compressed)
# or of pasted text, skipping empty and annotation lines the same way as
# TBtools' FileLineCounts.

import gzip
import os
import re

# Java's regex \s is ASCII-only; keep the same behaviour for exotic spaces.
_EMPTY_LINE = re.compile(r"^\s*$", re.ASCII)


def split_lines(text):
    """Splits like Java BufferedReader.readLine (\\r\\n, \\r, \\n)."""
    if not text:
        return []
    lines = re.split(r"\r\n|\r|\n", text)
    if lines and lines[-1] == "":
        lines.pop()
    return lines


def count_lines(lines, remove_empty=False, anno_flag="", log=None):
    """Counts lines, skipping empty and annotation lines as requested."""
    if log is None:
        log = lambda message: None  # noqa: E731
    flag = anno_flag or ""
    count = 0
    for line in lines:
        if remove_empty and _EMPTY_LINE.match(line):
            continue
        if flag and line.startswith(flag):
            continue
        count += 1
    return count


def _iter_file_lines(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace",
                       newline=None) as handle:
            for line in handle:
                yield line.rstrip("\n")
    else:
        with open(path, "r", encoding="utf-8", errors="replace",
                  newline=None) as handle:
            for line in handle:
                yield line.rstrip("\n")


def count_file_lines(path, remove_empty=False, anno_flag="", log=None):
    """Counts the lines of a plain or gzip-compressed text file."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"Input file not found: {path}")
    return count_lines(
        _iter_file_lines(path),
        remove_empty=remove_empty,
        anno_flag=anno_flag,
        log=log,
    )


def format_line_count(count):
    """TBtools writes exactly this line, without a space after the colon."""
    return f"Number of Line:{count}"


def write_line_count(count, out_path=None):
    text = format_line_count(count) + "\n"
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(text)
    return text


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class FileLineCountController(GxfPageController):
    def setup(self):
        self.input_notebook = self.builder.get_object("input_notebook")
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.paste_textview = self.builder.get_object("paste_textview")
        self.remove_empty_check = self.builder.get_object(
            "remove_empty_check"
        )
        self.anno_flag_entry = self.builder.get_object("anno_flag_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Line Count Result",
        )
        for entry in (self.input_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_entry_drop(self, _target, value, _x, _y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        entry.set_text(path)
        return True

    def _paste_text(self):
        buffer = self.paste_textview.get_buffer()
        return buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )

    def _on_run_clicked(self, _button):
        remove_empty = self.remove_empty_check.get_active()
        anno_flag = self.anno_flag_entry.get_text()
        output = self.output_entry.get_text().strip()
        from_file = self.input_notebook.get_current_page() == 0
        if from_file:
            path = self.input_entry.get_text().strip()
            if not path or not os.path.isfile(path):
                self._append_log(
                    "[LineCount] Error: select an existing input file."
                )
                return
            self._append_log(
                f"[LineCount] Counting {path} "
                f"(remove empty: {remove_empty}, anno flag: "
                f"{anno_flag!r}) ..."
            )
            work = lambda: count_file_lines(
                path,
                remove_empty=remove_empty,
                anno_flag=anno_flag,
                log=self._append_log,
            )
        else:
            text = self._paste_text()
            if not text.strip():
                self._append_log("[LineCount] Error: paste some text first.")
                return
            self._append_log(
                "[LineCount] Counting pasted text "
                f"(remove empty: {remove_empty}, anno flag: "
                f"{anno_flag!r}) ..."
            )
            work = lambda: count_lines(
                split_lines(text),
                remove_empty=remove_empty,
                anno_flag=anno_flag,
                log=self._append_log,
            )

        def done(count, error):
            if error is not None:
                self._append_log(f"[LineCount] Error: {error}")
                self._set_result(f"# File Line Count\n\nError:\n{error}\n")
                return
            line = format_line_count(count)
            try:
                write_line_count(count, output or None)
            except OSError as write_error:
                self._append_log(f"[LineCount] Error: {write_error}")
                self._set_result(
                    "# File Line Count\n\n"
                    f"Number of lines: {count}\n\n"
                    f"Could not write the output file: {write_error}\n"
                )
                return
            if output:
                self._append_log(f"[LineCount] Wrote {output}")
            self._append_log(f"[LineCount] Done: {count} line(s).")
            self._set_result(
                "# File Line Count\n" + line + "\n"
                + (f"Output: {output}\n" if output else "")
            )

        self.run_in_background(work, done)
