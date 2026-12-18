# invalid_char_clean.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Invalid Char Clean: replace every character outside tab/printable ASCII with
# an underscore and drop blank lines, a port of TBtools' FileCleaner.

import os
import re

_BLANK = re.compile(r"\s*", re.ASCII)


def clean_line(line):
    """Returns (cleaned_line, invalid_characters) for one input line."""
    output = []
    invalid = []
    for char in line:
        code = ord(char)
        if char == "\t" or 0x20 <= code <= 0x7E:
            output.append(char)
            continue
        invalid.append(char)
        # Java works on UTF-16 code units: non-BMP characters count twice.
        output.append("_" if code <= 0xFFFF else "__")
    return "".join(output), invalid


def clean_lines(lines, log=None):
    """Cleans lines the way FileCleaner.simplifyFile writes them."""
    if log is None:
        log = lambda message: None  # noqa: E731
    cleaned = []
    reported = set()
    for number, line in enumerate(lines, start=1):
        if _BLANK.fullmatch(line):
            continue
        text, invalid = clean_line(line)
        if invalid and number not in reported:
            reported.add(number)
            shown = invalid[0]
            log(f"[Clean] Invalid Char: [{shown}] at line:{number}")
            log(f"[Clean] {line}")
        cleaned.append(text)
    return cleaned


def clean_file(in_path, out_path=None, log=None):
    """Cleans a file and returns the resulting text."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input file not found: {in_path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        lines = [line.rstrip("\n") for line in handle]
    cleaned = clean_lines(lines, log=log)
    text = "".join(line + "\n" for line in cleaned)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(text)
        log(f"[Clean] Wrote {len(cleaned)} line(s) to {out_path}")
    else:
        log(f"[Clean] Kept {len(cleaned)} of {len(lines)} line(s)")
    return text


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class InvalidCharCleanController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Cleaned File",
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
            self._append_log("[Clean] Error: select an input text file.")
            return
        out_path = self.output_entry.get_text().strip()
        self._append_log(f"[Clean] Cleaning {in_path} ...")

        def done(text, error):
            if error is not None:
                self._append_log(f"[Clean] Error: {error}")
                self._set_result(f"# Invalid Char Clean\n\nError:\n{error}\n")
                return
            self._append_log("[Clean] Done.")
            heading = "# Invalid Char Clean\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + text)

        self.run_in_background(
            lambda: clean_file(in_path, out_path or None,
                               log=self._append_log),
            done,
        )
