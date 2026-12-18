# batch_string_replace.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Batch String Replace: apply an ordered pattern -> replacement list to every
# line of a text file, mirroring TBtools' BatchStringReplace.

import os
import re


def parse_replacement_map(text, full_word_match=True, log=None):
    """Parses pattern<TAB>replacement lines into compiled patterns.

    TBtools crashes on a map line without a tab-separated replacement; such
    lines are skipped with a log message here.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    entries = []
    for number, line in enumerate(text.splitlines(), start=1):
        line = line.rstrip("\r")
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            log(
                f"[Replace] Skip map line {number}: no tab-separated "
                "replacement."
            )
            continue
        pattern_text, replacement = parts[0], parts[1]
        if full_word_match:
            pattern_text = r"\b" + pattern_text + r"\b"
        try:
            pattern = re.compile(pattern_text)
        except re.error as error:
            log(f"[Replace] Skip map line {number}: {error}")
            continue
        entries.append((pattern, _replacement_function(replacement)))
    return entries


def _replacement_function(replacement):
    """Turns a Java replacement (``$1``, ``\\x``) into a Python callback."""

    def build(match):
        out = []
        index = 0
        while index < len(replacement):
            char = replacement[index]
            if char == "\\" and index + 1 < len(replacement):
                out.append(replacement[index + 1])
                index += 2
                continue
            if char == "$" and index + 1 < len(replacement):
                digits = ""
                cursor = index + 1
                while cursor < len(replacement) and replacement[cursor].isdigit():
                    digits += replacement[cursor]
                    cursor += 1
                if digits:
                    try:
                        out.append(match.group(int(digits)) or "")
                    except (IndexError, re.error):
                        out.append("")
                    index = cursor
                    continue
            out.append(char)
            index += 1
        return "".join(out)

    return build


def replace_lines(lines, entries):
    """Applies every replacement in order to every line (Java replaceAll)."""
    for line in lines:
        for pattern, replacement in entries:
            line = pattern.sub(replacement, line)
        yield line


def batch_replace(in_path, map_path, out_path=None, full_word_match=True,
                  log=None):
    """Replaces text in a file and returns the resulting text."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input file not found: {in_path}")
    if not os.path.isfile(map_path):
        raise ValueError(f"Replacement map not found: {map_path}")
    with open(map_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        entries = parse_replacement_map(
            handle.read(), full_word_match=full_word_match, log=log
        )
    if not entries:
        raise ValueError("The replacement map has no usable entries.")
    log(f"[Replace] {len(entries)} replacement rule(s).")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        lines = [line.rstrip("\n") for line in handle]
    text = "".join(line + "\n" for line in replace_lines(lines, entries))
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(text)
        log(f"[Replace] Wrote {len(lines)} line(s) to {out_path}")
    else:
        log(f"[Replace] Processed {len(lines)} line(s).")
    return text


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class BatchStringReplaceController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.map_entry = self.builder.get_object("map_entry")
        self.map_btn = self.builder.get_object("map_btn")
        self.fullword_check = self.builder.get_object("fullword_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input File",
        )
        bind_file_chooser(
            self.map_btn, self.map_entry, self.window,
            mode="open", title="Select Replacement Map",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Replaced Text",
        )
        for entry in (self.input_entry, self.map_entry, self.output_entry):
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
        map_path = self.map_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log("[Replace] Error: select an input text file.")
            return
        if not map_path or not os.path.isfile(map_path):
            self._append_log("[Replace] Error: select a replacement map file.")
            return
        out_path = self.output_entry.get_text().strip()
        full_word = self.fullword_check.get_active()
        self._append_log(
            f"[Replace] {in_path} with map {map_path} "
            f"(full word: {full_word}) ..."
        )

        def done(text, error):
            if error is not None:
                self._append_log(f"[Replace] Error: {error}")
                self._set_result(f"# Batch String Replace\n\nError:\n{error}\n")
                return
            self._append_log("[Replace] Done.")
            heading = "# Batch String Replace\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + text)

        self.run_in_background(
            lambda: batch_replace(
                in_path, map_path, out_path or None,
                full_word_match=full_word, log=self._append_log,
            ),
            done,
        )
