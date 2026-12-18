# text_block_extract.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Text Block Extract: split a text file into blocks at a block-flag line and
# keep or drop blocks whose text matches any condition ID, a port of TBtools'
# TextBlockManipulator.

import os
import re


def split_blocks(text, flag_pattern, keep_header=True):
    """Returns (header_lines, blocks) using the block-flag regex."""
    lines = text.splitlines()
    pattern = re.compile(flag_pattern)
    header = []
    index = 0
    if keep_header:
        while index < len(lines) and not pattern.search(lines[index]):
            header.append(lines[index])
            index += 1
    blocks = []
    while index < len(lines):
        block = [lines[index]]
        index += 1
        while index < len(lines) and not pattern.search(lines[index]):
            block.append(lines[index])
            index += 1
        blocks.append(block)
    return header, blocks


def block_text(block):
    # Every block line is written with a newline, including the last one.
    return "".join(line + "\n" for line in block)


def block_matches(text, ids, match_mode, case_sensitive):
    if match_mode == "match":
        if case_sensitive:
            return any(text == value for value in ids)
        for value in ids:
            try:
                if re.fullmatch(value, text, re.IGNORECASE):
                    return True
            except re.error:
                continue
        return False
    if case_sensitive:
        return any(value in text for value in ids)
    for value in ids:
        try:
            if re.search(value, text, re.IGNORECASE):
                return True
        except re.error:
            continue
    return False


def text_block_extract_text(text, ids, flag_pattern, match_mode="contain",
                            selected_mode="extract", case_sensitive=True,
                            keep_header=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    header, blocks = split_blocks(text, flag_pattern, keep_header=keep_header)
    output = []
    if keep_header:
        output.extend(header)
    kept = 0
    for block in blocks:
        content = block_text(block)
        matched = block_matches(
            content, ids, match_mode=match_mode,
            case_sensitive=case_sensitive,
        )
        keep = matched if selected_mode == "extract" else not matched
        if keep:
            kept += 1
            output.append(content.rstrip("\n"))
    log(f"[TextBlock] {len(blocks)} block(s), kept {kept}.")
    return "".join(line + "\n" for line in output)


def text_block_extract(in_path, ids, flag_pattern, out_path=None,
                       match_mode="contain", selected_mode="extract",
                       case_sensitive=True, keep_header=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input file not found: {in_path}")
    try:
        pattern = re.compile(flag_pattern)
    except re.error as error:
        raise ValueError(f"Invalid block flag regex: {error}") from None
    if not ids:
        raise ValueError("The condition ID list is empty.")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    result = text_block_extract_text(
        text, ids, pattern.pattern, match_mode=match_mode,
        selected_mode=selected_mode, case_sensitive=case_sensitive,
        keep_header=keep_header, log=log,
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[TextBlock] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TextBlockExtractController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.flag_entry = self.builder.get_object("flag_entry")
        self.id_textview = self.builder.get_object("id_textview")
        self.contain_check = self.builder.get_object("contain_check")
        self.match_check = self.builder.get_object("match_check")
        self.extract_check = self.builder.get_object("extract_check")
        self.filter_check = self.builder.get_object("filter_check")
        self.case_check = self.builder.get_object("case_check")
        self.header_check = self.builder.get_object("header_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Extracted Text",
        )
        for entry in (self.input_entry, self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        # Matching/filter modes are mutually exclusive.
        self.contain_check.connect(
            "toggled", self._on_contain_toggled
        )
        self.match_check.connect("toggled", self._on_match_toggled)
        self.extract_check.connect(
            "toggled", self._on_extract_toggled
        )
        self.filter_check.connect("toggled", self._on_filter_toggled)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_contain_toggled(self, button):
        if button.get_active():
            self.match_check.set_active(False)

    def _on_match_toggled(self, button):
        if button.get_active():
            self.contain_check.set_active(False)

    def _on_extract_toggled(self, button):
        if button.get_active():
            self.filter_check.set_active(False)

    def _on_filter_toggled(self, button):
        if button.get_active():
            self.extract_check.set_active(False)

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

    def _ids(self):
        buffer = self.id_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, _button):
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log("[TextBlock] Error: select an input text file.")
            return
        ids = self._ids()
        if not ids:
            self._append_log("[TextBlock] Error: the condition ID list is empty.")
            return
        flag = self.flag_entry.get_text()
        match_mode = "match" if self.match_check.get_active() else "contain"
        selected_mode = "filter" if self.filter_check.get_active() else "extract"
        case_sensitive = self.case_check.get_active()
        keep_header = self.header_check.get_active()
        out_path = self.output_entry.get_text().strip()
        self._append_log(
            f"[TextBlock] {in_path} (flag {flag!r}, {match_mode}/"
            f"{selected_mode}, {len(ids)} ID(s)) ..."
        )

        def done(result, error):
            if error is not None:
                self._append_log(f"[TextBlock] Error: {error}")
                self._set_result(f"# Text Block Extract\n\nError:\n{error}\n")
                return
            self._append_log("[TextBlock] Done.")
            heading = "# Text Block Extract\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: text_block_extract(
                in_path, ids, flag, out_path or None,
                match_mode=match_mode, selected_mode=selected_mode,
                case_sensitive=case_sensitive, keep_header=keep_header,
                log=self._append_log,
            ),
            done,
        )
