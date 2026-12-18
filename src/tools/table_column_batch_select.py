# table_column_batch_select.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Column(Batch) Manipulate: select columns by a list of regexes, a port
# of TBtools' TableColSelector.  Patterns keep their list order when sorting,
# and the first matching pattern owns a column.

import gzip
import os
import re

SEPARATORS = {"tab": "\t", "comma": ",", "space": r"\s+"}
MATCH_MODES = ("Match", "Contain")


def _open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace",
                         newline=None)
    return open(path, "r", encoding="utf-8", errors="replace", newline=None)


def _split(line, separator):
    parts = re.split(separator, line)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def table_column_batch_select_text(text, patterns, separator="tab",
                                   match_mode="Match", case_sensitive=False,
                                   sort_by_list=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if match_mode not in MATCH_MODES:
        raise ValueError(f"Unknown match mode: {match_mode}")
    patterns = [value for value in patterns if not re.fullmatch(r"\s*", value)]
    if not patterns:
        raise ValueError("The pattern list is empty.")
    flags = 0 if case_sensitive else re.IGNORECASE
    compiled = [re.compile(value, flags) for value in patterns]
    lines = text.splitlines()
    if not lines:
        raise ValueError("The input table is empty.")
    column_names = _split(lines[0], SEPARATORS[separator])
    buckets = [[] for _ in compiled]
    hit_columns = set()
    for index, name in enumerate(column_names):
        for position, pattern in enumerate(compiled):
            if match_mode == "Match":
                matched = pattern.fullmatch(name)
            else:
                matched = pattern.search(name)
            if matched:
                buckets[position].append(index)
                hit_columns.add(index)
                break
    if not hit_columns:
        raise ValueError("No column matched the pattern list.")
    if sort_by_list:
        ordered = [index for bucket in buckets for index in bucket]
    else:
        ordered = sorted(hit_columns)
    output = ["\t".join(column_names[index] for index in ordered)]
    for line in lines[1:]:
        columns = _split(line, SEPARATORS[separator])
        if ordered and ordered[-1] >= len(columns):
            log(f"[ColBatch] Skip short line: {line[:60]!r}")
            continue
        output.append("\t".join(columns[index] for index in ordered))
    return "".join(line + "\n" for line in output)


def table_column_batch_select(in_path, patterns, out_path=None,
                              separator="tab", match_mode="Match",
                              case_sensitive=False, sort_by_list=True,
                              log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with _open_text(in_path) as handle:
        text = handle.read()
    result = table_column_batch_select_text(
        text, patterns, separator=separator, match_mode=match_mode,
        case_sensitive=case_sensitive, sort_by_list=sort_by_list, log=log,
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[ColBatch] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableColumnBatchSelectController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.sep_dropdown = self.builder.get_object("sep_dropdown")
        self.match_dropdown = self.builder.get_object("match_dropdown")
        self.case_check = self.builder.get_object("case_check")
        self.sort_check = self.builder.get_object("sort_check")
        self.patterns_textview = self.builder.get_object("patterns_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Selected Columns",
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

    def _patterns(self):
        buffer = self.patterns_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line for line in text.splitlines() if line]

    def _on_run_clicked(self, _button):
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                "[ColBatch] Error: select an existing table file."
            )
            return
        patterns = self._patterns()
        if not patterns:
            self._append_log(
                "[ColBatch] Error: list at least one pattern."
            )
            return
        separators = ("tab", "comma", "space")
        chosen = self.sep_dropdown.get_selected()
        separator = separators[chosen] if 0 <= chosen < 3 else "tab"
        match_mode = MATCH_MODES[
            self.match_dropdown.get_selected()
            if 0 <= self.match_dropdown.get_selected() < len(MATCH_MODES)
            else 0
        ]
        out_path = self.output_entry.get_text().strip()
        self._append_log(
            f"[ColBatch] Selecting columns with {len(patterns)} pattern(s) ..."
        )

        def done(result, error):
            if error is not None:
                self._append_log(f"[ColBatch] Error: {error}")
                self._set_result(
                    f"# Table Column(Batch) Manipulate\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ColBatch] Done.")
            heading = "# Table Column(Batch) Manipulate\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(
            lambda: table_column_batch_select(
                in_path, patterns, out_path or None,
                separator=separator, match_mode=match_mode,
                case_sensitive=self.case_check.get_active(),
                sort_by_list=self.sort_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
