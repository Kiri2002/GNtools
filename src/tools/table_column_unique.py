# table_column_unique.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Column Unique: count the unique values of one column, a port of
# TBtools' TableUniq.

import os
import re

_BLANK = re.compile(r"\s*", re.ASCII)


def _split(line, separator):
    parts = re.split(separator, line)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def table_unique_text(text, column_index, separator="\\t",
                      contain_header=False, comment_string="#",
                      sort_by_freq=True, show_counts=True, log=None):
    """Returns the unique-value table exactly as TableUniq writes it."""
    if log is None:
        log = lambda message: None  # noqa: E731
    lines = text.splitlines()
    counts = {}
    output = []
    start = 0
    if contain_header:
        while start < len(lines):
            line = lines[start]
            start += 1
            if _BLANK.fullmatch(line) or line.startswith(comment_string):
                continue
            columns = _split(line, separator)
            if len(columns) <= column_index:
                raise ValueError(
                    "The header line has no column at index "
                    f"{column_index}."
                )
            output.append(
                columns[column_index]
                + ("\tCount" if show_counts else "")
            )
            break
    # TBtools does not skip comments or blank lines in the counting loop.
    for line in lines[start:]:
        columns = _split(line, separator)
        if len(columns) <= column_index:
            log(f"[ColumnUnique] Skip short line: {line[:60]!r}")
            continue
        value = columns[column_index]
        counts[value] = counts.get(value, 0) + 1
    if sort_by_freq:
        rows = sorted(counts.items(), key=lambda item: -item[1])
    else:
        rows = list(counts.items())
    for value, count in rows:
        output.append(value + (f"\t{count}" if show_counts else ""))
    return "".join(line + "\n" for line in output)


def table_unique(in_path, column_index, out_path=None, separator="\\t",
                 contain_header=False, comment_string="#",
                 sort_by_freq=True, show_counts=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    result = table_unique_text(
        text, column_index, separator=separator,
        contain_header=contain_header, comment_string=comment_string,
        sort_by_freq=sort_by_freq, show_counts=show_counts, log=log,
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[ColumnUnique] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableColumnUniqueController(GxfPageController):
    def setup(self):
        self.input_notebook = self.builder.get_object("input_notebook")
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.paste_textview = self.builder.get_object("paste_textview")
        self.column_spin = self.builder.get_object("column_spin")
        self.separator_entry = self.builder.get_object("separator_entry")
        self.comment_entry = self.builder.get_object("comment_entry")
        self.header_check = self.builder.get_object("header_check")
        self.sort_check = self.builder.get_object("sort_check")
        self.count_check = self.builder.get_object("count_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Unique Table",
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
        column_index = int(self.column_spin.get_value())
        separator = self.separator_entry.get_text() or "\\t"
        comment_string = self.comment_entry.get_text()
        contain_header = self.header_check.get_active()
        sort_by_freq = self.sort_check.get_active()
        show_counts = self.count_check.get_active()
        out_path = self.output_entry.get_text().strip()
        from_file = self.input_notebook.get_current_page() == 0
        if from_file:
            in_path = self.input_entry.get_text().strip()
            if not in_path or not os.path.isfile(in_path):
                self._append_log(
                    "[ColumnUnique] Error: select an existing table file."
                )
                return
            self._append_log(
                f"[ColumnUnique] Counting column {column_index} of {in_path} "
                f"(separator {separator!r}) ..."
            )
            work = lambda: table_unique(
                in_path, column_index, out_path or None,
                separator=separator, contain_header=contain_header,
                comment_string=comment_string, sort_by_freq=sort_by_freq,
                show_counts=show_counts, log=self._append_log,
            )
        else:
            buffer = self.paste_textview.get_buffer()
            text = buffer.get_text(
                buffer.get_start_iter(), buffer.get_end_iter(), True
            )
            if not text.strip():
                self._append_log(
                    "[ColumnUnique] Error: paste a table first."
                )
                return
            self._append_log(
                f"[ColumnUnique] Counting column {column_index} of pasted "
                f"text (separator {separator!r}) ..."
            )
            work = lambda: self._pasted(
                text, column_index, out_path, separator, contain_header,
                comment_string, sort_by_freq, show_counts,
            )

        def done(result, error):
            if error is not None:
                self._append_log(f"[ColumnUnique] Error: {error}")
                self._set_result(
                    f"# Table Column Unique\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ColumnUnique] Done.")
            heading = "# Table Column Unique\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(work, done)

    def _pasted(self, text, column_index, out_path, separator,
                contain_header, comment_string, sort_by_freq, show_counts):
        result = table_unique_text(
            text, column_index, separator=separator,
            contain_header=contain_header, comment_string=comment_string,
            sort_by_freq=sort_by_freq, show_counts=show_counts,
            log=self._append_log,
        )
        if out_path:
            with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
                writer.write(result)
            self._append_log(f"[ColumnUnique] Wrote {out_path}")
        return result
