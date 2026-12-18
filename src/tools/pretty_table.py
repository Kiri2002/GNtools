# pretty_table.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Pretty Table: normalise a table to a fixed output separator, optionally
# limiting the number of columns, a port of TBtools' TablePretty.

import os
import re


def fix_gui_pattern(value):
    """TBtools converts escaped \\t, \\r and \\n in the output separator."""
    return (
        value.replace("\\t", "\t")
        .replace("\\r", "\r")
        .replace("\\n", "\n")
    )


def split_columns(line, separator, limit=0, from_last=False):
    """Splits one line like TablePretty.process().

    ``limit`` 0 means no limit.  TBtools' "Seperate from Last" branch throws an
    ``ArrayIndexOutOfBoundsException`` for every row with at least ``limit``
    columns, so its intent is implemented instead: the leading cells are
    concatenated (without a separator, like TBtools) into the first column and
    the remaining cells stay separate.
    """
    if limit == 0:
        columns = re.split(separator, line)
        while columns and columns[-1] == "":
            columns.pop()
        return columns
    if not from_last:
        # Java's split() with a positive limit keeps trailing empty fields.
        return re.split(separator, line, maxsplit=limit - 1)
    columns = re.split(separator, line)
    keep = limit - 1
    if len(columns) > keep:
        head = "".join(columns[:len(columns) - keep])
        return [head] + columns[len(columns) - keep:]
    return columns + [""] * (limit - len(columns))


def pretty_table_text(text, in_sep="\\s+", out_sep="\\t", limit=0,
                      from_last=False):
    """Returns the pretty table text exactly as TablePretty writes it."""
    output_sep = fix_gui_pattern(out_sep)
    lines = []
    for line in text.splitlines():
        columns = split_columns(line, in_sep, limit=limit,
                                from_last=from_last)
        parts = []
        for column in columns:
            parts.append("null" if column is None else column)
        joined = "".join(part + output_sep for part in parts)
        if joined:
            joined = joined[:-1]
        lines.append(joined)
    return "".join(line + "\n" for line in lines)


def pretty_table(in_path, out_path=None, in_sep="\\s+", out_sep="\\t",
                 limit=0, from_last=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    result = pretty_table_text(
        text, in_sep=in_sep, out_sep=out_sep, limit=limit,
        from_last=from_last,
    )
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[PrettyTable] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class PrettyTableController(GxfPageController):
    def setup(self):
        self.input_notebook = self.builder.get_object("input_notebook")
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.paste_textview = self.builder.get_object("paste_textview")
        self.in_sep_entry = self.builder.get_object("in_sep_entry")
        self.out_sep_entry = self.builder.get_object("out_sep_entry")
        self.limit_spin = self.builder.get_object("limit_spin")
        self.from_last_check = self.builder.get_object("from_last_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Pretty Table",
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
        in_sep = self.in_sep_entry.get_text() or "\\s+"
        out_sep = self.out_sep_entry.get_text() or "\\t"
        limit = int(self.limit_spin.get_value())
        from_last = self.from_last_check.get_active()
        out_path = self.output_entry.get_text().strip()
        from_file = self.input_notebook.get_current_page() == 0
        if from_file:
            in_path = self.input_entry.get_text().strip()
            if not in_path or not os.path.isfile(in_path):
                self._append_log(
                    "[PrettyTable] Error: select an existing table file."
                )
                return
            self._append_log(
                f"[PrettyTable] {in_path} (split {in_sep!r}, limit {limit}) ..."
            )
            work = lambda: pretty_table(
                in_path, out_path or None, in_sep=in_sep, out_sep=out_sep,
                limit=limit, from_last=from_last, log=self._append_log,
            )
        else:
            buffer = self.paste_textview.get_buffer()
            text = buffer.get_text(
                buffer.get_start_iter(), buffer.get_end_iter(), True
            )
            if not text.strip():
                self._append_log(
                    "[PrettyTable] Error: paste a table first."
                )
                return
            self._append_log(
                f"[PrettyTable] Pasted text (split {in_sep!r}, "
                f"limit {limit}) ..."
            )

            def work():
                result = pretty_table_text(
                    text, in_sep=in_sep, out_sep=out_sep, limit=limit,
                    from_last=from_last,
                )
                if out_path:
                    with open(out_path, "w", encoding="utf-8",
                              newline="\n") as writer:
                        writer.write(result)
                    self._append_log(f"[PrettyTable] Wrote {out_path}")
                return result

        def done(result, error):
            if error is not None:
                self._append_log(f"[PrettyTable] Error: {error}")
                self._set_result(f"# Pretty Table\n\nError:\n{error}\n")
                return
            self._append_log("[PrettyTable] Done.")
            heading = "# Pretty Table\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(work, done)
