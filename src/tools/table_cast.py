# table_cast.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Table Cast: turn a three-column table into a wide matrix, a port of TBtools'
# TableCast.

import os


def _split(line):
    parts = line.split("\t")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def table_cast_text(text, na_value="NA", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    column_names = []
    rows = {}
    for line in text.splitlines():
        columns = _split(line)
        if len(columns) < 3:
            log(f"[TableCast] Skip short line: {line[:60]!r}")
            continue
        row_key, column_key, value = columns[0], columns[1], columns[2]
        if column_key not in column_names:
            column_names.append(column_key)
        row_values = rows.setdefault(row_key, {})
        if column_key in row_values:
            row_values[column_key] = row_values[column_key] + ";" + value
        else:
            row_values[column_key] = value
    output = ["\t" + "\t".join(column_names)]
    for row_key, row_values in rows.items():
        cells = [
            row_values.get(column_key, na_value) for column_key in column_names
        ]
        output.append(row_key + "\t" + "\t".join(cells))
    return "".join(line + "\n" for line in output)


def table_cast(in_path, out_path=None, na_value="NA", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Input table not found: {in_path}")
    with open(in_path, "r", encoding="utf-8", errors="replace",
              newline=None) as handle:
        text = handle.read()
    result = table_cast_text(text, na_value=na_value, log=log)
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[TableCast] Wrote {out_path}")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TableCastController(GxfPageController):
    def setup(self):
        self.input_notebook = self.builder.get_object("input_notebook")
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.paste_textview = self.builder.get_object("paste_textview")
        self.na_entry = self.builder.get_object("na_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Cast Table",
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
        na_value = self.na_entry.get_text() or "NA"
        out_path = self.output_entry.get_text().strip()
        from_file = self.input_notebook.get_current_page() == 0
        if from_file:
            in_path = self.input_entry.get_text().strip()
            if not in_path or not os.path.isfile(in_path):
                self._append_log(
                    "[TableCast] Error: select an existing table file."
                )
                return
            self._append_log(f"[TableCast] Casting {in_path} ...")
            work = lambda: table_cast(
                in_path, out_path or None, na_value=na_value,
                log=self._append_log,
            )
        else:
            buffer = self.paste_textview.get_buffer()
            text = buffer.get_text(
                buffer.get_start_iter(), buffer.get_end_iter(), True
            )
            if not text.strip():
                self._append_log("[TableCast] Error: paste a table first.")
                return
            self._append_log("[TableCast] Casting pasted text ...")

            def work():
                result = table_cast_text(
                    text, na_value=na_value, log=self._append_log
                )
                if out_path:
                    with open(out_path, "w", encoding="utf-8",
                              newline="\n") as writer:
                        writer.write(result)
                    self._append_log(f"[TableCast] Wrote {out_path}")
                return result

        def done(result, error):
            if error is not None:
                self._append_log(f"[TableCast] Error: {error}")
                self._set_result(f"# Table Cast\n\nError:\n{error}\n")
                return
            self._append_log("[TableCast] Done.")
            heading = "# Table Cast\n"
            if out_path:
                heading += f"Output: {out_path}\n\n"
            self._set_result(heading + result)

        self.run_in_background(work, done)
