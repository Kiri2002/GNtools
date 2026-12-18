# plantcare_classify.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Simple PlantCARE Classify: append category and sub-category columns to a
# PlantCARE result table using the table bundled with TBtools.

import os

from gntools.tools.plantcare_classes import PLANTCARE_CLASSES


def classify_plantcare(input_path, output_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(input_path):
        raise ValueError(f"PlantCARE result not found: {input_path}")
    written = 0
    unmatched = 0
    short = 0
    with open(input_path, "r", encoding="utf-8", errors="replace") as reader, \
            open(output_path, "w", encoding="utf-8", newline="\n") as writer:
        for line in reader:
            line = line.rstrip("\r\n")
            columns = line.split("\t")
            if len(columns) > 7:
                entry = PLANTCARE_CLASSES.get(columns[7])
            else:
                entry = None
                short += 1
            if entry is None:
                if len(columns) > 7:
                    unmatched += 1
                writer.write(f"{line}\tNA\tNA\n")
            else:
                writer.write(f"{line}\t{entry[0]}\t{entry[1]}\n")
            written += 1
    log(f"[PlantCARE] {written} row(s) classified "
        f"({unmatched} unmatched, {short} short)")
    log(f"[PlantCARE] Wrote {output_path}")
    return {
        "out_path": output_path,
        "rows": written,
        "unmatched": unmatched,
        "short": short,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class PlantCareClassifyController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select PlantCARE Result Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Classified Table",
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
        table = self.input_entry.get_text().strip()
        if not table or not os.path.isfile(table):
            self._append_log(
                "[PlantCARE] Error: select a PlantCARE result table."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "PlantCARE_Classified.tab")
        self._append_log(f"[PlantCARE] Classifying {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PlantCARE] Error: {error}")
                self._set_result(
                    f"# Simple PlantCARE Classify\n\nError:\n{error}\n"
                )
                return
            self._append_log("[PlantCARE] Done.")
            self._set_result(
                "# Simple PlantCARE Classify\n"
                f"Rows: {stats['rows']}\n"
                f"Unmatched: {stats['unmatched']}\n"
                f"Short rows: {stats['short']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: classify_plantcare(
                table, output, log=self._append_log
            ),
            done,
        )
