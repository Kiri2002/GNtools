# upset_plot_batch.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# UpSet Plot (Batch): one ID list per file, plotted as an UpSet intersection
# chart. Set names are the file names, as in TBtools' Quick UpSet Plot.

import os
import tempfile

from gntools.tools.upset_plot import upset_plot


def read_file_paths(list_path="", text=""):
    raw = ""
    if list_path:
        if not os.path.isfile(list_path):
            raise ValueError(f"File list not found: {list_path}")
        with open(list_path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    files = []
    for line in raw.splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            files.append(line)
    return files


def upset_plot_batch(files, out_png, min_sets=1, max_intersections=20,
                     dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if len(files) < 2:
        raise ValueError("UpSet Plot (Batch) needs at least two files.")
    sets = {}
    order = []
    for path in files:
        if not os.path.isfile(path):
            raise ValueError(f"ID list not found: {path}")
        name = os.path.basename(path)
        members = set()
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line = line.strip()
                if line:
                    members.add(line)
        if name in sets:
            log(f"[UpSetBatch] Duplicate set name {name!r}: last file wins.")
        else:
            order.append(name)
        sets[name] = members
        log(f"[UpSetBatch] {name}: {len(members)} ID(s)")

    handle, temp_path = tempfile.mkstemp(suffix=".sets", prefix="gntools-upset-")
    os.close(handle)
    try:
        with open(temp_path, "w", encoding="utf-8", newline="\n") as writer:
            for name in order:
                writer.write(f"#{name}\n")
                for identifier in sorted(sets[name]):
                    writer.write(identifier + "\n")
                writer.write("\n")
        return upset_plot(temp_path, out_png, min_sets=min_sets,
                          max_intersections=max_intersections, dpi=dpi,
                          log=log)
    finally:
        try:
            os.unlink(temp_path)
        except OSError:
            pass


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class UpsetBatchController(GxfPageController):
    def setup(self):
        self.list_entry = self.builder.get_object("list_entry")
        self.list_btn = self.builder.get_object("list_btn")
        self.files_textview = self.builder.get_object("files_textview")
        self.min_spin = self.builder.get_object("min_spin")
        self.max_spin = self.builder.get_object("max_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.list_btn, self.list_entry, self.window,
                          mode="open", title="Select File List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save UpSet Plot")
        for entry in (self.list_entry, self.output_entry):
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
        list_path = self.list_entry.get_text().strip()
        if list_path and not os.path.isfile(list_path):
            self._append_log("[UpSetBatch] Error: file list not found.")
            return
        buffer = self.files_textview.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)
        try:
            files = read_file_paths(list_path, text if not list_path else "")
        except ValueError as error:
            self._append_log(f"[UpSetBatch] Error: {error}")
            return
        if len(files) < 2:
            self._append_log(
                "[UpSetBatch] Error: provide at least two ID list files."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(files[0]) or "."
            output = os.path.join(directory, "UpSetBatch.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[UpSetBatch] Building {len(files)} set(s) ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[UpSetBatch] Error: {error}")
                self._set_result(f"# UpSet Plot (Batch)\n\nError:\n{error}\n")
                return
            self._append_log("[UpSetBatch] Done.")
            self._set_result(
                "# UpSet Plot (Batch)\n"
                f"Sets: {stats['sets']}\n"
                f"Combinations: {stats['combinations']}\n"
                f"Intersections shown: {stats['shown']}\n"
                f"IDs: {stats['ids']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: upset_plot_batch(
                files, output,
                min_sets=int(self.min_spin.get_value()),
                max_intersections=int(self.max_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
