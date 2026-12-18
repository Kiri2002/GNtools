# discrete_color_scheme.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Discreted ColorScheme Generator: append an RGB colour to every line of a
# table, assigning one colour per unique value of a chosen column.

import colorsys
import os

_GOLDEN_ANGLE = 0.618033988749895


def _rgb_for(index):
    hue = (index * _GOLDEN_ANGLE) % 1.0
    saturation = 0.65 + 0.2 * ((index * 7) % 3) / 2.0
    value = 0.95 - 0.1 * ((index * 5) % 4) / 3.0
    red, green, blue = colorsys.hsv_to_rgb(hue, saturation, value)
    return (round(red * 255), round(green * 255), round(blue * 255))


def discrete_color_scheme(in_path, out_path=None, column=0, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"Table not found: {in_path}")
    column = int(column)
    if column < 0:
        raise ValueError("The colour column index must not be negative.")
    assigned = {}
    output = []
    with open(in_path, "r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line:
                output.append(line)
                continue
            columns = line.split("\t")
            if column >= len(columns):
                log(f"[ColorScheme] Skip short line {line_number}")
                output.append(line)
                continue
            key = columns[column]
            if key not in assigned:
                assigned[key] = _rgb_for(len(assigned))
            red, green, blue = assigned[key]
            output.append(line + f"\t{red},{green},{blue}")
    result = "\n".join(output) + "\n"
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
            writer.write(result)
        log(f"[ColorScheme] Wrote {out_path}")
    log(f"[ColorScheme] {len(assigned)} unique value(s)")
    return result


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class DiscreteColorSchemeController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.column_spin = self.builder.get_object("column_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Coloured Table",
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
            self._append_log("[ColorScheme] Error: select a table file.")
            return
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            directory = out_path or os.path.dirname(in_path) or "."
            base = os.path.splitext(os.path.basename(in_path))[0]
            out_path = os.path.join(directory, base + "_colored.tsv")
        self._append_log(f"[ColorScheme] Annotating {in_path} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[ColorScheme] Error: {error}")
                self._set_result(
                    f"# Discrete Color Scheme\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ColorScheme] Done.")
            self._set_result(
                "# Discrete Color Scheme\n"
                f"Output: {out_path}\n\n"
                + result[:100000]
            )

        self.run_in_background(
            lambda: discrete_color_scheme(
                in_path, out_path,
                column=int(self.column_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
