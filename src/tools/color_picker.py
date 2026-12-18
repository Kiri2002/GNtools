# color_picker.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# ColorPicker: a GTK colour chooser page that reports HEX, RGB and normalised
# components, replacing TBtools' Swing ColorSelector dialog.

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402


def rgba_to_hex(rgba):
    red = round(rgba.red * 255)
    green = round(rgba.green * 255)
    blue = round(rgba.blue * 255)
    return f"#{red:02X}{green:02X}{blue:02X}"


def rgba_to_rgb(rgba):
    red = round(rgba.red * 255)
    green = round(rgba.green * 255)
    blue = round(rgba.blue * 255)
    return f"{red},{green},{blue}"


class ColorPickerController(GxfPageController):
    def setup(self):
        self.container = self.builder.get_object("color_container")
        self.hex_entry = self.builder.get_object("hex_entry")
        self.rgb_entry = self.builder.get_object("rgb_entry")
        self.normalised_entry = self.builder.get_object("normalised_entry")
        self.copy_hex_btn = self.builder.get_object("copy_hex_btn")
        self.copy_rgb_btn = self.builder.get_object("copy_rgb_btn")
        self.swatch = self.builder.get_object("swatch")

        dialog = Gtk.ColorDialog(title="Pick a Color")
        self.color_button = Gtk.ColorDialogButton(dialog=dialog)
        self.color_button.set_rgba(Gdk.RGBA(0, 0, 0, 1))
        self.color_button.set_size_request(220, 64)
        self.container.append(self.color_button)
        self.color_button.connect("notify::rgba", self._on_color_changed)
        self.copy_hex_btn.connect("clicked", self._copy, self.hex_entry)
        self.copy_rgb_btn.connect("clicked", self._copy, self.rgb_entry)
        self._on_color_changed(self.color_button, None)

    def _on_color_changed(self, button, _pspec):
        rgba = button.get_rgba()
        hex_value = rgba_to_hex(rgba)
        rgb_value = rgba_to_rgb(rgba)
        self.hex_entry.set_text(hex_value)
        self.rgb_entry.set_text(rgb_value)
        self.normalised_entry.set_text(
            f"{rgba.red:.4f},{rgba.green:.4f},{rgba.blue:.4f}"
        )
        self._set_result(
            "# ColorPicker\n\n"
            f"HEX: {hex_value}\n"
            f"RGB (0-255): {rgb_value}\n"
            f"RGB (0-1): {rgba.red:.4f}, {rgba.green:.4f}, "
            f"{rgba.blue:.4f}\n"
        )

    def _copy(self, _button, entry):
        clipboard = Gdk.Display.get_default().get_clipboard()
        clipboard.set(entry.get_text())
        self._append_log(f"[ColorPicker] Copied {entry.get_text()}")
