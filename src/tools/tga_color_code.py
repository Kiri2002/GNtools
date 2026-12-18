# tga_color_code.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Prepare TGA Info. Files: extract the unique colours of a TGA image into a
# colour-code table and render a swatch preview.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_tga_colors(path):
    if not os.path.isfile(path):
        raise ValueError(f"TGA image not found: {path}")
    try:
        from PIL import Image
    except ImportError as error:  # pragma: no cover - Pillow is a dependency
        raise ValueError("Pillow is required to read TGA images.") from error
    image = Image.open(path)
    image = image.convert("RGB")
    width, height = image.size
    pixels = image.load()
    colors = []
    seen = set()
    for x in range(width):
        for y in range(height):
            rgb = pixels[x, y]
            if rgb not in seen:
                seen.add(rgb)
                colors.append(rgb)
    return colors


def write_color_table(colors, path):
    with open(path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("#Sample\tColorCode\n")
        for red, green, blue in colors:
            writer.write(f"\t{red},{green},{blue}\n")
    return path


def render_color_image(colors, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    rows = max(len(colors), 1)
    figure_height = max(1.5, 0.45 * rows + 1.0)
    figure, axis = plt.subplots(figsize=(4.0, figure_height))
    for index, (red, green, blue) in enumerate(colors):
        y = rows - index - 1
        axis.add_patch(Rectangle(
            (0.0, y), 1.0, 0.9,
            facecolor=(red / 255.0, green / 255.0, blue / 255.0),
            edgecolor="black", linewidth=0.6,
        ))
        axis.text(1.15, y + 0.45, f"{red},{green},{blue}",
                  va="center", ha="left", fontsize=8)
    axis.set_xlim(0.0, 3.0)
    axis.set_ylim(0.0, rows)
    axis.axis("off")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path


def prepare_tga_info(tga_path, tab_path, png_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    colors = read_tga_colors(tga_path)
    write_color_table(colors, tab_path)
    log(f"[TGA] {len(colors)} unique colour(s)")
    log(f"[TGA] Wrote {tab_path}")
    if png_path:
        render_color_image(colors, png_path)
        log(f"[TGA] Wrote {png_path}")
    return {"tab_path": tab_path, "png_path": png_path, "colors": len(colors)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class TgaColorCodeController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.tab_entry = self.builder.get_object("tab_entry")
        self.tab_btn = self.builder.get_object("tab_btn")
        self.png_entry = self.builder.get_object("png_entry")
        self.png_btn = self.builder.get_object("png_btn")

        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title="Select TGA Image")
        bind_file_chooser(self.tab_btn, self.tab_entry, self.window,
                          mode="save", title="Save Colour Table")
        bind_file_chooser(self.png_btn, self.png_entry, self.window,
                          mode="save", title="Save Colour Preview")
        for entry in (self.input_entry, self.tab_entry, self.png_entry):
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
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log("[TGA] Error: select the TGA image.")
            return
        tab = self.tab_entry.get_text().strip()
        if not tab or os.path.isdir(tab):
            directory = tab or os.path.dirname(path) or "."
            tab = os.path.join(directory, "ColorCode.tab.xls")
        png = self.png_entry.get_text().strip()
        if not png or os.path.isdir(png):
            directory = png or os.path.dirname(path) or "."
            png = os.path.join(directory, "ColorCode.png")
        self._append_log("[TGA] Reading colours ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[TGA] Error: {error}")
                self._set_result(
                    f"# Prepare TGA Info. Files\n\nError:\n{error}\n"
                )
                return
            self._append_log("[TGA] Done.")
            self._set_result(
                "# Prepare TGA Info. Files\n"
                f"Colours: {stats['colors']}\n"
                f"Table: {stats['tab_path']}\n"
                f"Preview: {stats['png_path']}\n"
            )

        self.run_in_background(
            lambda: prepare_tga_info(path, tab, png, log=self._append_log),
            done,
        )
