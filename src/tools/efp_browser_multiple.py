# efp_browser_multiple.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Multiple eFP Browser: paint several genes onto the same TGA pictograph and
# save one image per gene plus a combined contact sheet.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

from gntools.tools.efp_browser import (  # noqa: E402
    _parse_rgb,
    map_value,
    read_color_code,
    read_expression,
)


def _read_gene_list(text):
    genes = []
    for line in (text or "").splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            genes.append(line)
    return genes


def _paint(image, color2sample, values, legend_min, legend_max, low, mid,
           high):
    from PIL import Image  # noqa: F401

    pixels = image.load()
    middle = (legend_min + legend_max) / 2.0
    painted = 0
    for x in range(image.width):
        for y in range(image.height):
            sample = color2sample.get(pixels[x, y])
            if sample is None:
                continue
            if sample not in values:
                continue
            pixels[x, y] = map_value(values[sample], legend_min, middle,
                                     legend_max, low, mid, high)
            painted += 1
    return painted


def multiple_efp_browser(tga_path, color_path, expression_path, out_dir,
                         gene_text="", low_color="#2c58af",
                         mid_color="#f0eaae", high_color="#d22f2a",
                         legend_min=None, legend_max=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    color2sample = read_color_code(color_path, log=log)
    genes, _samples = read_expression(expression_path, log=log)
    requested = _read_gene_list(gene_text)
    if requested:
        selected = [gene for gene in requested if gene in genes]
        missing = [gene for gene in requested if gene not in genes]
        if missing:
            log(f"[MultiEFP] Skipped unknown gene(s): {', '.join(missing)}")
        if not selected:
            raise ValueError("None of the listed genes is in the matrix.")
    else:
        selected = list(genes)
    if not os.path.isdir(out_dir):
        os.makedirs(out_dir, exist_ok=True)

    from PIL import Image

    if not os.path.isfile(tga_path):
        raise ValueError(f"TGA image not found: {tga_path}")
    original = Image.open(tga_path).convert("RGB")
    low = _parse_rgb(low_color)
    mid = _parse_rgb(mid_color)
    high = _parse_rgb(high_color)

    painted_images = []
    for gene in selected:
        values = genes[gene]
        mapped = [value for sample, value in values.items()
                  if sample in set(color2sample.values())]
        current_min = legend_min if legend_min is not None else (
            min(mapped) if mapped else min(values.values())
        )
        current_max = legend_max if legend_max is not None else (
            max(mapped) if mapped else max(values.values())
        )
        if current_max <= current_min:
            current_max = current_min + 1.0
        image = original.copy()
        painted = _paint(image, color2sample, values, current_min, current_max,
                         low, mid, high)
        path = os.path.join(out_dir, f"{gene}_eFP.png")
        image.save(path)
        log(f"[MultiEFP] {gene}: {painted} pixel(s) -> {path}")
        painted_images.append((gene, image, current_min, current_max))

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    columns = min(3, max(1, len(painted_images)))
    rows = (len(painted_images) + columns - 1) // columns
    figure, axes = plt.subplots(rows, columns,
                                figsize=(4.0 * columns, 3.2 * rows),
                                squeeze=False)
    global_min = min(item[2] for item in painted_images)
    global_max = max(item[3] for item in painted_images)
    for index, (gene, image, current_min, current_max) in enumerate(
            painted_images):
        axis = axes[index // columns][index % columns]
        axis.imshow(image)
        axis.set_title(f"{gene} ({current_min:g}-{current_max:g})",
                       fontsize=8)
        axis.axis("off")
    for index in range(len(painted_images), rows * columns):
        axes[index // columns][index % columns].axis("off")
    middle = (global_min + global_max) / 2.0
    gradient = [map_value(global_min + (global_max - global_min) * i / 255.0,
                          global_min, middle, global_max, low, mid, high)
                for i in range(256)]
    legend_axis = figure.add_axes([0.15, 0.07, 0.7, 0.03])
    legend_axis.imshow([[[component / 255.0 for component in color]
                         for color in gradient]], aspect="auto",
                       extent=[global_min, global_max, 0, 1])
    legend_axis.set_yticks([])
    legend_axis.set_title(f"Painted range {global_min:g} - {global_max:g}",
                          fontsize=8)
    summary = os.path.join(out_dir, "Multiple_eFP_summary.png")
    figure.subplots_adjust(left=0.03, right=0.97, top=0.86, bottom=0.16,
                           wspace=0.08, hspace=0.12)
    figure.savefig(summary, dpi=150)
    plt.close(figure)
    log(f"[MultiEFP] {len(painted_images)} image(s)")
    log(f"[MultiEFP] Wrote {summary}")
    return {"out_dir": out_dir, "summary": summary,
            "count": len(painted_images)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MultipleEfpController(GxfPageController):
    def setup(self):
        for name in ("tga", "color", "expression", "genes", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
        for name in ("tga", "color", "expression", "output"):
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.low_entry = self.builder.get_object("low_entry")
        self.mid_entry = self.builder.get_object("mid_entry")
        self.high_entry = self.builder.get_object("high_entry")
        self.min_entry = self.builder.get_object("min_entry")
        self.max_entry = self.builder.get_object("max_entry")

        bind_file_chooser(self.tga_btn, self.tga_entry, self.window,
                          mode="open", title="Select TGA Image")
        bind_file_chooser(self.color_btn, self.color_entry, self.window,
                          mode="open", title="Select Sample Colour Table")
        bind_file_chooser(self.expression_btn, self.expression_entry,
                          self.window, mode="open",
                          title="Select Expression Matrix")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="folder", title="Select Output Folder")
        for name in ("tga", "color", "expression", "output"):
            entry = getattr(self, f"{name}_entry")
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
        tga = self.tga_entry.get_text().strip()
        color = self.color_entry.get_text().strip()
        expression = self.expression_entry.get_text().strip()
        for label, path in (("TGA image", tga), ("sample colour table", color),
                            ("expression matrix", expression)):
            if not path or not os.path.isfile(path):
                self._append_log(f"[MultiEFP] Error: select the {label}.")
                return
        genes_text = ""
        buffer = self.genes_entry.get_buffer()
        genes_text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        output = self.output_entry.get_text().strip()
        if not output:
            output = os.path.join(os.path.dirname(tga) or ".", "eFP_Images")
        try:
            legend_min = (float(self.min_entry.get_text().strip())
                          if self.min_entry.get_text().strip() else None)
            legend_max = (float(self.max_entry.get_text().strip())
                          if self.max_entry.get_text().strip() else None)
        except ValueError:
            self._append_log(
                "[MultiEFP] Error: legend bounds must be numbers."
            )
            return
        self._append_log("[MultiEFP] Painting genes ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MultiEFP] Error: {error}")
                self._set_result(
                    f"# Multiple eFP Browser\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MultiEFP] Done.")
            self._set_result(
                "# Multiple eFP Browser\n"
                f"Images: {stats['count']}\n"
                f"Folder: {stats['out_dir']}\n"
                f"Summary: {stats['summary']}\n"
            )

        self.run_in_background(
            lambda: multiple_efp_browser(
                tga, color, expression, output,
                gene_text=genes_text,
                low_color=self.low_entry.get_text().strip() or "#2c58af",
                mid_color=self.mid_entry.get_text().strip() or "#f0eaae",
                high_color=self.high_entry.get_text().strip() or "#d22f2a",
                legend_min=legend_min, legend_max=legend_max,
                log=self._append_log,
            ),
            done,
        )
