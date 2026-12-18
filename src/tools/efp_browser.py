# efp_browser.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# eFP Browser: recolours the sample regions of a TGA pictograph by gene
# expression values and adds a colour legend.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _parse_rgb(text):
    parts = text.strip().replace("#", "").split(",")
    if len(parts) == 1 and len(parts[0]) == 6:
        value = parts[0]
        return tuple(int(value[i:i + 2], 16) for i in (0, 2, 4))
    if len(parts) != 3:
        raise ValueError(f"Invalid RGB value: {text}")
    return tuple(int(part.strip()) for part in parts)


def read_color_code(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"Sample colour file not found: {path}")
    color2sample = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            sample = columns[0].strip()
            if not sample or sample.startswith("#"):
                continue
            try:
                color2sample[_parse_rgb(columns[1])] = sample
            except ValueError:
                continue
    if not color2sample:
        raise ValueError("No sample-to-colour rows were found.")
    log(f"[eFP] {len(color2sample)} sample colour(s)")
    return color2sample


def read_expression(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"Expression matrix not found: {path}")
    rows = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        samples = [name.strip() for name in header[1:]]
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or not line.strip():
                continue
            columns = line.split("\t")
            gene = columns[0].strip()
            values = {}
            for index, sample in enumerate(samples, start=1):
                if index >= len(columns):
                    break
                try:
                    values[sample] = float(columns[index])
                except ValueError:
                    continue
            if gene and values:
                rows[gene] = values
    if not rows:
        raise ValueError("The expression matrix has no usable gene rows.")
    log(f"[eFP] {len(rows)} gene(s), {len(samples)} sample(s)")
    return rows, samples


def _blend(first, second, fraction):
    fraction = max(0.0, min(1.0, fraction))
    return tuple(int(round(first[i] + (second[i] - first[i]) * fraction))
                 for i in range(3))


def map_value(value, low, mid, high, low_color, mid_color, high_color):
    if value <= low:
        return low_color
    if value >= high:
        return high_color
    if value <= mid:
        span = max(mid - low, 1e-12)
        return _blend(low_color, mid_color, (value - low) / span)
    span = max(high - mid, 1e-12)
    return _blend(mid_color, high_color, (value - mid) / span)


def efp_browser(tga_path, color_path, expression_path, gene, out_png,
                low_color="#2c58af", mid_color="#f0eaae", high_color="#d22f2a",
                legend_min=None, legend_max=None, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    color2sample = read_color_code(color_path, log=log)
    genes, _samples = read_expression(expression_path, log=log)
    if gene not in genes:
        raise ValueError(f"Gene '{gene}' is not in the expression matrix.")
    values = genes[gene]
    mapped = [value for sample, value in values.items()
              if sample in set(color2sample.values())]
    if legend_min is None:
        legend_min = min(mapped) if mapped else min(values.values())
    if legend_max is None:
        legend_max = max(mapped) if mapped else max(values.values())
    if legend_max <= legend_min:
        legend_max = legend_min + 1.0
    middle = (legend_min + legend_max) / 2.0

    from PIL import Image

    if not os.path.isfile(tga_path):
        raise ValueError(f"TGA image not found: {tga_path}")
    image = Image.open(tga_path).convert("RGB")
    pixels = image.load()
    low = _parse_rgb(low_color)
    mid = _parse_rgb(mid_color)
    high = _parse_rgb(high_color)
    painted = 0
    missing = 0
    for x in range(image.width):
        for y in range(image.height):
            sample = color2sample.get(pixels[x, y])
            if sample is None:
                continue
            if sample not in values:
                missing += 1
                continue
            pixels[x, y] = map_value(values[sample], legend_min, middle,
                                     legend_max, low, mid, high)
            painted += 1
    if missing:
        log(f"[eFP] {missing} pixel(s) had no expression value")
    log(f"[eFP] Recoloured {painted} pixel(s)")
    image.save(out_png)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(6.0, 2.0))
    gradient = [map_value(legend_min + (legend_max - legend_min) * index / 255.0,
                          legend_min, middle, legend_max, low, mid, high)
                for index in range(256)]
    axis.imshow([[[component / 255.0 for component in color]
                  for color in gradient]], aspect="auto",
                extent=[legend_min, legend_max, 0, 1])
    for tick in (legend_min, middle, legend_max):
        axis.plot([tick, tick], [0, 0.35], color="black", linewidth=1.0)
        axis.text(tick, -0.12, f"{tick:g}", ha="center", va="top",
                  fontsize=8)
    axis.set_xlim(legend_min, legend_max)
    axis.set_ylim(-0.35, 1.0)
    axis.set_yticks([])
    axis.set_title(f"{gene} expression")
    figure.tight_layout()
    legend_path = out_png + ".legend.png"
    figure.savefig(legend_path, dpi=150)
    plt.close(figure)
    log(f"[eFP] Wrote {out_png}")
    log(f"[eFP] Wrote {legend_path}")
    return {"out_path": out_png, "legend_path": legend_path,
            "painted": painted, "min": legend_min, "max": legend_max}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class EfpBrowserController(GxfPageController):
    def setup(self):
        for name in ("tga", "color", "expression", "gene", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
        for name in ("tga", "color", "expression", "output"):
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.list_button = self.builder.get_object("list_button")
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
                          mode="save", title="Save eFP Image")
        for name in ("tga", "color", "expression", "output"):
            entry = getattr(self, f"{name}_entry")
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.list_button.connect("clicked", self._on_list)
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

    def _on_list(self, _button):
        path = self.expression_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log("[eFP] Error: select the expression matrix.")
            return
        try:
            genes, samples = read_expression(path, log=self._append_log)
        except ValueError as error:
            self._append_log(f"[eFP] Error: {error}")
            return
        preview = "\n".join(genes)
        self._set_result(
            "# eFP Browser\n"
            f"Genes: {len(genes)}\n"
            f"Samples: {', '.join(samples)}\n\n{preview[:200000]}"
        )

    def _on_run_clicked(self, _button):
        tga = self.tga_entry.get_text().strip()
        color = self.color_entry.get_text().strip()
        expression = self.expression_entry.get_text().strip()
        gene = self.gene_entry.get_text().strip()
        if not tga or not os.path.isfile(tga):
            self._append_log("[eFP] Error: select the TGA image.")
            return
        if not color or not os.path.isfile(color):
            self._append_log("[eFP] Error: select the sample colour table.")
            return
        if not expression or not os.path.isfile(expression):
            self._append_log("[eFP] Error: select the expression matrix.")
            return
        if not gene:
            self._append_log("[eFP] Error: enter a gene name.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(tga) or "."
            output = os.path.join(directory, f"{gene}_eFP.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        try:
            legend_min = (float(self.min_entry.get_text().strip())
                          if self.min_entry.get_text().strip() else None)
            legend_max = (float(self.max_entry.get_text().strip())
                          if self.max_entry.get_text().strip() else None)
        except ValueError:
            self._append_log("[eFP] Error: legend bounds must be numbers.")
            return
        self._append_log(f"[eFP] Painting {gene} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[eFP] Error: {error}")
                self._set_result(f"# eFP Browser\n\nError:\n{error}\n")
                return
            self._append_log("[eFP] Done.")
            self._set_result(
                "# eFP Browser\n"
                f"Gene: {gene}\n"
                f"Recoloured pixels: {stats['painted']}\n"
                f"Legend range: {stats['min']:g} - {stats['max']:g}\n"
                f"Image: {stats['out_path']}\n"
                f"Legend: {stats['legend_path']}\n"
            )

        self.run_in_background(
            lambda: efp_browser(
                tga, color, expression, gene, output,
                low_color=self.low_entry.get_text().strip() or "#2c58af",
                mid_color=self.mid_entry.get_text().strip() or "#f0eaae",
                high_color=self.high_entry.get_text().strip() or "#d22f2a",
                legend_min=legend_min, legend_max=legend_max,
                log=self._append_log,
            ),
            done,
        )
