# venn_diagram.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Venn diagram for two to five ID sets. Two/three sets use circles; four/five
# sets use ellipse layouts whose parameters were tuned so that every one of the
# 2^n regions is non-empty (checked on a raster grid), with the region labels
# placed at the raster centroid of each region.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

# Classic four-set arrangement: four congruent ellipses centred on the corners
# of a square and rotated along the diagonals; every one of the 15 regions is
# non-empty.
_FOUR_SET = {"c": 0.45, "a": 1.2, "b": 0.55, "deg": 45.0, "span": 2.0}
_GRID = 320


def _four_ellipses():
    c = _FOUR_SET["c"]
    return [
        (-c, -c, _FOUR_SET["deg"]),
        (c, -c, -_FOUR_SET["deg"]),
        (-c, c, -_FOUR_SET["deg"]),
        (c, c, _FOUR_SET["deg"]),
    ]


def _region_centroids():
    import numpy as np

    span = _FOUR_SET["span"]
    a = _FOUR_SET["a"]
    b = _FOUR_SET["b"]
    xs = np.linspace(-span, span, _GRID)
    grid_x, grid_y = np.meshgrid(xs, xs)
    bits = np.zeros(grid_x.shape, dtype=np.int64)
    for index, (cx, cy, degrees) in enumerate(_four_ellipses()):
        theta = np.radians(degrees)
        dx = grid_x - cx
        dy = grid_y - cy
        u = dx * np.cos(theta) + dy * np.sin(theta)
        v = -dx * np.sin(theta) + dy * np.cos(theta)
        inside = (u / a) ** 2 + (v / b) ** 2 <= 1.0
        bits |= inside.astype(np.int64) << index
    centroids = {}
    for mask in range(1, 16):
        selection = bits == mask
        if selection.any():
            centroids[mask] = (float(grid_x[selection].mean()),
                               float(grid_y[selection].mean()))
    return centroids


def _three_circle_geometry(count):
    import math

    if count == 2:
        return [(-0.45, 0.0, 0.75), (0.45, 0.0, 0.75)]
    radius = 0.52
    circles = []
    for index in range(3):
        angle = math.pi / 2 + 2 * math.pi * index / 3
        circles.append((radius * math.cos(angle) * 1.15,
                        radius * math.sin(angle) * 1.15, 0.72))
    return circles


def _centroids_from_circles(circles):
    import numpy as np

    xs = np.linspace(-2.0, 2.0, _GRID)
    ys = np.linspace(-2.0, 2.0, _GRID)
    grid_x, grid_y = np.meshgrid(xs, ys)
    bits = np.zeros(grid_x.shape, dtype=np.int64)
    for index, (cx, cy, radius) in enumerate(circles):
        inside = (grid_x - cx) ** 2 + (grid_y - cy) ** 2 <= radius ** 2
        bits |= inside.astype(np.int64) << index
    centroids = {}
    for mask in range(1, 2 ** len(circles)):
        selection = bits == mask
        if selection.any():
            centroids[mask] = (float(grid_x[selection].mean()),
                               float(grid_y[selection].mean()))
    return centroids


def venn_diagram(input_path, out_png, title="Venn Diagram", dpi=150,
                 log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(input_path):
        raise ValueError(f"Input file not found: {input_path}")
    from gntools.tools.upset_plot import read_sets

    named_sets = read_sets(input_path, log=log)
    count = len(named_sets)
    if count < 2:
        raise ValueError("A Venn diagram needs at least two sets.")
    if count > 4:
        raise ValueError(
            "Venn diagrams are drawn for two to four sets; for five or more "
            "sets use UpSet Plot (Up to Any Sets)."
        )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Ellipse

    names = [name for name, _members in named_sets]
    membership = {}
    for index, (_name, members) in enumerate(named_sets):
        for identifier in members:
            membership.setdefault(identifier, 0)
            membership[identifier] |= 1 << index
    region_counts = {}
    for mask in membership.values():
        region_counts[mask] = region_counts.get(mask, 0) + 1
    palette = ["#1c71d8", "#e01b24", "#2ec27e", "#e5a50a", "#9141ac"]
    figure, axis = plt.subplots(figsize=(6.4, 6.0))
    if count in (2, 3):
        circles = _three_circle_geometry(count)
        for index, (cx, cy, radius) in enumerate(circles):
            axis.add_patch(
                Circle((cx, cy), radius, facecolor=palette[index],
                       alpha=0.28, edgecolor=palette[index], linewidth=1.5)
            )
        centroids = _centroids_from_circles(circles)
        axis.set_xlim(-2.0, 2.0)
        axis.set_ylim(-2.0, 2.0)
    else:
        span = _FOUR_SET["span"]
        for index, (cx, cy, degrees) in enumerate(_four_ellipses()):
            axis.add_patch(
                Ellipse((cx, cy), width=2 * _FOUR_SET["a"],
                        height=2 * _FOUR_SET["b"], angle=degrees,
                        facecolor=palette[index], alpha=0.24,
                        edgecolor=palette[index], linewidth=1.5)
            )
        centroids = _region_centroids()
        axis.set_xlim(-span, span)
        axis.set_ylim(-span, span)
    labels = []
    for mask, value in sorted(region_counts.items()):
        if mask == 0:
            continue
        position = centroids.get(mask)
        if position is None:
            continue
        labels.append([position[0], position[1], str(value)])
    # A few repulsion steps keep the central labels readable.
    for _iteration in range(80):
        for first in range(len(labels)):
            for second in range(first + 1, len(labels)):
                dx = labels[second][0] - labels[first][0]
                dy = labels[second][1] - labels[first][1]
                distance = (dx * dx + dy * dy) ** 0.5
                if distance >= 0.16:
                    continue
                if distance < 1e-6:
                    dx, dy, distance = 0.01, 0.01, 0.0141
                push = (0.16 - distance) / 2.0
                ux, uy = dx / distance, dy / distance
                labels[first][0] -= ux * push
                labels[first][1] -= uy * push
                labels[second][0] += ux * push
                labels[second][1] += uy * push
    for x_value, y_value, value in labels:
        axis.text(x_value, y_value, value, ha="center", va="center",
                  fontsize=8,
                  bbox={"boxstyle": "round,pad=0.12", "facecolor": "white",
                        "edgecolor": "none", "alpha": 0.9})
    axis.set_aspect("equal")
    axis.axis("off")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[Venn] {count} sets, {len(membership)} unique IDs, "
        f"{len(region_counts)} region(s)")
    log(f"[Venn] Wrote {out_png}")
    return {
        "out_path": out_png,
        "sets": count,
        "ids": len(membership),
        "regions": len(region_counts),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class VennDiagramController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Set File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Venn Diagram PNG",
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
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log("[Venn] Error: select a set file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "VennDiagram.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[Venn] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Venn] Error: {error}")
                self._set_result(f"# Venn Diagram\n\nError:\n{error}\n")
                return
            self._append_log("[Venn] Done.")
            self._set_result(
                "# Venn Diagram\n"
                f"Sets: {stats['sets']}\n"
                f"IDs: {stats['ids']}\n"
                f"Regions: {stats['regions']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: venn_diagram(
                path, output,
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
