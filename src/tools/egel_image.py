# egel_image.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# e-GelImage: simulate an agarose gel from fragment sizes, one lane per line.

import math
import os
import random
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def fragment_position(size, max_position):
    position = math.floor(-450.0 * (math.log(size) / math.log(10.0)) + 1900.0)
    if position < 50.0:
        position = 50.0
    return position


def parse_lanes(text):
    lanes = []
    for line in (text or "").splitlines():
        line = line.strip()
        if not line:
            continue
        parts = [part for part in line.replace("\t", ",").split(",") if
                 part.strip()]
        sizes = []
        for part in parts:
            try:
                value = float(part.strip())
            except ValueError:
                continue
            if value > 0:
                sizes.append(value)
        if sizes:
            lanes.append(sizes)
    if not lanes:
        raise ValueError("Provide at least one lane of fragment sizes.")
    return lanes


def egel_image(lane_text, out_png, lane_labels="", limit="Auto",
               show_size=True, dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    lanes = parse_lanes(lane_text)
    labels = [line.strip() for line in (lane_labels or "").splitlines()]
    if limit and limit.strip() != "Auto":
        try:
            limited = float(limit)
        except ValueError:
            raise ValueError("The size limit must be a number or Auto.") \
                from None
        if limited <= 0:
            raise ValueError("The size limit must be greater than zero.")
    else:
        limited = min(size for lane in lanes for size in lane)
    max_position = fragment_position(limited, limited) + 100.0

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse, Rectangle

    count = len(lanes)
    figure_width = max(1.6, 1.1 * count + 0.8)
    figure, axis = plt.subplots(figsize=(figure_width, 6.4))
    panel_width = count + (1.45 if show_size else 0.1)
    axis.add_patch(Rectangle((0, 0), panel_width, max_position,
                             facecolor="#232323", edgecolor="none",
                             zorder=1))
    rng = random.Random(42)
    label_points = []
    for lane_index, sizes in enumerate(lanes):
        for size in sizes:
            y = fragment_position(size, max_position)
            brightness = 180 + 75 * rng.random()
            grey = brightness / 255.0
            axis.add_patch(Ellipse(
                (lane_index + 0.5, y), 0.62, max_position * 0.012,
                facecolor=(grey, grey, grey), edgecolor="none", zorder=2,
            ))
            if show_size:
                label_points.append([lane_index + 0.88, y, f"{size:g}"])
    if show_size and label_points:
        minimum_gap = max_position * 0.035
        label_points.sort(key=lambda item: item[1])
        for index in range(1, len(label_points)):
            previous = label_points[index - 1]
            current = label_points[index]
            if abs(current[0] - previous[0]) < 0.01 and \
                    current[1] - previous[1] < minimum_gap:
                current[1] = previous[1] + minimum_gap
        for x, y, text in label_points:
            axis.text(x, y, text, color="white", fontsize=6,
                      va="center", ha="left", zorder=3)
    for index in range(count):
        label = labels[index] if index < len(labels) else ""
        if label:
            axis.text(index + 0.5, -max_position * 0.02, label,
                      rotation=-45, ha="right", va="top", fontsize=8)
    axis.set_xlim(-0.1, panel_width)
    axis.set_ylim(-max_position * 0.16, max_position + max_position * 0.03)
    axis.set_xticks([])
    axis.set_yticks([])
    for spine in axis.spines.values():
        spine.set_visible(False)
    axis.set_title("e-GelImage")
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[eGel] {count} lane(s), {sum(len(l) for l in lanes)} band(s)")
    log(f"[eGel] Wrote {out_png}")
    return {"out_path": out_png, "lanes": count,
            "bands": sum(len(lane) for lane in lanes)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

DEFAULT_LANES = (
    "2000,1500,1000,750,500,250,100\n"
    "798\n"
    "1233,228\n"
    "1688,1598\n"
)


class EGelImageController(GxfPageController):
    def setup(self):
        self.lanes_textview = self.builder.get_object("lanes_textview")
        self.labels_textview = self.builder.get_object("labels_textview")
        self.limit_entry = self.builder.get_object("limit_entry")
        self.show_check = self.builder.get_object("show_check")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        buffer = self.lanes_textview.get_buffer()
        buffer.set_text(DEFAULT_LANES)
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Gel Image")
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_drop, self.output_entry)
        self.output_entry.add_controller(target)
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

    def _text(self, view):
        buffer = view.get_buffer()
        return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)

    def _on_run_clicked(self, _button):
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or "."
            output = os.path.join(directory, "eGelImage.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        lane_text = self._text(self.lanes_textview)
        try:
            lanes = parse_lanes(lane_text)
        except ValueError as error:
            self._append_log(f"[eGel] Error: {error}")
            return
        labels = self._text(self.labels_textview)
        provided = [line for line in labels.splitlines() if line.strip()]
        if not provided:
            labels = "\n".join(f"Lane_{index + 1}"
                               for index in range(len(lanes)))
        self._append_log("[eGel] Drawing gel ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[eGel] Error: {error}")
                self._set_result(f"# e-GelImage\n\nError:\n{error}\n")
                return
            self._append_log("[eGel] Done.")
            self._set_result(
                "# e-GelImage\n"
                f"Lanes: {stats['lanes']}\n"
                f"Bands: {stats['bands']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: egel_image(
                lane_text, output, lane_labels=labels,
                limit=self.limit_entry.get_text().strip() or "Auto",
                show_size=self.show_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
