# basic_circos.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Basic Circos: circular chromosome ideogram with features and linking curves,
# a matplotlib implementation of TBtools' "Basic Circos".

import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _read_chromosomes(path):
    chromosomes = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            try:
                if len(columns) >= 3:
                    length = int(float(columns[2]))
                else:
                    length = int(float(columns[1]))
            except ValueError:
                continue
            if length <= 0:
                continue
            chromosomes.append((columns[0], length))
    if not chromosomes:
        raise ValueError(
            "No chromosome lengths found (need chromosome<TAB>length)."
        )
    return chromosomes


def _read_regions(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    regions = []
    if not path:
        return regions
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) < 3:
                continue
            try:
                regions.append((columns[0], int(float(columns[1])),
                                int(float(columns[2]))))
            except ValueError:
                log(f"[BasicCircos] Skip malformed feature line: {line[:50]}")
    return regions


def _read_links(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    links = []
    if not path:
        return links
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.split("\t")
            if len(columns) < 6:
                continue
            try:
                links.append((
                    columns[0], int(float(columns[1])),
                    int(float(columns[2])), columns[3],
                    int(float(columns[4])), int(float(columns[5])),
                ))
            except ValueError:
                log(f"[BasicCircos] Skip malformed link line: {line[:50]}")
    return links


def basic_circos(chr_path, out_png, feature_path=None, link_path=None,
                 gap_degrees=2.0, title="Basic Circos", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(chr_path):
        raise ValueError(f"Chromosome file not found: {chr_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Arc, Circle, Polygon

    chromosomes = _read_chromosomes(chr_path)
    lengths = dict(chromosomes)
    names = [name for name, _length in chromosomes]
    total = sum(length for _name, length in chromosomes)
    gap = math.radians(max(0.0, float(gap_degrees)))
    available = 2.0 * math.pi - gap * len(chromosomes)
    if available <= 0:
        raise ValueError("The gap is too large for the number of chromosomes.")
    angles = {}
    cursor = math.pi / 2
    for name, length in chromosomes:
        span = available * (length / total)
        angles[name] = (cursor, cursor + span)
        cursor += span + gap
    features = _read_regions(feature_path, log=log)
    links = _read_links(link_path, log=log)
    figure, axis = plt.subplots(figsize=(7.6, 7.6))
    outer = 1.0
    for name, length in chromosomes:
        start, end = angles[name]
        points = []
        steps = max(8, int((end - start) / 0.02))
        for index in range(steps + 1):
            angle = start + (end - start) * index / steps
            points.append((outer * math.cos(angle),
                           outer * math.sin(angle)))
        for index in range(steps, -1, -1):
            angle = start + (end - start) * index / steps
            points.append((0.93 * math.cos(angle),
                           0.93 * math.sin(angle)))
        axis.add_patch(Polygon(points, closed=True, facecolor="#deddda",
                               edgecolor="#77767b", linewidth=0.8))
        middle = (start + end) / 2.0
        axis.text(1.08 * math.cos(middle), 1.08 * math.sin(middle), name,
                  ha="center", va="center", fontsize=8, fontweight="bold")

    def position(chromosome, coordinate):
        start, end = angles[chromosome]
        length = lengths[chromosome]
        fraction = min(max(coordinate / length, 0.0), 1.0)
        return start + (end - start) * fraction

    for chromosome, start, end in features:
        if chromosome not in angles:
            continue
        for coordinate in (start, end):
            angle = position(chromosome, coordinate)
            axis.plot([0.93 * math.cos(angle), 1.0 * math.cos(angle)],
                      [0.93 * math.sin(angle), 1.0 * math.sin(angle)],
                      color="#1c71d8", linewidth=1.0)
    colors = ["#e01b24", "#1c71d8", "#2ec27e", "#e5a50a", "#9141ac",
              "#26a269"]
    for index, (chr1, start1, end1, chr2, start2, end2) in enumerate(links):
        if chr1 not in angles or chr2 not in angles:
            continue
        a1 = position(chr1, (start1 + end1) / 2.0)
        a2 = position(chr2, (start2 + end2) / 2.0)
        p1 = (0.94 * math.cos(a1), 0.94 * math.sin(a1))
        p2 = (0.94 * math.cos(a2), 0.94 * math.sin(a2))
        control = (0.08 * math.cos((a1 + a2) / 2.0),
                   0.08 * math.sin((a1 + a2) / 2.0))
        curve_x = []
        curve_y = []
        steps = 60
        for step in range(steps + 1):
            t = step / steps
            x = ((1 - t) ** 2 * p1[0] + 2 * (1 - t) * t * control[0]
                 + t ** 2 * p2[0])
            y = ((1 - t) ** 2 * p1[1] + 2 * (1 - t) * t * control[1]
                 + t ** 2 * p2[1])
            curve_x.append(x)
            curve_y.append(y)
        axis.plot(curve_x, curve_y, color=colors[index % len(colors)],
                  alpha=0.55, linewidth=1.2)
    axis.add_patch(Circle((0, 0), 1.0, facecolor="none",
                          edgecolor="none"))
    axis.set_xlim(-1.25, 1.25)
    axis.set_ylim(-1.25, 1.25)
    axis.set_aspect("equal")
    axis.axis("off")
    if title:
        axis.set_title(title, pad=12)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi, bbox_inches="tight")
    plt.close(figure)
    log(f"[BasicCircos] {len(chromosomes)} chromosome(s), "
        f"{len(features)} feature(s), {len(links)} link(s)")
    log(f"[BasicCircos] Wrote {out_png}")
    return {
        "out_path": out_png,
        "chromosomes": len(chromosomes),
        "features": len(features),
        "links": len(links),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class BasicCircosController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.feature_entry = self.builder.get_object("feature_entry")
        self.feature_btn = self.builder.get_object("feature_btn")
        self.link_entry = self.builder.get_object("link_entry")
        self.link_btn = self.builder.get_object("link_btn")
        self.gap_spin = self.builder.get_object("gap_spin")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Chromosome Length Table",
        )
        bind_file_chooser(
            self.feature_btn, self.feature_entry, self.window,
            mode="open", title="Select Feature Table",
        )
        bind_file_chooser(
            self.link_btn, self.link_entry, self.window,
            mode="open", title="Select Link Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Circos Plot PNG",
        )
        for entry in (self.input_entry, self.feature_entry,
                      self.link_entry, self.output_entry):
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
        chromosomes = self.input_entry.get_text().strip()
        if not chromosomes or not os.path.isfile(chromosomes):
            self._append_log(
                "[BasicCircos] Error: select a chromosome length table."
            )
            return
        features = self.feature_entry.get_text().strip() or None
        links = self.link_entry.get_text().strip() or None
        if features and not os.path.isfile(features):
            self._append_log(
                "[BasicCircos] Error: feature table not found."
            )
            return
        if links and not os.path.isfile(links):
            self._append_log("[BasicCircos] Error: link table not found.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(chromosomes) or "."
            output = os.path.join(directory, "BasicCircos.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[BasicCircos] Drawing {chromosomes} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BasicCircos] Error: {error}")
                self._set_result(f"# Basic Circos\n\nError:\n{error}\n")
                return
            self._append_log("[BasicCircos] Done.")
            self._set_result(
                "# Basic Circos\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Features: {stats['features']}\n"
                f"Links: {stats['links']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: basic_circos(
                chromosomes, output,
                feature_path=features, link_path=links,
                gap_degrees=self.gap_spin.get_value(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
