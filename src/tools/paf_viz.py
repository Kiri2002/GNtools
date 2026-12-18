# paf_viz.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# PAF Viz: dot-plot style alignment overview of a PAF file, with query and
# target chromosomes laid out by cumulative length.

import colorsys
import functools
import os
import random
import re
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

_VERSION_PATTERN = re.compile(r"^(\D+)([.\d]+)$")


def _version_compare(first, second):
    one = _VERSION_PATTERN.match(first)
    two = _VERSION_PATTERN.match(second)
    if one and two:
        if one.group(1) != two.group(1):
            return -1 if one.group(1) < two.group(1) else 1
        value_one = float(one.group(2))
        value_two = float(two.group(2))
        if value_one != value_two:
            return -1 if value_one < value_two else 1
        return 0
    return -1 if first < second else (1 if first > second else 0)


def _palette(count, seed=None):
    generator = random.Random(seed) if seed is not None and seed >= 0 else None
    colors = []
    for index in range(max(count, 1)):
        if generator is not None:
            hue = generator.random()
            saturation = 0.55 + generator.random() * 0.3
            value = 0.65 + generator.random() * 0.3
        else:
            hue = (index * 0.618033988749895) % 1.0
            saturation = 0.62
            value = 0.82
        red, green, blue = colorsys.hsv_to_rgb(hue, saturation, value)
        colors.append((red, green, blue))
    return colors


def read_paf(path, min_alignment=0, switch=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    records = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            columns = line.split("\t", 12)
            if len(columns) < 12:
                continue
            try:
                record = {
                    "query": columns[0], "query_length": int(columns[1]),
                    "query_start": int(columns[2]),
                    "query_end": int(columns[3]),
                    "strand": columns[4][:1],
                    "target": columns[5], "target_length": int(columns[6]),
                    "target_start": int(columns[7]),
                    "target_end": int(columns[8]),
                    "matches": int(columns[9]), "alignment": int(columns[10]),
                    "mapq": int(columns[11]),
                }
            except ValueError:
                continue
            if min_alignment > 0 and record["alignment"] < min_alignment:
                continue
            if switch:
                record = {
                    "query": record["target"],
                    "query_length": record["target_length"],
                    "query_start": record["target_start"],
                    "query_end": record["target_end"],
                    "target": record["query"],
                    "target_length": record["query_length"],
                    "target_start": record["query_start"],
                    "target_end": record["query_end"],
                    "strand": record["strand"],
                    "matches": record["matches"],
                    "alignment": record["alignment"],
                    "mapq": record["mapq"],
                }
            records.append(record)
    if not records:
        raise ValueError("No usable PAF records were found.")
    log(f"[PafViz] {len(records)} alignment(s)")
    return records


def paf_viz(paf_path, out_png, min_alignment=0, graph_size=1200,
            color_mode="Target", switch=False, reverse_color=True,
            sort_mode="NameVersion", color_seed=-1, title="PAF Viz",
            dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(paf_path):
        raise ValueError(f"PAF file not found: {paf_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    records = read_paf(paf_path, min_alignment, switch, log=log)
    query_lengths = {}
    target_lengths = {}
    for record in records:
        query_lengths.setdefault(record["query"], record["query_length"])
        target_lengths.setdefault(record["target"], record["target_length"])

    def ordered(lengths):
        items = list(lengths.items())
        if sort_mode == "Length":
            items.sort(key=lambda item: (-item[1], item[0]))
        else:
            items.sort(key=functools.cmp_to_key(
                lambda first, second: _version_compare(
                    first[0], second[0]
                )
            ))
        return items

    query_order = ordered(query_lengths)
    target_order = ordered(target_lengths)
    query_offsets = {}
    offset = 0
    for name, length in query_order:
        query_offsets[name] = offset
        offset += length + 1
    query_total = offset
    target_offsets = {}
    offset = 0
    for name, length in target_order:
        target_offsets[name] = offset
        offset += length + 1
    target_total = offset
    colors = {}
    if color_mode in ("Target", "Query"):
        order = target_order if color_mode == "Target" else query_order
        palette = _palette(len(order), color_seed)
        for (name, _length), color in zip(order, palette):
            colors[name] = color
    side = max(6.0, min(18.0, graph_size / 150.0))
    figure, axis = plt.subplots(figsize=(side, side))
    for name, length in query_order:
        axis.add_patch(Rectangle(
            (query_offsets[name], -target_total * 0.01),
            length, target_total * 0.01, facecolor="#deddda",
            edgecolor="none"))
        axis.text(query_offsets[name] + length / 2.0,
                  -target_total * 0.02, name, rotation=90, ha="center",
                  va="top", fontsize=6)
    for name, length in target_order:
        axis.add_patch(Rectangle(
            (-query_total * 0.01, target_offsets[name]),
            query_total * 0.01, length, facecolor="#deddda",
            edgecolor="none"))
        axis.text(-query_total * 0.02,
                  target_offsets[name] + length / 2.0, name, ha="right",
                  va="center", fontsize=6)
    for record in records:
        x1 = query_offsets[record["query"]] + record["query_start"]
        x2 = query_offsets[record["query"]] + record["query_end"]
        y1 = target_offsets[record["target"]] + record["target_start"]
        y2 = target_offsets[record["target"]] + record["target_end"]
        if reverse_color and record["strand"] == "-":
            color = "#c01c28"
        elif color_mode == "Target":
            color = colors.get(record["target"], "#5e5c64")
        elif color_mode == "Query":
            color = colors.get(record["query"], "#5e5c64")
        else:
            color = "#5e5c64"
        axis.plot([x1, x2], [y1, y2], color=color, linewidth=1.0,
                  alpha=0.75)
    axis.set_xlim(-query_total * 0.05, query_total * 1.01)
    axis.set_ylim(-target_total * 0.05, target_total * 1.01)
    axis.set_xlabel("Query")
    axis.set_ylabel("Target")
    axis.set_xticks([])
    axis.set_yticks([])
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[PafViz] {len(query_order)} query / {len(target_order)} target "
        "chromosome(s)")
    log(f"[PafViz] Wrote {out_png}")
    return {
        "out_path": out_png,
        "records": len(records),
        "queries": len(query_order),
        "targets": len(target_order),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class PafVizController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.min_spin = self.builder.get_object("min_spin")
        self.size_spin = self.builder.get_object("size_spin")
        self.seed_spin = self.builder.get_object("seed_spin")
        self.color_combo = self.builder.get_object("color_combo")
        self.sort_combo = self.builder.get_object("sort_combo")
        self.switch_check = self.builder.get_object("switch_check")
        self.reverse_check = self.builder.get_object("reverse_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select PAF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save PAF Figure",
        )
        for name in ("Target", "Query", "None"):
            self.color_combo.append_text(name)
        self.color_combo.set_active(0)
        for name in ("NameVersion", "Length"):
            self.sort_combo.append_text(name)
        self.sort_combo.set_active(0)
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
            self._append_log("[PafViz] Error: select a PAF file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "PAFViz.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[PafViz] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PafViz] Error: {error}")
                self._set_result(
                    f"# PAF Viz\n\nError:\n{error}\n"
                )
                return
            self._append_log("[PafViz] Done.")
            self._set_result(
                "# PAF Viz\n"
                f"Alignments: {stats['records']}\n"
                f"Query chromosomes: {stats['queries']}\n"
                f"Target chromosomes: {stats['targets']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: paf_viz(
                path, output,
                min_alignment=int(self.min_spin.get_value()),
                graph_size=int(self.size_spin.get_value()),
                color_mode=self.color_combo.get_active_text() or "Target",
                switch=self.switch_check.get_active(),
                reverse_color=self.reverse_check.get_active(),
                sort_mode=self.sort_combo.get_active_text() or "NameVersion",
                color_seed=int(self.seed_spin.get_value()),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
