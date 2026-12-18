# gfa_viz.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GFA Viz: static overview of a GFA assembly graph (segments and links).

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_gfa(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    segments = []
    lengths = {}
    links = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if fields[0] == "S" and len(fields) >= 3:
                name = fields[1]
                sequence = fields[2] if fields[2] != "*" else ""
                length = None
                for field in fields[3:]:
                    if field.startswith("LN:i:"):
                        try:
                            length = int(field[5:])
                        except ValueError:
                            length = None
                if length is None:
                    length = len(sequence)
                if name not in lengths:
                    segments.append(name)
                lengths[name] = length
            elif fields[0] == "L" and len(fields) >= 5:
                links.append((fields[1], fields[2], fields[3], fields[4]))
    if not segments:
        raise ValueError("No S (segment) lines were found in the GFA file.")
    log(f"[GfaViz] {len(segments)} segment(s), {len(links)} link(s)")
    return segments, lengths, links


def _order_segments(segments, links):
    adjacency = {name: [] for name in segments}
    for source, _source_orient, target, _target_orient in links:
        if source in adjacency and target in adjacency:
            adjacency[source].append(target)
            adjacency[target].append(source)
    seen = set()
    order = []
    for start in segments:
        if start in seen:
            continue
        queue = [start]
        while queue:
            current = queue.pop(0)
            if current in seen:
                continue
            seen.add(current)
            order.append(current)
            for neighbour in sorted(adjacency[current]):
                if neighbour not in seen:
                    queue.append(neighbour)
    return order


def gfa_viz(gfa_path, out_png, segments_per_row=8, title="GFA Viz",
            dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(gfa_path):
        raise ValueError(f"GFA file not found: {gfa_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, Polygon

    segments, lengths, links = read_gfa(gfa_path, log=log)
    order = _order_segments(segments, links)
    try:
        segments_per_row = max(1, int(segments_per_row))
    except (TypeError, ValueError):
        raise ValueError("Segments per row must be an integer.") from None
    positions = {}
    for index, name in enumerate(order):
        row = index // segments_per_row
        column = index % segments_per_row
        positions[name] = (column, -row)
    rows = (len(order) + segments_per_row - 1) // segments_per_row
    figure, axis = plt.subplots(
        figsize=(max(6.0, segments_per_row * 1.1 + 2.0), rows * 1.1 + 1.5)
    )
    for name, (x, y) in positions.items():
        length = lengths[name]
        axis.add_patch(Polygon(
            [(x - 0.34, y - 0.18), (x + 0.28, y - 0.18),
             (x + 0.34, y), (x + 0.28, y + 0.18),
             (x - 0.34, y + 0.18)], closed=True,
            facecolor="#1c71d8", edgecolor="#1a5fb4", linewidth=0.8))
        axis.text(x, y, name, ha="center", va="center", fontsize=6,
                  color="white")
        axis.text(x, y - 0.3, f"{length:,}", ha="center", va="top",
                  fontsize=5, color="#5e5c64")
    drawn = 0
    for source, source_orient, target, target_orient in links:
        if source not in positions or target not in positions:
            continue
        x1, y1 = positions[source]
        x2, y2 = positions[target]
        same_orientation = source_orient == target_orient
        color = "#26a269" if same_orientation else "#c01c28"
        arrow = FancyArrowPatch(
            (x1 + 0.36, y1), (x2 - 0.36, y2),
            connectionstyle="arc3,rad=0.25", arrowstyle="-|>",
            mutation_scale=8, color=color, linewidth=0.9,
            alpha=0.85, shrinkA=0, shrinkB=0,
        )
        axis.add_patch(arrow)
        drawn += 1
    axis.set_xlim(-1.0, segments_per_row)
    axis.set_ylim(-rows - 0.2, 0.6)
    axis.axis("off")
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GfaViz] {drawn} link(s) drawn")
    log(f"[GfaViz] Wrote {out_png}")
    return {
        "out_path": out_png,
        "segments": len(segments),
        "links": len(links),
        "rows": rows,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GfaVizController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.per_row_spin = self.builder.get_object("per_row_spin")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select GFA File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save GFA Figure",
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
            self._append_log("[GfaViz] Error: select a GFA file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "GFAViz.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[GfaViz] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GfaViz] Error: {error}")
                self._set_result(
                    f"# GFA Viz\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GfaViz] Done.")
            self._set_result(
                "# GFA Viz\n"
                f"Segments: {stats['segments']}\n"
                f"Links: {stats['links']}\n"
                f"Rows: {stats['rows']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gfa_viz(
                path, output,
                segments_per_row=int(self.per_row_spin.get_value()),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
