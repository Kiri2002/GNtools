# upset_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# UpSet Plot: intersection sizes of any number of ID sets, drawn as a bar
# chart plus a dot matrix with matplotlib.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

_SECTION_PREFIX = ("#", ">")


def read_sets(path, log=None):
    """Reads '#SetName' sections; every following non-empty line is an ID."""
    if log is None:
        log = lambda message: None  # noqa: E731
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = [line.rstrip("\n").strip() for line in handle]
    sets = {}
    order = []
    current = None
    for line in lines:
        if not line:
            continue
        if line.startswith(_SECTION_PREFIX):
            current = line.lstrip("#>").strip()
            if not current:
                continue
            if current in sets:
                log(f"[UpSet] Duplicate set name {current!r} merged.")
            else:
                sets[current] = set()
                order.append(current)
            continue
        if current is None:
            raise ValueError(
                "The first line must start with '#' followed by a set name."
            )
        sets[current].add(line)
    if not order:
        raise ValueError("No set sections found (expected '#SetName' lines).")
    return [(name, sets[name]) for name in order]


def upset_plot(input_path, out_png, min_sets=1, max_intersections=20,
               dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(input_path):
        raise ValueError(f"Input file not found: {input_path}")
    try:
        min_sets = int(min_sets)
        max_intersections = int(max_intersections)
    except (TypeError, ValueError):
        raise ValueError("Min sets and max intersections must be integers.") \
            from None
    if min_sets < 1:
        raise ValueError("Min overlap set size must be at least 1.")
    if max_intersections < 1:
        raise ValueError("Max intersections must be at least 1.")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    named_sets = read_sets(input_path, log=log)
    if len(named_sets) < 2:
        raise ValueError("An UpSet plot needs at least two sets.")
    names = [name for name, _members in named_sets]
    membership = {}
    for index, (_name, members) in enumerate(named_sets):
        for identifier in members:
            membership.setdefault(identifier, set()).add(index)
    combinations = {}
    for identifier, mask in membership.items():
        key = tuple(sorted(mask))
        combinations[key] = combinations.get(key, 0) + 1
    filtered = [
        (key, count) for key, count in combinations.items()
        if len(key) >= min_sets
    ]
    if not filtered:
        raise ValueError("No intersection matches the minimum set size.")
    filtered.sort(key=lambda item: (-item[1], item[0]))
    selected = filtered[:max_intersections]
    if not selected:
        raise ValueError("No intersection to plot.")

    positions = list(range(len(selected)))
    counts = [count for _key, count in selected]
    figure = plt.figure(figsize=(max(7.0, len(selected) * 0.42), 6.0),
                        constrained_layout=True)
    grid = figure.add_gridspec(2, 1, height_ratios=[2.4, 1.0], hspace=0.05)
    bars = figure.add_subplot(grid[0])
    bars.bar(positions, counts, color="#1c71d8", width=0.62)
    for position, count in zip(positions, counts):
        bars.text(position, count, str(count), ha="center", va="bottom",
                  fontsize=7)
    bars.set_xlim(-0.7, len(selected) - 0.3)
    bars.set_ylabel("Intersection size")
    bars.set_title("UpSet Plot")
    bars.set_xticks([])
    bars.spines["top"].set_visible(False)
    bars.spines["right"].set_visible(False)

    matrix = figure.add_subplot(grid[1], sharex=bars)
    matrix.set_ylim(-0.7, len(names) - 0.3)
    matrix.invert_yaxis()
    matrix.set_yticks(range(len(names)))
    matrix.set_yticklabels(
        [f"{name} ({len(members)})" for name, members in named_sets],
        fontsize=8,
    )
    matrix.tick_params(axis="x", bottom=False, labelbottom=False)
    for row in range(len(names)):
        matrix.axhline(row, color="#deddda", linewidth=0.6, zorder=1)
    for position, (key, _count) in zip(positions, selected):
        members = set(key)
        for row in range(len(names)):
            filled = row in members
            matrix.scatter(position, row, s=34 if filled else 14,
                           color="#1c71d8" if filled else "#c0bfbc",
                           zorder=3, edgecolors="none")
        rows = sorted(members)
        for lower, upper in zip(rows, rows[1:]):
            matrix.add_line(Line2D([position, position], [lower, upper],
                                   color="#1c71d8", linewidth=1.4,
                                   zorder=2))
    matrix.set_xlim(-0.7, len(selected) - 0.3)
    for side in ("top", "right", "bottom"):
        matrix.spines[side].set_visible(False)
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[UpSet] {len(named_sets)} sets, {len(combinations)} combinations, "
        f"{len(selected)} shown")
    log(f"[UpSet] Wrote {out_png}")
    return {
        "out_path": out_png,
        "sets": len(named_sets),
        "combinations": len(combinations),
        "shown": len(selected),
        "ids": len(membership),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class UpSetPlotController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.min_spin = self.builder.get_object("min_spin")
        self.max_spin = self.builder.get_object("max_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Set File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save UpSet Plot PNG",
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
            self._append_log("[UpSet] Error: select a set file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "UpSetPlot.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[UpSet] Plotting {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[UpSet] Error: {error}")
                self._set_result(f"# UpSet Plot\n\nError:\n{error}\n")
                return
            self._append_log("[UpSet] Done.")
            self._set_result(
                "# UpSet Plot\n"
                f"Sets: {stats['sets']}\n"
                f"IDs: {stats['ids']}\n"
                f"Combinations: {stats['combinations']}\n"
                f"Shown: {stats['shown']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: upset_plot(
                path, output,
                min_sets=int(self.min_spin.get_value()),
                max_intersections=int(self.max_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
