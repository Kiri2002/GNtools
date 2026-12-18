# grouped_distribution.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Grouped Distribution Plot: bar/box/violin/swarm plot of grouped replicate
# values, a matplotlib implementation of TBtools' grouped distribution tool.

import gzip
import math
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

PLOT_TYPES = ("Bar", "Box", "Violin", "Swarm")
ERROR_TYPES = ("Sem", "Sd")
ORDERS = ("Input", "Alphabetical")


def read_groups(path, has_header=False, order="Input"):
    groups = {}
    if path.endswith(".gz"):
        handle = gzip.open(path, "rt", encoding="utf-8", errors="replace")
    else:
        handle = open(path, "r", encoding="utf-8", errors="replace")
    with handle:
        first = True
        for line in handle:
            line = line.strip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            if has_header and first:
                first = False
                continue
            first = False
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            group = columns[0].strip()
            value_text = columns[1].strip()
            try:
                value = float(value_text)
            except ValueError:
                continue
            if not group:
                continue
            groups.setdefault(group, []).append(value)
    if not groups:
        raise ValueError("No valid data rows (need group<TAB>value).")
    for group, values in groups.items():
        if len(values) < 2:
            raise ValueError(
                f'Group "{group}" needs at least 2 replicates (n>=2).'
            )
    names = list(groups.keys())
    if order == "Alphabetical":
        names.sort()
    return [(name, groups[name]) for name in names]


def _mean(values):
    return sum(values) / float(len(values))


def _sd(values):
    mean = _mean(values)
    total = sum((value - mean) ** 2 for value in values)
    return math.sqrt(total / float(len(values) - 1))


def grouped_distribution(table_path, out_png, has_header=False,
                         order="Input", plot_type="Bar", error_type="Sem",
                         title="Grouped Distribution Plot", dpi=150,
                         log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(table_path):
        raise ValueError(f"Table not found: {table_path}")
    if order not in ORDERS:
        raise ValueError(f"Unknown group order: {order}")
    if plot_type not in PLOT_TYPES:
        raise ValueError(f"Unknown plot type: {plot_type}")
    if error_type not in ERROR_TYPES:
        raise ValueError(f"Unknown error type: {error_type}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    groups = read_groups(table_path, has_header=has_header, order=order)
    names = [name for name, _values in groups]
    values = [group for _name, group in groups]
    positions = list(range(len(names)))
    figure, axis = plt.subplots(figsize=(max(6.4, len(names) * 0.9), 5.2))
    if plot_type == "Bar":
        means = [_mean(group) for group in values]
        errors = []
        for group in values:
            if error_type == "Sd":
                errors.append(_sd(group))
            else:
                errors.append(_sd(group) / math.sqrt(len(group)))
        axis.bar(positions, means, yerr=errors, capsize=4,
                 color="#1c71d8", alpha=0.85, width=0.62,
                 error_kw={"elinewidth": 1.0, "ecolor": "#333333"})
        offsets = np.linspace(-0.18, 0.18, max(len(v) for v in values))
        for position, group in zip(positions, values):
            axis.scatter([position] * len(group), group, s=12,
                         color="#262626", alpha=0.5, zorder=3)
    elif plot_type == "Box":
        axis.boxplot(values, positions=positions, widths=0.55,
                     patch_artist=True,
                     boxprops={"facecolor": "#99c1f1"},
                     medianprops={"color": "#1a5fb4"},
                     flierprops={"markersize": 3})
    elif plot_type == "Violin":
        parts = axis.violinplot(values, positions=positions, widths=0.7,
                                showmeans=True, showextrema=True)
        for body in parts.get("bodies", []):
            body.set_facecolor("#99c1f1")
            body.set_alpha(0.85)
    else:
        rng = np.random.default_rng(7)
        for position, group in zip(positions, values):
            jitter = rng.uniform(-0.16, 0.16, size=len(group))
            axis.scatter([position] * len(group) + jitter, group, s=16,
                         color="#1c71d8", alpha=0.75)
        axis.set_xlim(-0.6, len(names) - 0.4)
    axis.set_xticks(positions)
    axis.set_xticklabels(names)
    axis.set_ylabel("Value")
    if title:
        axis.set_title(title)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GroupedDist] {len(names)} group(s), {plot_type} plot")
    log(f"[GroupedDist] Wrote {out_png}")
    return {
        "out_path": out_png,
        "groups": len(names),
        "plot_type": plot_type,
        "samples": sum(len(group) for group in values),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GroupedDistributionController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.header_check = self.builder.get_object("header_check")
        self.order_dropdown = self.builder.get_object("order_dropdown")
        self.type_dropdown = self.builder.get_object("type_dropdown")
        self.error_dropdown = self.builder.get_object("error_dropdown")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Grouped Data Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Distribution Plot PNG",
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
        table = self.input_entry.get_text().strip()
        if not table or not os.path.isfile(table):
            self._append_log("[GroupedDist] Error: select a data table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(table) or "."
            output = os.path.join(directory, "GroupedDistribution.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        orders = ORDERS
        plot_types = PLOT_TYPES
        error_types = ERROR_TYPES
        order = orders[min(max(self.order_dropdown.get_selected(), 0),
                           len(orders) - 1)]
        plot_type = plot_types[min(max(self.type_dropdown.get_selected(), 0),
                                   len(plot_types) - 1)]
        error_type = error_types[
            min(max(self.error_dropdown.get_selected(), 0),
                len(error_types) - 1)
        ]
        self._append_log(f"[GroupedDist] Plotting {table} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GroupedDist] Error: {error}")
                self._set_result(
                    f"# Grouped Distribution Plot\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GroupedDist] Done.")
            self._set_result(
                "# Grouped Distribution Plot\n"
                f"Groups: {stats['groups']}\n"
                f"Values: {stats['samples']}\n"
                f"Plot type: {stats['plot_type']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: grouped_distribution(
                table, output,
                has_header=self.header_check.get_active(),
                order=order, plot_type=plot_type, error_type=error_type,
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
