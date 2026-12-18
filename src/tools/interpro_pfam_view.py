# interpro_pfam_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Visualize Pfam Result (from InterPro Web): draw InterProScan TSV domain
# hits as sequence tracks.

import colorsys
import os
import re
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_interpro(path, retained=None, keep_all=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"InterProScan TSV not found: {path}")
    retained = set(retained or [])
    order = []
    sequences = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 8:
                continue
            identifier = columns[0]
            try:
                length = int(columns[2])
                start = int(columns[6])
                end = int(columns[7])
            except ValueError:
                continue
            label = columns[5] if len(columns) > 5 and columns[5] else (
                columns[11] if len(columns) > 11 else "domain"
            )
            if retained and label not in retained:
                continue
            if identifier not in sequences:
                sequences[identifier] = {"length": length, "domains": []}
                order.append(identifier)
            sequences[identifier]["domains"].append((start, end, label))
    if not sequences and not keep_all:
        raise ValueError("The InterProScan file has no usable hits.")
    if not keep_all:
        order = [name for name in order if sequences[name]["domains"]]
    log(f"[PfamView] {len(order)} sequence track(s), "
        f"{sum(len(sequences[name]['domains']) for name in order)} hit(s)")
    return order, sequences


def _palette(labels):
    palette = {}
    for index, label in enumerate(sorted(labels)):
        hue = (index * 0.618033988749895) % 1.0
        red, green, blue = colorsys.hsv_to_rgb(hue, 0.62, 0.85)
        palette[label] = (red, green, blue)
    return palette


def interpro_pfam_view(tsv_path, out_png, retained=None, keep_all=True,
                       max_sequences=100, shape="RoundRect",
                       title="Pfam Result (InterPro Web)", dpi=150,
                       log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    order, sequences = read_interpro(
        tsv_path, retained=retained, keep_all=keep_all, log=log
    )
    names = order[:max_sequences]
    if not names:
        raise ValueError("No sequences to draw.")
    labels = {label for name in names
              for _start, _end, label in sequences[name]["domains"]}
    palette = _palette(labels)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, Rectangle

    max_length = max(sequences[name]["length"] for name in names) or 1
    height = max(2.5, 0.32 * len(names) + 1.4)
    figure, axis = plt.subplots(figsize=(10.0, height))
    for row, name in enumerate(names):
        y = len(names) - row
        info = sequences[name]
        axis.plot([0, info["length"]], [y, y], color="#9a9996",
                  linewidth=1.2, zorder=1)
        axis.text(-max_length * 0.01, y, name, ha="right", va="center",
                  fontsize=7)
        for start, end, label in info["domains"]:
            color = palette[label]
            box = 0.44
            if shape == "RoundRect":
                patch = FancyBboxPatch(
                    (start, y - box / 2.0), max(end - start, 1), box,
                    boxstyle="round,pad=0,rounding_size="
                             f"{min(box / 2.0, max(end - start, 1) / 2.0)}",
                    linewidth=0.4, edgecolor="#241f31", facecolor=color,
                    zorder=2,
                )
            else:
                patch = Rectangle(
                    (start, y - box / 2.0), max(end - start, 1), box,
                    linewidth=0.4, edgecolor="#241f31", facecolor=color,
                    zorder=2,
                )
            axis.add_patch(patch)
    axis.set_xlim(-max_length * 0.12, max_length * 1.02)
    axis.set_ylim(0.4, len(names) + 0.6)
    axis.set_yticks([])
    axis.set_xlabel("Sequence position (aa)")
    if title:
        axis.set_title(title)
    handles = [
        plt.Line2D([0], [0], marker="s", color="none",
                   markerfacecolor=palette[label], markeredgecolor="#241f31",
                   markersize=7, label=label)
        for label in sorted(labels)
    ]
    if handles:
        axis.legend(handles=handles, loc="lower right", fontsize=6,
                    frameon=False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    hits = sum(len(sequences[name]["domains"]) for name in names)
    log(f"[PfamView] Wrote {out_png}")
    return {"out_path": out_png, "sequences": len(names), "domains": hits}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class InterProPfamViewController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.domain_entry = self.builder.get_object("domain_entry")
        self.max_spin = self.builder.get_object("max_spin")
        self.shape_combo = self.builder.get_object("shape_combo")
        self.keep_check = self.builder.get_object("keep_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.input_btn, self.input_entry, self.window,
                          mode="open", title="Select InterProScan TSV")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Figure")
        for name in ("RoundRect", "Rect"):
            self.shape_combo.append_text(name)
        self.shape_combo.set_active(0)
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
            self._append_log("[PfamView] Error: select the TSV file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "InterProPfamPattern.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        retained_text = self.domain_entry.get_text().strip()
        retained = [item.strip() for item in
                    re.split(r"[,;\s]+", retained_text) if item.strip()]
        self._append_log("[PfamView] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PfamView] Error: {error}")
                self._set_result(
                    "# Visualize Pfam Result (from InterPro Web)\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[PfamView] Done.")
            self._set_result(
                "# Visualize Pfam Result (from InterPro Web)\n"
                f"Sequences: {stats['sequences']}\n"
                f"Domains: {stats['domains']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: interpro_pfam_view(
                path, output, retained=retained,
                keep_all=self.keep_check.get_active(),
                max_sequences=int(self.max_spin.get_value()),
                shape=self.shape_combo.get_active_text() or "RoundRect",
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
