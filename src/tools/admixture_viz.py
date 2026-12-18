# admixture_viz.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Admixture Qmatrix Viz: stacked ancestry bars from ADMIXTURE .Q files.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

SORT_MODES = ["Qratio", "Lexical", "None"]


def _read_samples(path, count):
    if not path:
        return [f"Sample{i + 1}" for i in range(count)]
    if not os.path.isfile(path):
        raise ValueError(f"Sample ID file not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        names = [line.strip() for line in handle if line.strip()]
    if len(names) < count:
        names += [f"Sample{i + 1}" for i in range(len(names), count)]
    return names[:count]


def _read_groups(path):
    if not path:
        return {}
    if not os.path.isfile(path):
        raise ValueError(f"Group file not found: {path}")
    groups = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            columns = line.split("\t")
            if columns == [line]:
                columns = line.split()
            if len(columns) >= 2:
                groups[columns[0]] = columns[1]
    return groups


def read_q_matrix(path):
    if not os.path.isfile(path):
        raise ValueError(f"Q matrix not found: {path}")
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            values = []
            for token in line.split():
                try:
                    values.append(float(token))
                except ValueError:
                    values = []
                    break
            if values:
                rows.append(values)
    if not rows:
        raise ValueError("The Q matrix file has no numeric rows.")
    width = len(rows[0])
    for row in rows:
        if len(row) != width:
            raise ValueError("Q matrix rows have inconsistent column counts.")
    return rows


def admixture_viz(q_path, out_path, sample_id_file="", group_file="",
                  sort_mode="Qratio", bar_height=2.4, show_labels=True,
                  title="", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    rows = read_q_matrix(q_path)
    count = len(rows)
    samples = _read_samples(sample_id_file, count)
    groups = _read_groups(group_file)
    entries = [
        {"index": index, "values": rows[index],
         "max_index": rows[index].index(max(rows[index]))}
        for index in range(count)
    ]
    if sort_mode == "Lexical":
        entries.sort(key=lambda item: samples[item["index"]])
    elif sort_mode == "Qratio":
        clusters = [[] for _ in range(len(rows[0]))]
        for entry in entries:
            clusters[entry["max_index"]].append(entry)
        ordered = []
        for cluster in clusters:
            cluster.sort(key=lambda item: -item["values"][item["max_index"]])
            ordered.extend(cluster)
        entries = ordered
    if group_file:
        present = {}
        for entry in entries:
            group = groups.get(samples[entry["index"]], "")
            present.setdefault(group, []).append(entry)
        ordered = []
        for group, members in present.items():
            ordered.extend(members)
        entries = ordered

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    k = len(rows[0])
    height = max(1.6, bar_height + (1.4 if show_labels or group_file else 0.4))
    figure, axis = plt.subplots(figsize=(12.0, height))
    cmap = plt.get_cmap("tab20" if k <= 20 else "hsv")
    colors = [cmap(index % cmap.N) for index in range(k)]
    for position, entry in enumerate(entries):
        bottom = 0.0
        for column, value in enumerate(entry["values"]):
            axis.add_patch(Rectangle(
                (position, bottom), 1.0, value, facecolor=colors[column],
                edgecolor="none",
            ))
            bottom += value
    axis.set_xlim(0, len(entries))
    axis.set_ylim(0, 1.0)
    axis.set_yticks([])
    axis.set_xticks([])
    axis.text(-0.02 * len(entries), 0.5, f"K={k}", rotation=90,
              ha="right", va="center", fontsize=11, fontweight="bold")
    if show_labels and not group_file:
        for position, entry in enumerate(entries):
            axis.text(position + 0.5, 1.01, samples[entry["index"]],
                      rotation=90, ha="right", va="bottom", fontsize=6)
    if group_file:
        positions = {}
        for position, entry in enumerate(entries):
            group = groups.get(samples[entry["index"]], "")
            positions.setdefault(group, [position, position])
            positions[group][1] = position
        for group, (start, end) in positions.items():
            axis.plot([start, end + 1], [1.06, 1.06], color="#241f31",
                      linewidth=0.8, clip_on=False)
            axis.plot([start, start], [1.04, 1.08], color="#241f31",
                      linewidth=0.8, clip_on=False)
            axis.plot([end + 1, end + 1], [1.04, 1.08], color="#241f31",
                      linewidth=0.8, clip_on=False)
            axis.text((start + end + 1) / 2.0, 1.11, group, ha="center",
                      va="bottom", fontsize=7)
    axis.spines[["top", "right", "left"]].set_visible(False)
    axis.spines["bottom"].set_visible(False)
    if title:
        axis.set_title(title)
    handles = [
        plt.Line2D([0], [0], marker="s", color="none",
                   markerfacecolor=colors[index], markersize=7,
                   label=f"K{index + 1}")
        for index in range(k)
    ]
    axis.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5),
                fontsize=7, frameon=False)
    figure.tight_layout()
    figure.savefig(out_path, dpi=150)
    plt.close(figure)
    log(f"[Admixture] {count} sample(s), K={k}")
    log(f"[Admixture] Wrote {out_path}")
    return {"out_path": out_path, "samples": count, "k": k}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class AdmixtureVizController(GxfPageController):
    def setup(self):
        for name in ("q", "samples", "groups", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.sort_combo = self.builder.get_object("sort_combo")
        self.height_spin = self.builder.get_object("height_spin")
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.q_btn, self.q_entry, self.window,
                          mode="open", title="Select Q Matrix")
        bind_file_chooser(self.samples_btn, self.samples_entry, self.window,
                          mode="open", title="Select Sample IDs")
        bind_file_chooser(self.groups_btn, self.groups_entry, self.window,
                          mode="open", title="Select Group Map")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Figure")
        for name in SORT_MODES:
            self.sort_combo.append_text(name)
        self.sort_combo.set_active(0)
        for name in ("q", "samples", "groups", "output"):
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
        q_path = self.q_entry.get_text().strip()
        if not q_path or not os.path.isfile(q_path):
            self._append_log("[Admixture] Error: select a Q matrix file.")
            return
        for label, entry in (("sample ID", self.samples_entry),
                             ("group", self.groups_entry)):
            path = entry.get_text().strip()
            if path and not os.path.isfile(path):
                self._append_log(
                    f"[Admixture] Error: {label} file not found."
                )
                return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(q_path) or "."
            output = os.path.join(directory, "AdmixtureQmatrix.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[Admixture] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Admixture] Error: {error}")
                self._set_result(
                    f"# Admixture Qmatrix Viz\n\nError:\n{error}\n"
                )
                return
            self._append_log("[Admixture] Done.")
            self._set_result(
                "# Admixture Qmatrix Viz\n"
                f"Samples: {stats['samples']}\n"
                f"K: {stats['k']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: admixture_viz(
                q_path, output,
                sample_id_file=self.samples_entry.get_text().strip(),
                group_file=self.groups_entry.get_text().strip(),
                sort_mode=self.sort_combo.get_active_text() or "Qratio",
                bar_height=self.height_spin.get_value(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
