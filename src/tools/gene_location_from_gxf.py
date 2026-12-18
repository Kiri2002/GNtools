# gene_location_from_gxf.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Gene Location Visualize from GTF/GFF: chromosome bars with gene or mRNA
# positions read from a GFF3/GTF annotation file.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

FEATURE_MODES = ("Gene", "mRNA", "Both")


def _record_id(record):
    for key in ("ID", "Name", "gene_id", "transcript_id", "Parent"):
        values = record.attributes.get(key)
        if values:
            return values[0]
    return f"{record.chr}:{record.start}-{record.end}"


def read_features(path, feature_mode="Gene", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    from gntools.tools.gxf_io import iter_gxf

    wanted = {"Gene": {"gene"}, "mRNA": {"mrna"},
              "Both": {"gene", "mrna"}}[feature_mode]
    features = []
    for record in iter_gxf(path):
        if record.feature.lower() not in wanted:
            continue
        try:
            start = int(float(record.start))
            end = int(float(record.end))
        except ValueError:
            continue
        features.append({
            "chromosome": record.chr,
            "start": start,
            "end": end,
            "id": _record_id(record),
            "feature": record.feature,
        })
    if not features:
        raise ValueError(
            f"No {feature_mode.lower()} features found in the annotation."
        )
    return features


def gene_location_from_gxf(gxf_path, out_png, feature_mode="Gene",
                           show_labels=True, title="Gene Location",
                           dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(gxf_path):
        raise ValueError(f"Annotation not found: {gxf_path}")
    if feature_mode not in FEATURE_MODES:
        raise ValueError(f"Unknown feature mode: {feature_mode}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    features = read_features(gxf_path, feature_mode=feature_mode, log=log)
    chromosomes = []
    lengths = {}
    for feature in features:
        name = feature["chromosome"]
        if name not in lengths:
            chromosomes.append(name)
            lengths[name] = 0
        lengths[name] = max(lengths[name], feature["end"])
    row_height = 0.8
    figure_height = max(2.4, len(chromosomes) * row_height + 1.4)
    figure, axis = plt.subplots(figsize=(10.0, figure_height))
    colors = {"gene": "#1c71d8", "mrna": "#e01b24"}
    for row, name in enumerate(chromosomes):
        y = len(chromosomes) - row - 1
        length = max(lengths[name], 1)
        axis.add_patch(Rectangle((0, y - 0.16), length, 0.32,
                                 facecolor="#deddda",
                                 edgecolor="#77767b", linewidth=0.8))
        for feature in features:
            if feature["chromosome"] != name:
                continue
            colour = colors.get(feature["feature"].lower(), "#1c71d8")
            axis.add_patch(
                Rectangle((feature["start"], y - 0.22),
                          max(feature["end"] - feature["start"], 1),
                          0.44, facecolor=colour, edgecolor="none",
                          alpha=0.85)
            )
            if show_labels:
                axis.text(feature["start"], y + 0.3, feature["id"],
                          rotation=45, ha="left", va="bottom", fontsize=6,
                          color=colour, clip_on=False)
        axis.text(-length * 0.01, y, name, ha="right", va="center",
                  fontsize=9)
    axis.set_xlim(0, max(lengths.values()) * 1.02)
    axis.set_ylim(-0.7, len(chromosomes) - 0.2)
    axis.set_yticks([])
    axis.set_xlabel("Position (bp)")
    if title:
        axis.set_title(title)
    for side in ("top", "right", "left"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GeneLocationGXF] {len(features)} feature(s) on "
        f"{len(chromosomes)} chromosome(s)")
    log(f"[GeneLocationGXF] Wrote {out_png}")
    return {
        "out_path": out_png,
        "features": len(features),
        "chromosomes": len(chromosomes),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GeneLocationGxfController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.feature_dropdown = self.builder.get_object("feature_dropdown")
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select GTF/GFF Annotation",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Gene Location PNG",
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
            self._append_log(
                "[GeneLocationGXF] Error: select a GTF/GFF file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "GeneLocationGXF.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        chosen = self.feature_dropdown.get_selected()
        feature_mode = FEATURE_MODES[chosen] if 0 <= chosen < 3 else "Gene"
        self._append_log(f"[GeneLocationGXF] Reading {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GeneLocationGXF] Error: {error}")
                self._set_result(
                    "# Gene Location Visualize from GTF/GFF\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[GeneLocationGXF] Done.")
            self._set_result(
                "# Gene Location Visualize from GTF/GFF\n"
                f"Features: {stats['features']}\n"
                f"Chromosomes: {stats['chromosomes']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gene_location_from_gxf(
                path, output, feature_mode=feature_mode,
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
