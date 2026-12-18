# motif_pattern.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Visualize Motif Pattern (from meme.xml/mast.xml): draw motif hits along
# sequences as a static matplotlib figure.

import os
import tempfile
import xml.etree.ElementTree as ET

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

PALETTE = [
    "#1c71d8", "#e01b24", "#2ec27e", "#e5a50a", "#9141ac", "#26a269",
    "#c061cb", "#f6d32d", "#ff7800", "#62a0ea", "#a51d2d", "#57e389",
    "#ed333b", "#5e5c64", "#986a44", "#3584e4", "#813d9c", "#33d17a",
    "#f66151", "#99c1f1", "#c64600", "#8ff0a4", "#cdab8f", "#f9f06b",
    "#3584e4", "#1a5fb4",
]


def parse_motif_hits(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    tree = ET.parse(path)
    root = tree.getroot()
    hits_by_sequence = []
    max_motif = 0
    if root.tag == "MAST":
        sequences = root.find("sequences")
        if sequences is None:
            raise ValueError("No <sequences> section in the MAST XML.")
        for sequence in sequences.findall("sequence"):
            name = sequence.get("name", "")
            try:
                length = int(sequence.get("length", "0"))
            except ValueError:
                length = 0
            hits = []
            for segment in sequence.findall("seg"):
                for hit in segment.findall("hit"):
                    try:
                        start = int(hit.get("pos"))
                        length_hit = len(hit.get("match", ""))
                        index = int(hit.get("idx"))
                    except (TypeError, ValueError):
                        continue
                    hits.append((start, length_hit, index, hit.get("rc")))
                    max_motif = max(max_motif, index)
            hits_by_sequence.append((name, length, hits))
    elif root.tag == "MEME":
        training = root.find("training_set")
        lengths = {}
        names = {}
        if training is not None:
            for sequence in training.findall("sequence"):
                name = sequence.get("name", "")
                try:
                    lengths[sequence.get("id")] = int(sequence.get("length"))
                except (TypeError, ValueError):
                    lengths[sequence.get("id")] = 0
                names[sequence.get("id")] = name
        widths = {}
        motifs = root.find("motifs")
        if motifs is not None:
            for motif in motifs:
                try:
                    widths[motif.get("id")] = int(motif.get("width"))
                except (TypeError, ValueError):
                    widths[motif.get("id")] = 0
        summary = root.find("scanned_sites_summary")
        if summary is None:
            raise ValueError(
                "No <scanned_sites_summary> section in the MEME XML."
            )
        for sequence in summary.findall("scanned_site_sequence"):
            sequence_id = sequence.get("sequence_id")
            hits = []
            for site in sequence.findall("scanned_site"):
                motif_id = site.get("motif_id", "")
                try:
                    position = int(site.get("position"))
                    pvalue = float(site.get("pvalue", "1"))
                except (TypeError, ValueError):
                    continue
                if pvalue > 1.0e-5:
                    continue
                digits = "".join(ch for ch in motif_id if ch.isdigit())
                index = int(digits) - 1 if digits else 0
                hits.append((position, widths.get(motif_id, 0), index, None))
                max_motif = max(max_motif, index)
            hits_by_sequence.append(
                (names.get(sequence_id, sequence_id),
                 lengths.get(sequence_id, 0), hits)
            )
    else:
        raise ValueError(
            f"Unsupported root element <{root.tag}> "
            "(expected MAST or MEME)."
        )
    if not hits_by_sequence:
        raise ValueError("No sequences with motif hits were found.")
    log(f"[MotifPattern] {len(hits_by_sequence)} sequence(s), "
        f"{max_motif + 1} motif(s)")
    return hits_by_sequence, max_motif


def motif_pattern(xml_path, out_png, max_motif=26, show_numbers=True,
                  show_labels=True, title="Motif Pattern", dpi=150,
                  log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(xml_path):
        raise ValueError(f"XML not found: {xml_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    hits_by_sequence, found_motif = parse_motif_hits(xml_path, log=log)
    try:
        max_motif = int(max_motif)
    except (TypeError, ValueError):
        raise ValueError("Max motif number must be an integer.") from None
    if max_motif <= 0:
        max_motif = found_motif + 1
    height = max(2.4, min(30.0, len(hits_by_sequence) * 0.5 + 1.6))
    figure, axis = plt.subplots(figsize=(11.0, height))
    shown = 0
    for row, (name, length, hits) in enumerate(hits_by_sequence):
        y = len(hits_by_sequence) - row - 1
        length = max(length, 1)
        axis.plot([0, length], [y, y], color="#5e5c64", linewidth=1.0,
                  zorder=1)
        for start, hit_length, index, rc in hits:
            if index > max_motif:
                continue
            if hit_length <= 0:
                hit_length = max(length * 0.02, 1.0)
            axis.add_patch(plt.Rectangle(
                (start, y - 0.18), hit_length, 0.36,
                facecolor=PALETTE[index % len(PALETTE)],
                edgecolor="#241f31", linewidth=0.4, zorder=2))
            if show_numbers:
                axis.text(start + hit_length / 2.0, y + 0.24, str(index),
                          ha="center", va="bottom", fontsize=6)
            shown += 1
    axis.set_yticks(range(len(hits_by_sequence)))
    if show_labels:
        axis.set_yticklabels(
            [entry[0] for entry in reversed(hits_by_sequence)], fontsize=6
        )
    else:
        axis.set_yticklabels([])
    axis.set_xlabel("Position (bp)")
    axis.set_xlim(left=0)
    if title:
        axis.set_title(title)
    for side in ("top", "right", "left"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[MotifPattern] {shown} motif hit(s) drawn")
    log(f"[MotifPattern] Wrote {out_png}")
    return {
        "out_path": out_png,
        "sequences": len(hits_by_sequence),
        "hits": shown,
        "motifs": found_motif + 1,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MotifPatternController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.max_spin = self.builder.get_object("max_spin")
        self.numbers_check = self.builder.get_object("numbers_check")
        self.labels_check = self.builder.get_object("labels_check")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select MEME or MAST XML",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Motif Pattern PNG",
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
                "[MotifPattern] Error: select a MEME or MAST XML file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "MotifPattern.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[MotifPattern] Drawing {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MotifPattern] Error: {error}")
                self._set_result(
                    f"# Visualize Motif Pattern\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MotifPattern] Done.")
            self._set_result(
                "# Visualize Motif Pattern\n"
                f"Sequences: {stats['sequences']}\n"
                f"Motif hits: {stats['hits']}\n"
                f"Motifs: {stats['motifs']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: motif_pattern(
                path, output,
                max_motif=int(self.max_spin.get_value()),
                show_numbers=self.numbers_check.get_active(),
                show_labels=self.labels_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
