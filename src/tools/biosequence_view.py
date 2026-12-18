# biosequence_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Basic Biosequence View: sequence feature-track overview with optional
# domain annotations, renaming and Newick ordering.

import colorsys
import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_sequences(path):
    """Return [(id, length)] from a FASTA or a two-column length table."""
    if not path or not os.path.isfile(path):
        raise ValueError(f"Sequence file not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        content = handle.read()
    if content.lstrip().startswith(">"):
        sequences = []
        name = None
        length = 0
        for line in content.splitlines():
            if line.startswith(">"):
                if name is not None:
                    sequences.append((name, length))
                name = line[1:].split()[0] if line[1:].split() else "sequence"
                length = 0
            else:
                length += len(line.strip())
        if name is not None:
            sequences.append((name, length))
        return sequences
    sequences = []
    for line in content.splitlines():
        if not line or line.startswith("#") or not line.strip():
            continue
        columns = line.split("\t")
        if len(columns) < 2:
            columns = line.split()
        if len(columns) < 2:
            continue
        try:
            length = int(float(columns[1]))
        except ValueError:
            continue
        sequences.append((columns[0], length))
    if not sequences:
        raise ValueError("No sequence lengths were found.")
    return sequences


def read_renaming(path):
    if not path:
        return {}
    if not os.path.isfile(path):
        raise ValueError(f"Renaming file not found: {path}")
    mapping = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) >= 2:
                mapping[columns[0]] = columns[1]
    return mapping


def read_domains(path, text):
    domains = {}
    raw = ""
    if path:
        if not os.path.isfile(path):
            raise ValueError(f"Domain file not found: {path}")
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    for line in raw.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        line = line.lstrip(">")
        columns = line.split()
        if len(columns) < 3:
            continue
        try:
            start = int(columns[1])
            end = int(columns[2])
        except ValueError:
            continue
        if end < start:
            start, end = end, start
        label = " ".join(columns[3:]) or columns[0]
        domains.setdefault(columns[0], []).append((start, end, label))
    return domains


def read_tree_order(path):
    if not path:
        return []
    if not os.path.isfile(path):
        raise ValueError(f"Tree file not found: {path}")
    from Bio import Phylo

    tree = Phylo.read(path, "newick")
    return [terminal.name for terminal in tree.get_terminals()
            if terminal.name]


def _label_colors(labels):
    palette = {}
    for index, label in enumerate(sorted(labels)):
        hue = (index * 0.618033988749895) % 1.0
        red, green, blue = colorsys.hsv_to_rgb(hue, 0.62, 0.85)
        palette[label] = (red, green, blue)
    return palette


def biosequence_view(sequence_file, out_png, domain_file="", domain_text="",
                     renaming_file="", tree_file="", max_sequences=100,
                     line_style="Middle", shape="RoundRect", gradient=True,
                     title="Basic Biosequence View", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    sequences = read_sequences(sequence_file)
    renaming = read_renaming(renaming_file)
    domains = read_domains(domain_file, domain_text)
    tree_order = read_tree_order(tree_file)
    ordered = []
    seen = set()
    for name in tree_order:
        for identifier, length in sequences:
            if identifier == name or renaming.get(identifier) == name:
                if identifier not in seen:
                    ordered.append((identifier, length))
                    seen.add(identifier)
                break
    for item in sequences:
        if item[0] not in seen:
            ordered.append(item)
            seen.add(item[0])
    remaining = max_sequences - len(ordered)
    if remaining < 0:
        log(f"[Bioseq] Keeping the first {max_sequences} sequences")
        ordered = ordered[:max_sequences]
    kept = {identifier for identifier, _length in ordered}

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, Rectangle

    labels = set()
    for identifier, _length in ordered:
        for _start, _end, label in domains.get(identifier, []):
            labels.add(label)
    palette = _label_colors(labels)
    height = max(2.5, 0.32 * len(ordered) + 1.4)
    figure, axis = plt.subplots(figsize=(10.0, height))
    max_length = max(length for _identifier, length in ordered) or 1
    for row, (identifier, length) in enumerate(ordered):
        y = len(ordered) - row
        if line_style == "Down":
            line_y = y - 0.18
        elif line_style == "Up":
            line_y = y + 0.18
        else:
            line_y = y
        axis.plot([0, length], [line_y, line_y], color="#9a9996",
                  linewidth=1.2, zorder=1)
        if shape == "RoundRect":
            axis.plot([0, length], [line_y, line_y], color="#9a9996",
                      linewidth=1.2, solid_capstyle="round", zorder=1)
        display_name = renaming.get(identifier, identifier)
        axis.text(-max_length * 0.01, y, display_name, ha="right",
                  va="center", fontsize=7)
        for start, end, label in domains.get(identifier, []):
            color = palette[label]
            box_height = 0.44
            if shape == "RoundRect":
                patch = FancyBboxPatch(
                    (start, y - box_height / 2.0), max(end - start, 1),
                    box_height,
                    boxstyle="round,pad=0,rounding_size="
                             f"{min(box_height / 2.0, max(end - start, 1) / 2.0)}",
                    linewidth=0.4, edgecolor="#241f31", facecolor=color,
                    zorder=2,
                )
            else:
                patch = Rectangle(
                    (start, y - box_height / 2.0), max(end - start, 1),
                    box_height, linewidth=0.4, edgecolor="#241f31",
                    facecolor=color, zorder=2,
                )
            axis.add_patch(patch)
        if gradient:
            axis.plot([0, length], [line_y, line_y], color="#1c71d8",
                      linewidth=0.6, alpha=0.5, zorder=0)
    axis.set_xlim(-max_length * 0.12, max_length * 1.02)
    axis.set_ylim(0.4, len(ordered) + 0.6)
    axis.set_yticks([])
    axis.set_xlabel("Sequence position (bp)")
    if title:
        axis.set_title(title)
    handles = [
        plt.Line2D([0], [0], marker="s", color="none",
                   markerfacecolor=palette[label], markeredgecolor="#241f31",
                   markersize=7, label=label)
        for label in sorted(palette)
    ]
    if handles:
        axis.legend(handles=handles, loc="lower right", fontsize=6,
                    frameon=False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    domain_count = sum(len(domains.get(identifier, []))
                       for identifier in kept)
    log(f"[Bioseq] {len(ordered)} sequence(s), {domain_count} domain(s)")
    log(f"[Bioseq] Wrote {out_png}")
    return {"out_path": out_png, "sequences": len(ordered),
            "domains": domain_count, "max_length": max_length}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class BiosequenceViewController(GxfPageController):
    def setup(self):
        for name in ("sequence", "domain", "renaming", "tree", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.domain_textview = self.builder.get_object("domain_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.line_combo = self.builder.get_object("line_combo")
        self.shape_combo = self.builder.get_object("shape_combo")
        self.gradient_check = self.builder.get_object("gradient_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.sequence_btn, self.sequence_entry, self.window,
                          mode="open", title="Select Sequence File")
        bind_file_chooser(self.domain_btn, self.domain_entry, self.window,
                          mode="open", title="Select Domain List")
        bind_file_chooser(self.renaming_btn, self.renaming_entry, self.window,
                          mode="open", title="Select Renaming Map")
        bind_file_chooser(self.tree_btn, self.tree_entry, self.window,
                          mode="open", title="Select Newick Tree")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Figure")
        for name in ("Middle", "Down", "Up", "Splice"):
            self.line_combo.append_text(name)
        self.line_combo.set_active(0)
        for name in ("RoundRect", "Rect"):
            self.shape_combo.append_text(name)
        self.shape_combo.set_active(0)
        for name in ("sequence", "domain", "renaming", "tree", "output"):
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
        sequence_file = self.sequence_entry.get_text().strip()
        if not sequence_file or not os.path.isfile(sequence_file):
            self._append_log("[Bioseq] Error: select a sequence file.")
            return
        domain_file = self.domain_entry.get_text().strip()
        if domain_file and not os.path.isfile(domain_file):
            self._append_log("[Bioseq] Error: domain file not found.")
            return
        buffer = self.domain_textview.get_buffer()
        domain_text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if domain_file:
            domain_text = ""
        renaming_file = self.renaming_entry.get_text().strip()
        if renaming_file and not os.path.isfile(renaming_file):
            self._append_log("[Bioseq] Error: renaming file not found.")
            return
        tree_file = self.tree_entry.get_text().strip()
        if tree_file and not os.path.isfile(tree_file):
            self._append_log("[Bioseq] Error: tree file not found.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(sequence_file) or "."
            output = os.path.join(directory, "BiosequenceView.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[Bioseq] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[Bioseq] Error: {error}")
                self._set_result(
                    f"# Basic Biosequence View\n\nError:\n{error}\n"
                )
                return
            self._append_log("[Bioseq] Done.")
            self._set_result(
                "# Basic Biosequence View\n"
                f"Sequences: {stats['sequences']}\n"
                f"Domains: {stats['domains']}\n"
                f"Longest sequence: {stats['max_length']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: biosequence_view(
                sequence_file, output,
                domain_file=domain_file, domain_text=domain_text,
                renaming_file=renaming_file, tree_file=tree_file,
                max_sequences=int(self.max_spin.get_value()),
                line_style=self.line_combo.get_active_text() or "Middle",
                shape=self.shape_combo.get_active_text() or "RoundRect",
                gradient=self.gradient_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
