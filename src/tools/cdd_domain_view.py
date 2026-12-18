# cdd_domain_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Visualize Domain Pattern (from NCBI Batch-CDD): draw CDD hits on sequence
# tracks parsed from the NCBI Batch CDD concise hit table.

import colorsys
import os
import re
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

QUERY_PREFIX = re.compile(r"^Q#\d+ - >")


def read_fasta_lengths(path):
    if not os.path.isfile(path):
        raise ValueError(f"FASTA file not found: {path}")
    lengths = {}
    order = []
    name = None
    length = 0
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = length
                header = line[1:].strip()
                name = header.split()[0] if header.split() else header
                order.append(name)
                length = 0
            else:
                length += len(line.strip())
        if name is not None:
            lengths[name] = length
    if not lengths:
        raise ValueError("The FASTA file has no records.")
    return order, lengths


def parse_cdd_hits(path, retained=None, keep_all=True, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"CDD hit table not found: {path}")
    retained = set(retained or [])
    hits = {}
    seen = set()
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or line.startswith("Query"):
                continue
            columns = line.split("\t")
            if len(columns) < 9:
                continue
            title = QUERY_PREFIX.sub("", columns[0])
            title = title.split()[0] if title.split() else title
            if not title:
                continue
            short_name = columns[8]
            if retained and short_name not in retained:
                continue
            try:
                start = int(columns[3])
                end = int(columns[4])
            except ValueError:
                continue
            hits.setdefault(title, []).append((start, end, short_name))
            seen.add(title)
    log(f"[CDDView] {sum(len(items) for items in hits.values())} domain "
        "hit(s)")
    return hits, keep_all


def _palette(labels):
    palette = {}
    for index, label in enumerate(sorted(labels)):
        hue = (index * 0.618033988749895) % 1.0
        red, green, blue = colorsys.hsv_to_rgb(hue, 0.62, 0.85)
        palette[label] = (red, green, blue)
    return palette


def cdd_domain_view(fasta_path, cdd_path, out_png, retained=None,
                    keep_all=True, max_sequences=100, shape="RoundRect",
                    title="Domain Pattern (NCBI Batch-CDD)", dpi=150,
                    log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    order, lengths = read_fasta_lengths(fasta_path)
    hits, _keep_all = parse_cdd_hits(cdd_path, retained, keep_all, log=log)
    names = [name for name in order if keep_all or name in hits]
    if not names:
        raise ValueError("No sequences with CDD hits were found.")
    names = names[:max_sequences]
    labels = set()
    for name in names:
        for _start, _end, label in hits.get(name, []):
            labels.add(label)
    used_labels = {label for name in names
                   for _start, _end, label in hits.get(name, [])}
    keep_labels = [label for label in sorted(labels) if label in used_labels]
    palette = _palette(keep_labels)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, Rectangle

    max_length = max(lengths[name] for name in names) or 1
    height = max(2.5, 0.32 * len(names) + 1.4)
    figure, axis = plt.subplots(figsize=(10.0, height))
    for row, name in enumerate(names):
        y = len(names) - row
        length = lengths[name]
        axis.plot([0, length], [y, y], color="#9a9996", linewidth=1.2,
                  zorder=1)
        axis.text(-max_length * 0.01, y, name, ha="right", va="center",
                  fontsize=7)
        for start, end, label in hits.get(name, []):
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
        for label in keep_labels
    ]
    if handles:
        axis.legend(handles=handles, loc="lower right", fontsize=6,
                    frameon=False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    domain_count = sum(len(hits.get(name, [])) for name in names)
    log(f"[CDDView] {len(names)} sequence(s), {domain_count} domain(s)")
    log(f"[CDDView] Wrote {out_png}")
    return {"out_path": out_png, "sequences": len(names),
            "domains": domain_count}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class CddDomainViewController(GxfPageController):
    def setup(self):
        for name in ("fasta", "cdd", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.domain_entry = self.builder.get_object("domain_entry")
        self.max_spin = self.builder.get_object("max_spin")
        self.shape_combo = self.builder.get_object("shape_combo")
        self.keep_check = self.builder.get_object("keep_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.fasta_btn, self.fasta_entry, self.window,
                          mode="open", title="Select Protein FASTA")
        bind_file_chooser(self.cdd_btn, self.cdd_entry, self.window,
                          mode="open", title="Select CDD Hit Table")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Figure")
        for name in ("RoundRect", "Rect"):
            self.shape_combo.append_text(name)
        self.shape_combo.set_active(0)
        for name in ("fasta", "cdd", "output"):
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
        fasta = self.fasta_entry.get_text().strip()
        cdd = self.cdd_entry.get_text().strip()
        if not fasta or not os.path.isfile(fasta):
            self._append_log("[CDDView] Error: select the protein FASTA.")
            return
        if not cdd or not os.path.isfile(cdd):
            self._append_log("[CDDView] Error: select the CDD hit table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(fasta) or "."
            output = os.path.join(directory, "CDDDomainPattern.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        retained_text = self.domain_entry.get_text().strip()
        retained = [item.strip() for item in re.split(r"[,;\s]+",
                                                      retained_text)
                    if item.strip()]
        self._append_log("[CDDView] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[CDDView] Error: {error}")
                self._set_result(
                    "# Visualize Domain Pattern (from NCBI Batch-CDD)\n\n"
                    f"Error:\n{error}\n"
                )
                return
            self._append_log("[CDDView] Done.")
            self._set_result(
                "# Visualize Domain Pattern (from NCBI Batch-CDD)\n"
                f"Sequences: {stats['sequences']}\n"
                f"Domains: {stats['domains']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: cdd_domain_view(
                fasta, cdd, output, retained=retained,
                keep_all=self.keep_check.get_active(),
                max_sequences=int(self.max_spin.get_value()),
                shape=self.shape_combo.get_active_text() or "RoundRect",
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
