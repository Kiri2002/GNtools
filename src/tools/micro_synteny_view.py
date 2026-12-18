# micro_synteny_view.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Multiple Micro-synteny View: draws linked genomic regions as paired gene
# arrow tracks with shaded links between the regions.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def read_gff(path):
    if not os.path.isfile(path):
        raise ValueError(f"Simplified GFF not found: {path}")
    genes = {}
    chrome_genes = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 4:
                columns = line.split()
            if len(columns) < 4:
                continue
            try:
                start = int(float(columns[2]))
                end = int(float(columns[3]))
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            gene = columns[1]
            strand = columns[4] if len(columns) > 4 else "+"
            genes[gene] = {"chromosome": columns[0], "start": start,
                           "end": end, "strand": strand}
            chrome_genes.setdefault(columns[0], []).append(gene)
    for chromosome in chrome_genes:
        chrome_genes[chromosome].sort(key=lambda name: genes[name]["start"])
    if not genes:
        raise ValueError("The simplified GFF has no usable gene rows.")
    return genes, chrome_genes


def read_regions(path):
    if not os.path.isfile(path):
        raise ValueError(f"Linked region file not found: {path}")
    regions = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            columns = line.split("\t")
            if len(columns) < 6:
                columns = line.split()
            if len(columns) < 6:
                continue
            try:
                start_a = int(float(columns[1]))
                end_a = int(float(columns[2]))
                start_b = int(float(columns[4]))
                end_b = int(float(columns[5]))
            except ValueError:
                continue
            extra = columns[6] if len(columns) > 6 else ""
            regions.append({
                "chr_a": columns[0], "start_a": min(start_a, end_a),
                "end_a": max(start_a, end_a),
                "chr_b": columns[3], "start_b": min(start_b, end_b),
                "end_b": max(start_b, end_b), "extra": extra,
            })
    if not regions:
        raise ValueError("The linked region file has no usable rows.")
    return regions


def read_highlights(text):
    highlight = {}
    for line in (text or "").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        columns = line.replace(",", "\t").split("\t")
        gene = columns[0].strip()
        color = columns[1].strip() if len(columns) > 1 else "#c01c28"
        if color.count(",") == 2:
            parts = [int(part) for part in color.split(",")]
            color = "#%02x%02x%02x" % tuple(parts)
        highlight[gene] = color
    return highlight


def _overlapping(genes, chrome_genes, chromosome, start, end):
    names = chrome_genes.get(chromosome, [])
    selected = []
    for name in names:
        info = genes[name]
        if info["end"] >= start and info["start"] <= end:
            selected.append(name)
    return selected


def multiple_micro_synteny_view(gff_path, region_path, out_png,
                                highlight_text="", max_panels=8,
                                dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    genes, chrome_genes = read_gff(gff_path)
    regions = read_regions(region_path)
    highlights = read_highlights(highlight_text)
    regions = regions[:max(1, int(max_panels))]

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle

    rows = len(regions)
    figure, axes = plt.subplots(rows, 1, figsize=(9.0, 2.6 * rows),
                                squeeze=False)
    drawn = 0
    for index, region in enumerate(regions):
        axis = axes[index][0]
        groups = [
            (region["chr_a"], region["start_a"], region["end_a"],
             "track_a", 0.0),
            (region["chr_b"], region["start_b"], region["end_b"],
             "track_b", 1.4),
        ]
        for chromosome, start, end, track, y in groups:
            span = max(end - start, 1)
            axis.add_patch(Rectangle((0, y), 1.0, 0.22,
                                     facecolor="#deddda",
                                     edgecolor="#5e5c64", linewidth=0.5,
                                     zorder=1))
            for name in _overlapping(genes, chrome_genes, chromosome, start,
                                     end):
                info = genes[name]
                left = (info["start"] - start) / span
                right = (info["end"] - start) / span
                color = highlights.get(name, "#3584e4")
                axis.add_patch(Rectangle(
                    (max(0.0, left), y), max(0.006, right - left), 0.22,
                    facecolor=color, edgecolor="#241f31", linewidth=0.3,
                    zorder=2,
                ))
                if name in highlights:
                    axis.text(max(0.0, left), y - 0.08, name, fontsize=5,
                              rotation=90, ha="left", va="top",
                              color=highlights[name])
            axis.text(-0.01, y + 0.11, f"{chromosome}:{start}-{end}",
                      fontsize=6, ha="right", va="center")
        # link the two regions with a shaded parallelogram
        axis.add_patch(Polygon(
            [[0, 0.22], [1, 0.22], [1, 1.4], [0, 1.4]],
            closed=True, facecolor="#99c1f1", alpha=0.20,
            edgecolor="none", zorder=0,
        ))
        title = region["extra"] or f"{region['chr_a']} - {region['chr_b']}"
        axis.set_title(title, fontsize=8)
        axis.set_xlim(-0.35, 1.05)
        axis.set_ylim(-0.45, 1.75)
        axis.axis("off")
        drawn += 1
    figure.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.02,
                           hspace=0.35)
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[MicroSynteny] {drawn} linked region(s)")
    log(f"[MicroSynteny] Wrote {out_png}")
    return {"out_path": out_png, "panels": drawn}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MicroSyntenyViewController(GxfPageController):
    def setup(self):
        self.gff_entry = self.builder.get_object("gff_entry")
        self.gff_btn = self.builder.get_object("gff_btn")
        self.region_entry = self.builder.get_object("region_entry")
        self.region_btn = self.builder.get_object("region_btn")
        self.highlight_textview = self.builder.get_object("highlight_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(self.gff_btn, self.gff_entry, self.window,
                          mode="open", title="Select Simplified GFF")
        bind_file_chooser(self.region_btn, self.region_entry, self.window,
                          mode="open", title="Select Linked Region Table")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Micro-synteny Figure")
        for entry in (self.gff_entry, self.region_entry, self.output_entry):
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

    def _text(self, view):
        buffer = view.get_buffer()
        return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)

    def _on_run_clicked(self, _button):
        gff = self.gff_entry.get_text().strip()
        region = self.region_entry.get_text().strip()
        if not gff or not os.path.isfile(gff):
            self._append_log("[MicroSynteny] Error: select the GFF.")
            return
        if not region or not os.path.isfile(region):
            self._append_log(
                "[MicroSynteny] Error: select the linked region table."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(gff) or "."
            output = os.path.join(directory, "MicroSyntenyView.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[MicroSynteny] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MicroSynteny] Error: {error}")
                self._set_result(
                    f"# Multiple Micro-synteny View\n\nError:\n{error}\n"
                )
                return
            self._append_log("[MicroSynteny] Done.")
            self._set_result(
                "# Multiple Micro-synteny View\n"
                f"Panels: {stats['panels']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: multiple_micro_synteny_view(
                gff, region, output,
                highlight_text=self._text(self.highlight_textview),
                max_panels=int(self.max_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
