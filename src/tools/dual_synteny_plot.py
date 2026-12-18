# dual_synteny_plot.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Dual Synteny Plot for MCScanX: two genomes drawn as chromosome tracks with
# syntenic blocks as arcs between them.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

DEFAULT_WIDTH = 2500
DEFAULT_HEIGHT = 600


def read_ctl(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(path):
        raise ValueError(f"CTL file not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = [line.strip() for line in handle if line.strip()]
    if not lines:
        raise ValueError("The CTL file is empty.")
    width, height = DEFAULT_WIDTH, DEFAULT_HEIGHT
    up = []
    down = []
    if len(lines) >= 4 and lines[0].split()[0].isdigit() \
            and lines[1].split()[0].isdigit() and "," in lines[2]:
        width = int(lines[0].split()[0])
        height = int(lines[1].split()[0])
        up = [item for item in lines[2].split()[0].split(",") if item]
        down = [item for item in lines[3].split()[0].split(",") if item]
    elif len(lines) >= 2:
        for index, line in enumerate(lines[:2]):
            names = [item for item in line.split(",") if item]
            if index == 0:
                up = names
            else:
                down = names
    if not up or not down:
        raise ValueError(
            "The CTL file must list upper and lower genome chromosomes."
        )
    log(f"[DualSynteny] upper={len(up)} lower={len(down)} chromosomes")
    return {"width": width, "height": height, "up": up, "down": down}


def read_gff(path):
    if not os.path.isfile(path):
        raise ValueError(f"Simplified GFF not found: {path}")
    genes = {}
    starts = {}
    ends = {}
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
                start = float(columns[2])
                end = float(columns[3])
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            genes[columns[1]] = {
                "chromosome": columns[0], "start": start, "end": end,
            }
            starts[columns[0]] = min(starts.get(columns[0], start), start)
            ends[columns[0]] = max(ends.get(columns[0], end), end)
    if not genes:
        raise ValueError("The simplified GFF has no usable gene rows.")
    return genes, starts, ends


def read_collinear(path):
    if not os.path.isfile(path):
        raise ValueError(f"Collinearity file not found: {path}")
    blocks = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#") or not line.strip():
                continue
            if "\t" in line:
                columns = [column.strip() for column in line.split("\t")]
                if len(columns) < 3:
                    continue
                prefix = columns[0]
                first, second = columns[1], columns[2]
            else:
                columns = line.strip().split()
                if len(columns) < 4 or ":" not in columns[1]:
                    continue
                prefix = columns[1] if ":" in columns[1] else columns[0]
                first, second = columns[2], columns[3]
            try:
                block = int(prefix.split("-")[0])
            except ValueError:
                continue
            blocks.setdefault(block, []).append((first, second))
    return blocks


def read_labels(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not path:
        return set()
    if not os.path.isfile(path):
        raise ValueError(f"Gene label file not found: {path}")
    labels = set()
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if line:
                labels.add(line)
    return labels


def dual_synteny_plot(ctl_path, gff_path, collinear_path, out_png,
                      label_path="", min_block_size=1,
                      filter_same_up=False, filter_same_down=False,
                      title="Dual Synteny Plot", log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    layout = read_ctl(ctl_path, log=log)
    genes, starts, ends = read_gff(gff_path)
    blocks = read_collinear(collinear_path)
    labels = read_labels(label_path, log=log)
    up = layout["up"]
    down = layout["down"]

    def chromosome_info(chromosomes):
        tracks = []
        offset = 0.0
        for chromosome in chromosomes:
            if chromosome not in ends:
                raise ValueError(
                    f"Chromosome '{chromosome}' is missing from the GFF."
                )
            length = max(ends[chromosome] - starts.get(chromosome, 0), 1.0)
            tracks.append({
                "chromosome": chromosome, "offset": offset, "length": length,
                "start": starts.get(chromosome, 0),
            })
            offset += length
        return tracks, max(offset, 1.0)

    up_tracks, up_total = chromosome_info(up)
    down_tracks, down_total = chromosome_info(down)
    total = max(up_total, down_total)

    def gene_x(gene):
        entry = genes.get(gene)
        if entry is None:
            return None
        tracks = up_tracks if entry["chromosome"] in up else down_tracks
        for track in tracks:
            if track["chromosome"] != entry["chromosome"]:
                continue
            middle = (entry["start"] + entry["end"]) / 2.0
            return track["offset"] + (middle - track["start"])
        return None

    kept_blocks = []
    for block in sorted(blocks):
        pairs = blocks[block]
        if len(pairs) < max(1, int(min_block_size)):
            continue
        drawn = []
        for first, second in pairs:
            first_entry = genes.get(first)
            second_entry = genes.get(second)
            if first_entry is None or second_entry is None:
                continue
            first_up = first_entry["chromosome"] in up
            second_up = second_entry["chromosome"] in up
            if filter_same_up and first_up and second_up:
                continue
            if filter_same_down and not first_up and not second_up:
                continue
            x1 = gene_x(first)
            x2 = gene_x(second)
            if x1 is None or x2 is None:
                continue
            y1 = 1.0 if first_up else 0.0
            y2 = 1.0 if second_up else 0.0
            if y1 == y2:
                continue
            drawn.append((x1, y1, x2, y2))
        if drawn:
            kept_blocks.append(drawn)

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    figure, axis = plt.subplots(figsize=(max(8.0, layout["width"] / 200.0),
                                         max(4.0, layout["height"] / 120.0)))
    colors = ["#3584e4", "#e01b24", "#26a269", "#c061cb", "#e5a50a",
              "#00a0b0", "#813d9c", "#986a44"]
    for tracks, y, color in ((up_tracks, 1.2, "#3584e4"),
                             (down_tracks, -0.2, "#e01b24")):
        for track in tracks:
            axis.add_patch(Rectangle(
                (track["offset"], y), max(track["length"], 1.0), 0.18,
                facecolor=color, edgecolor="#241f31", linewidth=0.6,
                zorder=2,
            ))
            axis.text(track["offset"] + track["length"] / 2.0, y + 0.30,
                      track["chromosome"], ha="center", va="bottom",
                      fontsize=7, rotation=25)
    for index, drawn in enumerate(kept_blocks):
        color = colors[index % len(colors)]
        for x1, y1, x2, y2 in drawn:
            axis.annotate(
                "", xy=(x2, y2 + 0.09), xytext=(x1, y1 + 0.09),
                arrowprops={
                    "arrowstyle": "-", "color": color, "alpha": 0.55,
                    "linewidth": 0.9,
                    "connectionstyle": "arc3,rad=0.15",
                },
            )
    for gene in sorted(labels):
        x = gene_x(gene)
        if x is None:
            continue
        entry = genes[gene]
        y = 1.2 if entry["chromosome"] in up else -0.2
        axis.plot([x, x], [y - 0.05, y + 0.23], color="#241f31",
                  linewidth=0.8, zorder=3)
        axis.text(x, y + 0.52, gene, fontsize=5, rotation=90,
                  ha="center", va="bottom")
    axis.set_xlim(-total * 0.01, total * 1.01)
    axis.set_ylim(-0.6, 1.9)
    axis.set_xlabel("Concatenated chromosome position (bp)")
    axis.set_yticks([])
    if title:
        axis.set_title(title)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[DualSynteny] Kept {len(kept_blocks)} block(s), "
        f"{sum(len(block) for block in kept_blocks)} pair(s)")
    log(f"[DualSynteny] Wrote {out_png}")
    return {"out_path": out_png, "blocks": len(kept_blocks),
            "pairs": sum(len(block) for block in kept_blocks)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class DualSyntenyController(GxfPageController):
    def setup(self):
        for name in ("ctl", "gff", "collinear", "labels", "output"):
            setattr(self, f"{name}_entry",
                    self.builder.get_object(f"{name}_entry"))
            setattr(self, f"{name}_btn",
                    self.builder.get_object(f"{name}_btn"))
        self.block_spin = self.builder.get_object("block_spin")
        self.up_check = self.builder.get_object("up_check")
        self.down_check = self.builder.get_object("down_check")
        self.title_entry = self.builder.get_object("title_entry")

        bind_file_chooser(self.ctl_btn, self.ctl_entry, self.window,
                          mode="open", title="Select CTL File")
        bind_file_chooser(self.gff_btn, self.gff_entry, self.window,
                          mode="open", title="Select Simplified GFF")
        bind_file_chooser(self.collinear_btn, self.collinear_entry,
                          self.window, mode="open",
                          title="Select Collinearity File")
        bind_file_chooser(self.labels_btn, self.labels_entry, self.window,
                          mode="open", title="Select Gene Label List")
        bind_file_chooser(self.output_btn, self.output_entry, self.window,
                          mode="save", title="Save Synteny Figure")
        for name in ("ctl", "gff", "collinear", "labels", "output"):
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
        ctl = self.ctl_entry.get_text().strip()
        gff = self.gff_entry.get_text().strip()
        collinear = self.collinear_entry.get_text().strip()
        for label, path in (("CTL", ctl), ("simplified GFF", gff),
                            ("collinearity", collinear)):
            if not path or not os.path.isfile(path):
                self._append_log(
                    f"[DualSynteny] Error: select the {label} file."
                )
                return
        labels = self.labels_entry.get_text().strip()
        if labels and not os.path.isfile(labels):
            self._append_log("[DualSynteny] Error: label file not found.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(ctl) or "."
            output = os.path.join(directory, "DualSynteny.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log("[DualSynteny] Drawing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[DualSynteny] Error: {error}")
                self._set_result(
                    f"# Dual Synteny Plot\n\nError:\n{error}\n"
                )
                return
            self._append_log("[DualSynteny] Done.")
            self._set_result(
                "# Dual Synteny Plot\n"
                f"Blocks: {stats['blocks']}\n"
                f"Pairs: {stats['pairs']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: dual_synteny_plot(
                ctl, gff, collinear, output,
                label_path=labels,
                min_block_size=int(self.block_spin.get_value()),
                filter_same_up=self.up_check.get_active(),
                filter_same_down=self.down_check.get_active(),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
