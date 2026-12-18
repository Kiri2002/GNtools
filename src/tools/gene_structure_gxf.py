# gene_structure_gxf.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Visualize Gene Structure (from GTF/GFF3 File): gene-model plot with
# intron lines, exon boxes and strand arrows from a GFF3/GTF annotation.

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)


def _attr(record, *keys):
    for key in keys:
        values = record.attributes.get(key)
        if values:
            return values[0]
    return ""


def load_models(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    from gntools.tools.gxf_io import iter_gxf

    transcripts = {}
    order = []
    for record in iter_gxf(path):
        feature = record.feature.lower()
        if feature in ("mrna", "transcript"):
            transcript_id = _attr(record, "ID", "transcript_id", "Name")
            if not transcript_id:
                continue
            gene = _attr(record, "Parent", "gene_id", "gene")
            if transcript_id not in transcripts:
                order.append(transcript_id)
                transcripts[transcript_id] = {
                    "id": transcript_id,
                    "gene": gene or transcript_id,
                    "chr": record.chr,
                    "strand": record.strand,
                    "start": int(float(record.start)),
                    "end": int(float(record.end)),
                    "exons": [],
                }
            continue
        if feature not in ("exon", "cds"):
            continue
        transcript_id = _attr(record, "transcript_id", "Parent")
        if not transcript_id:
            continue
        if transcript_id not in transcripts:
            order.append(transcript_id)
            transcripts[transcript_id] = {
                "id": transcript_id,
                "gene": _attr(record, "gene_id", "gene") or transcript_id,
                "chr": record.chr,
                "strand": record.strand,
                "start": int(float(record.start)),
                "end": int(float(record.end)),
                "exons": [],
            }
        transcript = transcripts[transcript_id]
        start = int(float(record.start))
        end = int(float(record.end))
        transcript["start"] = min(transcript["start"], start)
        transcript["end"] = max(transcript["end"], end)
        if feature == "exon":
            transcript["exons"].append((start, end))
        if record.strand in ("+", "-") and not transcript["strand"]:
            transcript["strand"] = record.strand
    if not transcripts:
        raise ValueError("No genes or transcripts found in the annotation.")
    for transcript in transcripts.values():
        if not transcript["exons"]:
            transcript["exons"] = [(transcript["start"], transcript["end"])]
        transcript["exons"].sort()
    return [transcripts[key] for key in order]


def gene_structure_gxf(gxf_path, out_png, gene_ids=None, max_genes=40,
                       title="Gene Structure", dpi=150, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(gxf_path):
        raise ValueError(f"Annotation not found: {gxf_path}")
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    models = load_models(gxf_path, log=log)
    if gene_ids:
        wanted = set(gene_ids)
        models = [model for model in models
                  if model["gene"] in wanted or model["id"] in wanted]
        if not models:
            raise ValueError("None of the listed genes were found.")
    by_gene = {}
    gene_order = []
    for model in models:
        if model["gene"] not in by_gene:
            by_gene[model["gene"]] = []
            gene_order.append(model["gene"])
        by_gene[model["gene"]].append(model)
    try:
        max_genes = int(max_genes)
    except (TypeError, ValueError):
        raise ValueError("Max genes must be an integer.") from None
    if max_genes <= 0:
        raise ValueError("Max genes must be positive.")
    gene_order = gene_order[:max_genes]
    rows = []
    for gene in gene_order:
        for transcript in by_gene[gene]:
            rows.append((gene, transcript))
    if not rows:
        raise ValueError("No genes to draw.")
    height = max(2.4, min(30.0, len(rows) * 0.42 + 1.6))
    figure, axis = plt.subplots(figsize=(10.0, height))
    for index, (gene, transcript) in enumerate(rows):
        y = index
        start = transcript["start"]
        end = transcript["end"]
        axis.plot([start, end], [y, y], color="#5e5c64", linewidth=1.0,
                  zorder=1)
        for exon_start, exon_end in transcript["exons"]:
            axis.add_patch(
                plt.Rectangle((exon_start, y - 0.16), exon_end - exon_start,
                              0.32, facecolor="#1c71d8",
                              edgecolor="#1a5fb4", linewidth=0.5, zorder=2)
            )
        arrow_size = max((end - start) * 0.02, 1.0)
        if transcript["strand"] == "-":
            tip = start
            base = tip + arrow_size
        else:
            tip = end
            base = tip - arrow_size
        axis.plot([base, tip], [y + 0.14, y], color="#1c71d8",
                  linewidth=1.0, zorder=3)
        axis.plot([base, tip], [y - 0.14, y], color="#1c71d8",
                  linewidth=1.0, zorder=3)
        axis.text(start, y + 0.32, transcript["id"], ha="left", va="bottom",
                  fontsize=6, color="#1a5fb4")
    axis.set_yticks(range(len(rows)))
    axis.set_yticklabels(
        [f"{gene} / {transcript['id']}" for gene, transcript in rows],
        fontsize=7,
    )
    axis.set_xlabel("Position (bp)")
    if title:
        axis.set_title(title)
    for side in ("top", "right", "left"):
        axis.spines[side].set_visible(False)
    figure.tight_layout()
    figure.savefig(out_png, dpi=dpi)
    plt.close(figure)
    log(f"[GeneStructure] {len(gene_order)} gene(s), {len(rows)} "
        f"transcript(s)")
    log(f"[GeneStructure] Wrote {out_png}")
    return {
        "out_path": out_png,
        "genes": len(gene_order),
        "transcripts": len(rows),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GeneStructureGxfController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.ids_textview = self.builder.get_object("ids_textview")
        self.max_spin = self.builder.get_object("max_spin")
        self.title_entry = self.builder.get_object("title_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select GTF/GFF Annotation",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Gene Structure PNG",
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

    def _gene_ids(self):
        buffer = self.ids_textview.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, _button):
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log(
                "[GeneStructure] Error: select a GTF/GFF annotation."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "GeneStructure.png")
        if not output.lower().endswith(".png"):
            output += ".png"
        self._append_log(f"[GeneStructure] Reading {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GeneStructure] Error: {error}")
                self._set_result(
                    f"# Visualize Gene Structure\n\nError:\n{error}\n"
                )
                return
            self._append_log("[GeneStructure] Done.")
            self._set_result(
                "# Visualize Gene Structure (from GTF/GFF3 File)\n"
                f"Genes: {stats['genes']}\n"
                f"Transcripts: {stats['transcripts']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: gene_structure_gxf(
                path, output, gene_ids=self._gene_ids() or None,
                max_genes=int(self.max_spin.get_value()),
                title=self.title_entry.get_text().strip(),
                log=self._append_log,
            ),
            done,
        )
