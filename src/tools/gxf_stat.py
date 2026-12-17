# gxf_stat.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Stat: per-gene/mRNA structure statistics after GXF Fix. Mirrors
# TBtools GXFstat.

import os
import re
import tempfile

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_fix import fix_gxf  # noqa: E402
from gntools.tools.gxf_io import iter_gxf  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_GENE_FLAG = re.compile(r"gene", re.IGNORECASE)
_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:lnc_RNA)|(?:transcript\b)", re.IGNORECASE)
_EXON_FLAG = re.compile(r"exon", re.IGNORECASE)
_CDS_FLAG = re.compile(r"cds", re.IGNORECASE)
_UTR_FLAG = re.compile(r"utr", re.IGNORECASE)


def _first(attributes, key):
    values = attributes.get(key)
    return values[0] if values else None


def _range_string(ranges):
    return ",".join(f"{start}:{end}" for start, end in ranges)


def stat_gxf(in_path, out_path, log=None):
    if not os.path.isfile(in_path):
        raise ValueError(f"Input GXF file not found: {in_path}")
    if log is None:
        log = lambda message: None  # noqa: E731

    handle, fixed_path = tempfile.mkstemp(prefix="gntools_stat_", suffix=".gff3")
    os.close(handle)
    try:
        log("[GXFStat] Running GXF Fix first...")
        fix_gxf(in_path, fixed_path, log=log)
        gene2chr = {}
        gene2mrna = {}
        mrna2range = {}
        mrna2exon = {}
        mrna2cds = {}
        mrna2utr = {}
        for record in iter_gxf(fixed_path):
            attributes = record.attributes
            if _GENE_FLAG.search(record.feature):
                gene_id = _first(attributes, "ID")
                if gene_id is None:
                    continue
                gene2mrna.setdefault(gene_id, set())
                gene2chr[gene_id] = record.chr
                continue
            if _MRNA_FLAG.search(record.feature):
                gene_id = _first(attributes, "Parent")
                if gene_id is None:
                    gene_id = _first(attributes, "geneID")
                mrna_id = _first(attributes, "ID")
                if gene_id is None or mrna_id is None:
                    continue
                gene2mrna.setdefault(gene_id, set()).add(mrna_id)
                gene2chr[gene_id] = record.chr
                if mrna_id in mrna2range:
                    raise ValueError(f"Duplicated mRNA ID: {mrna_id}")
                mrna2range[mrna_id] = (int(record.start), int(record.end))
                continue
            parent = _first(attributes, "Parent")
            if not parent:
                continue
            span = (int(record.start), int(record.end))
            if _EXON_FLAG.search(record.feature):
                mrna2exon.setdefault(parent, []).append(span)
            elif _CDS_FLAG.search(record.feature):
                mrna2cds.setdefault(parent, []).append(span)
            elif _UTR_FLAG.search(record.feature):
                mrna2utr.setdefault(parent, []).append(span)

        chr2genes = {}
        for gene_id, chr_id in gene2chr.items():
            chr2genes.setdefault(chr_id, set()).add(gene_id)

        with open(out_path, "w", encoding="utf-8") as writer:
            writer.write(f"# Chr  Num:{len(chr2genes)}\n")
            writer.write(f"# Gene Num:{len(gene2mrna)}\n")
            writer.write(f"# mRNA Num:{len(mrna2range)}\n")
            header = [
                "GeneID", "Chr ID", "Gene Range", "Num of mRNA", "mRNA ID",
                "mRNA Range", "Num of Exon", "Exon Range", "Num of Intron",
                "Intron Range", "Num of CDS", "CDS Range", "Num of UTR",
                "UTR Range",
            ]
            writer.write("\t".join(header) + "\n")
            rows = 0
            for gene_id, mrna_ids in gene2mrna.items():
                gene_start = None
                gene_end = None
                for mrna_id in mrna_ids:
                    start, end = mrna2range[mrna_id]
                    if gene_start is None or start < gene_start:
                        gene_start = start
                    if gene_end is None or end > gene_end:
                        gene_end = end
                for mrna_id in mrna_ids:
                    exon_arr = mrna2exon.get(mrna_id, [])
                    cds_arr = mrna2cds.get(mrna_id, [])
                    utr_arr = mrna2utr.get(mrna_id, [])
                    start, end = mrna2range[mrna_id]
                    introns = [
                        (exon_arr[i][1] + 1, exon_arr[i + 1][0] - 1)
                        for i in range(len(exon_arr) - 1)
                    ]
                    columns = [
                        gene_id, gene2chr[gene_id],
                        f"{gene_start}:{gene_end}", str(len(mrna_ids)),
                        mrna_id, f"{start}:{end}", str(len(exon_arr)),
                        _range_string(exon_arr), str(len(introns)),
                        _range_string(introns), str(len(cds_arr)),
                        _range_string(cds_arr), str(len(utr_arr)),
                        _range_string(utr_arr),
                    ]
                    writer.write("\t".join(columns) + "\n")
                    rows += 1
        return {
            "rows": rows,
            "genes": len(gene2mrna),
            "mrnas": len(mrna2range),
            "chr": len(chr2genes),
        }
    finally:
        try:
            os.remove(fixed_path)
        except OSError:
            pass


class GxfStatController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GXF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Stat Table",
        )
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if os.path.isdir(path) and not is_output:
            return False
        entry.set_text(path)
        return True

    def _on_run_clicked(self, btn):
        in_path = self.input_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFStat] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".stat.xls",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0] + ".stat.xls",
            )

        self._append_log(f"[GXFStat] Starting: {in_path} -> {out_path}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFStat] Error: {error}")
                self._set_result(f"# GXF Stat\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFStat] Finished: {stats['genes']} gene(s), "
                f"{stats['mrnas']} mRNA(s) on {stats['chr']} chromosome(s)."
            )
            self._append_log(f"[GXFStat] Output: {out_path}")
            self._set_result(
                "# GXF Stat\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Chromosomes: {stats['chr']}\n"
                f"Genes: {stats['genes']}\n"
                f"mRNAs: {stats['mrnas']}\n"
                f"Table rows: {stats['rows']}\n"
            )

        self.run_in_background(
            lambda: stat_gxf(in_path, out_path, log=self._append_log), done
        )