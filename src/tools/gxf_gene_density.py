# gxf_gene_density.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Gene Density Profile: one representative transcript per gene, binned into
# fixed-size windows (Sum), mirroring TBtools GeneDensityProfiler/BinningSlim.

import os
import tempfile

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import detect_gxf_type, iter_gxf  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.gxf_representative_gxf import representative_gxf  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

import re

_MRNA_FLAG = re.compile(r"(?:mRNA)|(?:transcript\b)", re.IGNORECASE)


def gene_density_profile(in_path, out_path, feature_pattern="CDS",
                         bin_size=100000, chr_length_path=None):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    handle, tmp_path = tempfile.mkstemp(prefix="gntools_density_", suffix=".gxf")
    os.close(handle)
    try:
        representative_gxf(in_path, tmp_path, feature_pattern, "")
        rows = []
        for record in iter_gxf(tmp_path):
            if not _MRNA_FLAG.fullmatch(record.feature):
                continue
            rows.append((record.chr, int(record.start), int(record.end), 1.0))
    finally:
        try:
            os.remove(tmp_path)
        except OSError:
            pass

    chr2max = {}
    if chr_length_path:
        with open(chr_length_path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                columns = line.rstrip("\n").split("\t")
                if len(columns) < 2:
                    continue
                chr_id = columns[0]
                length = int(columns[1])
                if chr_id in chr2max and chr2max[chr_id] >= length:
                    continue
                chr2max[chr_id] = length
    else:
        for chr_id, _start, end, _value in rows:
            if chr_id in chr2max and chr2max[chr_id] >= end:
                continue
            chr2max[chr_id] = end

    chr2bin = {}
    for chr_id, start, end, value in rows:
        mid = (start + end) // 2
        cur_bin = mid // bin_size
        chr2bin.setdefault(chr_id, {}).setdefault(cur_bin, []).append(value)

    genes = 0
    bins_written = 0
    with open(out_path, "w", encoding="utf-8") as writer:
        for chr_id, max_end in chr2max.items():
            bins = chr2bin.get(chr_id, {})
            genes += sum(len(values) for values in bins.values())
            if chr_length_path:
                bin_keys = range(0, max_end // bin_size + 1)
            else:
                bin_keys = bins.keys()
            for cur_bin in bin_keys:
                values = bins.get(cur_bin)
                value = float(sum(values)) if values else 0.0
                start = bin_size * cur_bin
                end = bin_size * (cur_bin + 1)
                if end > max_end:
                    end = max_end
                writer.write(
                    f"{chr_id}\t{start}\t{end}\t{str(value)}\n"
                )
                bins_written += 1
    return {
        "type": gxf_type,
        "genes": genes,
        "bins": bins_written,
        "chr": len(chr2max),
    }


class GxfGeneDensityController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.feature_entry = self.builder.get_object("feature_entry")
        self.bin_entry = self.builder.get_object("bin_size_entry")
        self.chr_entry = self.builder.get_object("chr_length_entry")
        self.chr_btn = self.builder.get_object("chr_length_btn")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.chr_btn, self.chr_entry, self.window,
            mode="open", title="Select Chromosome Length File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Gene Density Table",
        )
        for entry, is_output in (
            (self.input_entry, False),
            (self.chr_entry, False),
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
        feature = self.feature_entry.get_text().strip() or "CDS"
        chr_path = self.chr_entry.get_text().strip()
        out_path = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFDensity] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        try:
            bin_size = int(self.bin_entry.get_text().strip())
            if bin_size <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                "[GXFDensity] Error: Bin Size must be a positive integer."
            )
            return
        if chr_path and not os.path.isfile(chr_path):
            self._append_log(
                f"[GXFDensity] Error: chromosome length file not found: {chr_path}"
            )
            return
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0]
                + ".geneDensity.tab.xls",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0]
                + ".geneDensity.tab.xls",
            )

        self._append_log(f"[GXFDensity] Starting: {in_path} -> {out_path}")
        self._append_log(
            f"[GXFDensity] Target feature: {feature!r}, bin size: {bin_size}, "
            f"chromosome lengths: {chr_path or '(from the GXF)'}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFDensity] Error: {error}")
                self._set_result(f"# Gene Density Profile\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFDensity] Finished: {stats['bins']} bin(s) for "
                f"{stats['genes']} representative gene(s) on {stats['chr']} "
                f"chromosome(s)."
            )
            self._append_log(f"[GXFDensity] Output: {out_path}")
            self._set_result(
                "# Gene Density Profile\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Input format: {stats['type']}\n"
                f"Target feature: {feature}\n"
                f"Bin size: {bin_size}\n"
                f"Chromosome length file: {chr_path or '(from the GXF)'}\n"
                f"Representative genes: {stats['genes']}\n"
                f"Chromosomes: {stats['chr']}\n"
                f"Bins: {stats['bins']}\n"
            )

        self.run_in_background(
            lambda: gene_density_profile(
                in_path, out_path, feature, bin_size, chr_path or None
            ),
            done,
        )