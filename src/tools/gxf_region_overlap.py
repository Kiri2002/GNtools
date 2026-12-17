# gxf_region_overlap.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Region Overlap: keep annotation records (and their descendants) that
# overlap supplied regions. Mirrors TBtools GXFOverlaper/GXFproto, including
# its hierarchy-ordered output and "# <region line>" comment markers.

import os

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import GTF, detect_gxf_type, gtf_to_gff, iter_gxf  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

ROOT = "TBtools_Root"


class _Region:
    __slots__ = ("start", "end", "strand", "original")

    def __init__(self, start, end, strand, original):
        self.start = start
        self.end = end
        self.strand = strand
        self.original = original


def parse_regions(text, extend=0):
    chr2regions = {}
    for line in text.splitlines():
        if line == "":
            continue
        columns = line.split("\t", 5)
        if len(columns) < 4:
            continue
        chr_id = columns[0]
        strand = columns[1]
        start = int(columns[2])
        end = int(columns[3])
        # TBtools overwrites the swapped values, so the extension always uses
        # the raw start/end from the file.
        region = _Region(start - extend, end + extend, strand, line)
        chr2regions.setdefault(chr_id, []).append(region)
    return chr2regions


def overlap_gxf(in_path, region_text, out_path, extend=2000, ignore_strand=False):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    is_gtf = gxf_type == GTF
    chr2regions = parse_regions(region_text, extend)

    id2record = {}
    parent2children = {}
    fix_count = 0
    fake_id = 1
    order = []
    for record in iter_gxf(in_path, gxf_type):
        converted = record.copy()
        if is_gtf:
            gtf_to_gff(converted)
        ids = converted.attributes.get("ID")
        child_ids = []
        if ids:
            for value in ids:
                child_id = value
                if child_id in id2record:
                    child_id = value + str(fix_count)
                    fix_count += 1
                child_ids.append(child_id)
                id2record[child_id] = (record.original, converted)
        else:
            child_id = f"TBtool_ID.{fake_id}"
            fake_id += 1
            child_ids = [child_id]
            id2record[child_id] = (record.original, converted)
        parents = converted.attributes.get("Parent")
        if not parents:
            parents = converted.attributes.get("Derives_from")
        if parents:
            parent = parents[0]
        else:
            parent = ROOT
        parent2children.setdefault(parent, []).extend(child_ids)
        order.append(child_ids)

    all_children = set()
    for children in parent2children.values():
        all_children.update(children)

    writer = open(out_path, "w", encoding="utf-8")
    state = {"printed": 0, "selected": 0}

    def matches(record):
        if record.feature in ("chromosome", "polypeptide"):
            return False
        regions = chr2regions.get(record.chr)
        if not regions:
            return False
        cur_start = int(record.start)
        cur_end = int(record.end)
        if cur_start > cur_end:
            cur_start, cur_end = cur_end, cur_start
        for region in regions:
            if not ignore_strand and region.strand != record.strand:
                continue
            if region.end < cur_start or region.start > cur_end:
                continue
            writer.write("# " + region.original + "\n")
            return True
        return False

    def recurse(parent, print_or_not):
        if parent != ROOT and parent in id2record:
            original, record = id2record[parent]
            if print_or_not or matches(record):
                print_or_not = True
                writer.write(original + "\n")
                state["printed"] += 1
                state["selected"] += 1
        if parent in parent2children:
            seen = set()
            for child in parent2children[parent]:
                entry = id2record.get(child)
                if entry is None:
                    continue
                if entry[0] in seen:
                    continue
                seen.add(entry[0])
                recurse(child, print_or_not)

    for parent in list(parent2children.keys()):
        if parent in all_children:
            continue
        recurse(parent, False)

    writer.close()
    return {
        "type": gxf_type,
        "records": state["printed"],
        "regions": sum(len(value) for value in chr2regions.values()),
        "chr": len(chr2regions),
    }


class GxfRegionOverlapController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.region_notebook = self.builder.get_object("region_notebook")
        self.region_entry = self.builder.get_object("region_file_entry")
        self.region_btn = self.builder.get_object("region_file_btn")
        self.region_textview = self.builder.get_object("region_textview")
        self.extend_entry = self.builder.get_object("extend_entry")
        self.ignore_strand_check = self.builder.get_object("ignore_strand_check")
        self.output_entry = self.builder.get_object("output_gxf_entry")
        self.output_btn = self.builder.get_object("output_gxf_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.region_btn, self.region_entry, self.window,
            mode="open", title="Select Region File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Overlapping GXF File",
        )
        for entry, is_output in (
            (self.input_entry, False),
            (self.region_entry, False),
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
                f"[GXFOverlap] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        try:
            extend = int(self.extend_entry.get_text().strip())
            if extend < 0:
                raise ValueError
        except ValueError:
            self._append_log(
                "[GXFOverlap] Error: Extend Length must be a non-negative integer."
            )
            return
        buffer = self.region_textview.get_buffer()
        pasted = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        if pasted.strip():
            region_text = pasted
            region_source = "paste"
        else:
            region_path = self.region_entry.get_text().strip()
            if not region_path or not os.path.isfile(region_path):
                self._append_log(
                    f"[GXFOverlap] Error: region file not found: "
                    f"{region_path or '(not set)'}"
                )
                return
            try:
                with open(region_path, "r", encoding="utf-8", errors="replace") as handle:
                    region_text = handle.read()
            except OSError as exc:
                self._append_log(f"[GXFOverlap] Error: {exc}")
                return
            region_source = region_path
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0] + ".overlapping.gxf",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0] + ".overlapping.gxf",
            )

        ignore_strand = self.ignore_strand_check.get_active()
        self._append_log(f"[GXFOverlap] Starting: {in_path} -> {out_path}")
        self._append_log(
            f"[GXFOverlap] Regions: {region_source}, extend {extend}, "
            f"ignore strand: {ignore_strand}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFOverlap] Error: {error}")
                self._set_result(f"# GXF Region Overlap\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFOverlap] Finished: {stats['records']} record(s) written "
                f"from {stats['regions']} region(s) on {stats['chr']} "
                f"chromosome(s)."
            )
            self._append_log(f"[GXFOverlap] Output: {out_path}")
            self._set_result(
                "# GXF Region Overlap\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Input format: {stats['type']}\n"
                f"Regions: {stats['regions']} on {stats['chr']} chromosome(s)\n"
                f"Extend length: {extend}\n"
                f"Ignore strand: {ignore_strand}\n"
                f"Records written: {stats['records']}\n"
            )

        self.run_in_background(
            lambda: overlap_gxf(
                in_path, region_text, out_path,
                extend=extend, ignore_strand=ignore_strand,
            ),
            done,
        )