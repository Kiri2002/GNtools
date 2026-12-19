# merge_bam_region.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Merge BAM by Region Coverage: choose the best BAM per annotated region and
# assemble one merged, sorted BAM.

import os
import shutil
import subprocess

GENE_FEATURES = {"gene", "mrna", "transcript"}
SELECTION_MODES = ("BY_READS", "PARETO_SELECT_ONE",
                   "MERGE_TWO_PER_CRITERION")


def _samtools():
    path = shutil.which("samtools")
    if not path:
        raise ValueError("samtools was not found on PATH.")
    return path


def _run(command, check=True):
    result = subprocess.run(command, capture_output=True, text=True)
    if check and result.returncode != 0:
        raise ValueError(
            "samtools failed: " + (result.stderr or "").strip()
        )
    return result


def _ensure_index(bam_path):
    if os.path.isfile(bam_path + ".bai") or os.path.isfile(bam_path + ".csi"):
        return
    result = subprocess.run([_samtools(), "index", bam_path],
                            capture_output=True, text=True)
    if result.returncode != 0:
        raise ValueError(
            "Cannot index BAM (sort it first, or enable sorting on input): "
            + (result.stderr or "").strip()
        )


def chrom_lengths(bam_path):
    header = _run([_samtools(), "view", "-H", bam_path]).stdout
    lengths = {}
    for line in header.splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = dict(
            (field.split(":", 1) + ["", ""])[:2]
            for field in line.split("\t")[1:]
        )
        if "SN" in fields and "LN" in fields:
            try:
                lengths[fields["SN"]] = int(fields["LN"])
            except ValueError:
                continue
    return lengths


def parse_region_file(gff_path, interval, chrom_lengths_map):
    raw = []
    with open(gff_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            text = line.rstrip("\r\n")
            if not text or text.startswith("#"):
                continue
            columns = text.split("\t")
            if len(columns) < 5:
                continue
            if columns[2].strip().lower() not in GENE_FEATURES:
                continue
            try:
                start, end = int(columns[3]), int(columns[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            raw.append((columns[0], start, end))
    raw.sort(key=lambda item: (item[0], item[1]))
    merged = []
    for chromosome, start, end in raw:
        if merged and merged[-1][0] == chromosome and start <= merged[-1][2]:
            previous = merged[-1]
            merged[-1] = (chromosome, previous[1], max(previous[2], end))
        else:
            merged.append((chromosome, start, end))
    regions = []
    if merged:
        by_chromosome = {}
        for chromosome, start, end in merged:
            by_chromosome.setdefault(chromosome, []).append((start, end))
        non_gene = []
        for chromosome in sorted(chrom_lengths_map):
            length = chrom_lengths_map[chromosome]
            previous_end = 0
            for start, end in by_chromosome.get(chromosome, []):
                if previous_end + 1 <= start - 1:
                    gap_start, gap_end = previous_end + 1, start - 1
                    non_gene.extend(_chunk(chromosome, gap_start, gap_end,
                                           interval))
                previous_end = end
            if previous_end < length:
                non_gene.extend(_chunk(chromosome, previous_end + 1, length,
                                       interval))
        regions = [(chromosome, start, end, "gene_region")
                   for chromosome, start, end in merged]
        regions += [(chromosome, start, end, "non_gene_region")
                    for chromosome, start, end in non_gene]
    else:
        for chromosome in sorted(chrom_lengths_map):
            length = chrom_lengths_map[chromosome]
            regions.extend(
                (chromosome, start, end, "non_gene_region")
                for start, end in _chunk(chromosome, 1, length, interval)
            )
    regions.sort(key=lambda item: (item[0], item[1]))
    return regions


def _chunk(chromosome, start, end, interval):
    pieces = []
    if end < start:
        return pieces
    if end - start + 1 <= interval:
        return [(chromosome, start, end)]
    position = start
    while position <= end:
        piece_end = min(position + interval - 1, end)
        pieces.append((chromosome, position, piece_end))
        position = piece_end + 1
    return pieces


def _region_string(region):
    return f"{region[0]}:{region[1]}-{region[2]}"


def count_reads(bam_path, region):
    result = _run([_samtools(), "view", "-c", bam_path,
                   _region_string(region)])
    try:
        return int(result.stdout.strip())
    except ValueError:
        return 0


def _cigar_blocks(position, cigar):
    blocks = []
    if not cigar or cigar == "*":
        return [(position, position)]
    import re
    current = position
    for count, operator in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        length = int(count)
        if operator in "MD=X":
            blocks.append((current, current + length - 1))
            current += length
        elif operator == "N":
            current += length
    return blocks


def covered_bases(bam_path, region):
    result = _run([_samtools(), "view", bam_path, _region_string(region)])
    chromosome, region_start, region_end = region[0], region[1], region[2]
    intervals = []
    for line in result.stdout.splitlines():
        columns = line.split("\t")
        if len(columns) < 6 or columns[2] != chromosome:
            continue
        try:
            position = int(columns[3])
        except ValueError:
            continue
        for block_start, block_end in _cigar_blocks(position, columns[5]):
            start = max(block_start, region_start)
            end = min(block_end, region_end)
            if start <= end:
                intervals.append((start, end))
    intervals.sort()
    total = 0
    current_start = None
    current_end = None
    for start, end in intervals:
        if current_start is None:
            current_start, current_end = start, end
        elif start <= current_end + 1:
            current_end = max(current_end, end)
        else:
            total += current_end - current_start + 1
            current_start, current_end = start, end
    if current_start is not None:
        total += current_end - current_start + 1
    return total


def _choose(region, bams, read_counts, covered, mode):
    if mode == "BY_READS":
        best, best_reads = bams[0], -1
        for bam in bams:
            count = read_counts[bam].get(region, 0)
            if count > best_reads:
                best, best_reads = bam, count
        return [best]
    if mode == "MERGE_TWO_PER_CRITERION":
        best_reads, best_cov = bams[0], bams[0]
        max_reads, max_cov = -1, -1
        for bam in bams:
            reads = read_counts[bam].get(region, 0)
            cov = covered[bam].get(region, 0)
            if reads > max_reads:
                max_reads, best_reads = reads, bam
            if cov > max_cov:
                max_cov, best_cov = cov, bam
        if best_reads == best_cov:
            return [best_reads]
        return [best_reads, best_cov]
    # PARETO_SELECT_ONE: keep the non-dominated (reads, covered) points, then
    # pick the lexicographic best (covered, reads), like TBtools.
    front = []
    for a in bams:
        reads_a = read_counts[a].get(region, 0)
        cov_a = covered[a].get(region, 0)
        dominated = False
        for b in bams:
            if b == a:
                continue
            reads_b = read_counts[b].get(region, 0)
            cov_b = covered[b].get(region, 0)
            if reads_b >= reads_a and cov_b >= cov_a and (
                reads_b > reads_a or cov_b > cov_a
            ):
                dominated = True
                break
        if not dominated:
            front.append(a)
    if not front:
        return [bams[0]]
    best = front[0]
    best_cov = covered[best].get(region, 0)
    best_reads = read_counts[best].get(region, 0)
    for bam in front[1:]:
        cov = covered[bam].get(region, 0)
        reads = read_counts[bam].get(region, 0)
        if cov > best_cov or (cov == best_cov and reads > best_reads):
            best, best_cov, best_reads = bam, cov, reads
    return [best]


def _has_oversized_intron(cigar, max_intron):
    import re
    return any(
        operator == "N" and int(count) > max_intron
        for count, operator in re.findall(r"(\d+)([MIDNSHP=X])", cigar or "")
    )


def merge_bam_region(gff_path, bam_dir, out_dir, interval=5000,
                     threads=4, max_intron=100000, mode="BY_READS",
                     log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if mode not in SELECTION_MODES:
        raise ValueError(f"Unknown selection mode: {mode}")
    if not os.path.isfile(gff_path):
        raise ValueError(f"GFF file not found: {gff_path}")
    if not os.path.isdir(bam_dir):
        raise ValueError(f"BAM folder not found: {bam_dir}")
    bams = sorted(
        os.path.join(bam_dir, name) for name in os.listdir(bam_dir)
        if name.endswith(".bam")
    )
    if len(bams) < 2:
        raise ValueError("At least two BAM files are required.")
    os.makedirs(out_dir, exist_ok=True)
    for bam in bams:
        _ensure_index(bam)
    lengths = chrom_lengths(bams[0])
    if not lengths:
        raise ValueError("Could not read sequence lengths from the first BAM.")
    regions = parse_region_file(gff_path, int(interval), lengths)
    if not regions:
        raise ValueError("No regions could be built from the GFF.")
    with open(os.path.join(out_dir, "region.txt"), "w", encoding="utf-8",
              newline="\n") as writer:
        for region in regions:
            writer.write(f"{region[0]}\t{region[1]}\t{region[2]}\t{region[3]}\n")
    log(f"[MergeBAM] {len(regions)} region(s), {len(bams)} BAM(s)")

    read_counts = {}
    covered = {}
    for bam in bams:
        log(f"[MergeBAM] Counting {os.path.basename(bam)}")
        read_counts[bam] = {region: count_reads(bam, region)
                            for region in regions}
        if mode in ("PARETO_SELECT_ONE", "MERGE_TWO_PER_CRITERION"):
            covered[bam] = {region: covered_bases(bam, region)
                            for region in regions}
    chosen = [
        _choose(region, bams, read_counts, covered, mode)
        for region in regions
    ]

    assignments = []
    index = 0
    while index < len(regions):
        current = regions[index]
        chosen_set = set(chosen[index])
        end = current[2]
        next_index = index + 1
        while next_index < len(regions):
            candidate = regions[next_index]
            if candidate[0] != current[0]:
                break
            if set(chosen[next_index]) != chosen_set:
                break
            end = candidate[2]
            next_index += 1
        assignments.append(((current[0], current[1], end),
                            chosen[index]))
        index = next_index

    with open(os.path.join(out_dir, "merged_region.txt"), "w",
              encoding="utf-8", newline="\n") as writer:
        for region, bam_list in assignments:
            writer.write("\t".join(
                [region[0], str(region[1]), str(region[2])]
                + [os.path.abspath(bam) for bam in bam_list]
            ) + "\n")

    header = _run([_samtools(), "view", "-H", bams[0]]).stdout
    seen = set()
    merged_sam = os.path.join(out_dir, "merged.unsorted.sam")
    written = 0
    with open(merged_sam, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(header)
        for bam in bams:
            regions_for_bam = [
                region for region, bam_list in assignments if bam in bam_list
            ]
            for region in regions_for_bam:
                result = _run([_samtools(), "view", bam,
                               _region_string(region)])
                for line in result.stdout.splitlines():
                    columns = line.split("\t")
                    if len(columns) < 6:
                        continue
                    if _has_oversized_intron(columns[5], int(max_intron)):
                        continue
                    key = (columns[0], columns[2], columns[3])
                    if key in seen:
                        continue
                    seen.add(key)
                    writer.write(line + "\n")
                    written += 1
    merged_bam = os.path.join(out_dir, "merged.bam")
    merged_sorted = os.path.join(out_dir, "merged_sorted.bam")
    _run([_samtools(), "sort", "-o", merged_sorted, merged_sam])
    shutil.copyfile(merged_sorted, merged_bam)
    _run([_samtools(), "index", merged_sorted])
    try:
        os.unlink(merged_sam)
    except OSError:
        pass
    log(f"[MergeBAM] {len(assignments)} merged region(s), {written} read(s)")
    log(f"[MergeBAM] Wrote {merged_sorted}")
    return {
        "out_dir": out_dir, "regions": len(regions),
        "assignments": len(assignments), "reads": written,
        "merged_bam": merged_bam, "merged_sorted": merged_sorted,
        "region_txt": os.path.join(out_dir, "region.txt"),
        "merged_region_txt": os.path.join(out_dir, "merged_region.txt"),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class MergeBamRegionController(GxfPageController):
    def setup(self):
        self.gff_entry = self.builder.get_object("gff_entry")
        self.gff_btn = self.builder.get_object("gff_btn")
        self.bam_dir_entry = self.builder.get_object("bam_dir_entry")
        self.bam_dir_btn = self.builder.get_object("bam_dir_btn")
        self.out_dir_entry = self.builder.get_object("out_dir_entry")
        self.out_dir_btn = self.builder.get_object("out_dir_btn")
        self.interval_spin = self.builder.get_object("interval_spin")
        self.max_intron_spin = self.builder.get_object("max_intron_spin")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.mode_combo = self.builder.get_object("mode_combo")
        bind_file_chooser(self.gff_btn, self.gff_entry, self.window,
                          mode="open", title="Select GFF/GTF File")
        bind_file_chooser(self.bam_dir_btn, self.bam_dir_entry, self.window,
                          mode="folder", title="Select BAM Folder")
        bind_file_chooser(self.out_dir_btn, self.out_dir_entry, self.window,
                          mode="folder", title="Select Output Directory")
        for entry in (self.gff_entry, self.bam_dir_entry, self.out_dir_entry):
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
        gff = self.gff_entry.get_text().strip()
        bam_dir = self.bam_dir_entry.get_text().strip()
        out_dir = self.out_dir_entry.get_text().strip()
        if not gff or not os.path.isfile(gff):
            self._append_log("[MergeBAM] Error: select the GFF file.")
            return
        if not bam_dir or not os.path.isdir(bam_dir):
            self._append_log("[MergeBAM] Error: select the BAM folder.")
            return
        if not out_dir:
            out_dir = os.path.join(os.path.dirname(gff) or ".",
                                   "merge_bam_output")
        selected = self.mode_combo.get_selected()
        mode = SELECTION_MODES[selected if selected >= 0 else 0]
        self._append_log("[MergeBAM] Computing region coverage ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[MergeBAM] Error: {error}")
                self._set_result(f"# Merge BAM by Region Coverage\n\n"
                                 f"Error:\n{error}\n")
                return
            self._append_log("[MergeBAM] Done.")
            self._set_result(
                "# Merge BAM by Region Coverage\n"
                f"Regions: {stats['regions']}\n"
                f"Merged regions: {stats['assignments']}\n"
                f"Reads: {stats['reads']}\n"
                f"region.txt: {stats['region_txt']}\n"
                f"merged_region.txt: {stats['merged_region_txt']}\n"
                f"merged.bam: {stats['merged_bam']}\n"
                f"merged_sorted.bam: {stats['merged_sorted']}\n"
            )

        self.run_in_background(
            lambda: merge_bam_region(
                gff, bam_dir, out_dir,
                interval=int(self.interval_spin.get_value()),
                threads=int(self.threads_spin.get_value()),
                max_intron=int(self.max_intron_spin.get_value()),
                mode=mode, log=self._append_log,
            ),
            done,
        )
