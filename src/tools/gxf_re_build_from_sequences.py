# gxf_re_build_from_sequences.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Rough gene-structure reconstruction from mRNA (cDNA) and genome FASTA.
# The algorithm mirrors TBtools' BatchGffReconstructor (used by the
# "GXF Re-build from Sequences" page) so that both produce the same GFF3.

import os
import re
import subprocess
import tempfile
import threading
from dataclasses import dataclass, field

from Bio.Blast import NCBIXML

def reverse_complement(seq: str) -> str:
    """TBtools CommonNuc.RC: complement + reverse, unknown bases become N."""
    mapping = {"A": "T", "a": "t", "T": "A", "t": "a", "C": "G", "c": "g",
               "G": "C", "g": "c", "U": "A", "u": "a", "-": "-"}
    out = []
    for char in reversed(seq):
        mapped = mapping.get(char)
        if mapped is not None:
            out.append(mapped)
        elif char in " \t\r\n":
            continue
        elif char.islower():
            out.append("n")
        else:
            out.append("N")
    return "".join(out)


@dataclass
class _Record:
    seq_id: str
    seq_offset: int
    next_offset: int
    length: int
    bases_per_line: int
    line_width: int


class FastaIndex:
    """Lightweight FASTA index supporting 1-based inclusive subsequences.

    Reads are done straight from the file so genome files are never fully
    loaded into memory. A per-record fallback handles FASTA files whose
    sequence lines are not uniformly wrapped.
    """

    def __init__(self, path):
        self.path = path
        self.records = {}
        self._scan()

    def _scan(self):
        pending = None
        bases = 0
        bpl = None
        lw = None
        header = None
        seq_offset = 0

        def finalize(next_offset):
            if header is None:
                return
            seq_id = header.split()[0] if header.split() else ""
            if seq_id and seq_id not in self.records:
                self.records[seq_id] = _Record(
                    seq_id=seq_id,
                    seq_offset=seq_offset,
                    next_offset=next_offset,
                    length=bases,
                    bases_per_line=bpl or 1,
                    line_width=lw or 1,
                )

        with open(self.path, "rb") as handle:
            offset = 0
            while True:
                line = handle.readline()
                if not line:
                    break
                if line.startswith(b">"):
                    finalize(offset)
                    header = line[1:].strip().decode("utf-8", "replace")
                    bases = 0
                    bpl = None
                    lw = None
                    seq_offset = offset + len(line)
                else:
                    if header is not None:
                        stripped = line.rstrip(b"\r\n")
                        if bpl is None and stripped:
                            bpl = len(stripped)
                            lw = len(line)
                        bases += sum(
                            1 for byte in stripped if not chr(byte).isspace()
                        )
                offset += len(line)
            finalize(offset)

    def has(self, seq_id):
        return seq_id in self.records

    def length(self, seq_id):
        return self.records[seq_id].length

    def _read_record_bases(self, handle, record):
        handle.seek(record.seq_offset)
        raw = handle.read(record.next_offset - record.seq_offset)
        return re.sub(rb"\s+", b"", raw)

    def subseq(self, seq_id, start, end):
        """Return seq[start..end] with 1-based inclusive coordinates.

        Mirrors SeqExtracterAccordingFAindex.getOneFastaSubSeq: coordinates are
        swapped and the region reverse-complemented when start > end, and both
        ends are clamped to the sequence.
        """
        record = self.records.get(seq_id)
        if record is None:
            return ""
        is_rc = start > end
        if is_rc:
            start, end = end, start
        if start < 1:
            start = 1
        if end > record.length:
            end = record.length
        if start > record.length or start > end:
            return ""
        need = end - start + 1
        bpl = record.bases_per_line
        lw = record.line_width
        b0 = start - 1
        b1 = end - 1
        off0 = record.seq_offset + (b0 // bpl) * lw + (b0 % bpl)
        off1 = record.seq_offset + (b1 // bpl) * lw + (b1 % bpl)
        with open(self.path, "rb") as handle:
            handle.seek(off0)
            chunk = handle.read(max(off1 - off0 + 1 + lw, need + lw))
            bases = re.sub(rb"\s+", b"", chunk)
            if b">" in bases or len(bases) < need:
                bases = self._read_record_bases(handle, record)
            seq = bases[b0:b0 + need].decode("utf-8", "replace")
        if is_rc:
            return reverse_complement(seq)
        return seq

    def sequence(self, seq_id):
        record = self.records.get(seq_id)
        if record is None:
            return ""
        with open(self.path, "rb") as handle:
            bases = self._read_record_bases(handle, record)
        return bases.decode("utf-8", "replace")


@dataclass
class _Hsp:
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    length: int

    def sort_key(self):
        return (self.qstart, -(self.qend - self.qstart + 1))


@dataclass
class RebuildResult:
    queries: int = 0
    reconstructed: int = 0
    no_good: int = 0
    exons: int = 0
    warnings: list = field(default_factory=list)
    gff3_path: str = ""
    no_good_path: str = ""


def _blast_database(genome_path, work_dir):
    db_path = os.path.join(work_dir, "db")
    result = subprocess.run(
        [
            "makeblastdb",
            "-in", genome_path,
            "-dbtype", "nucl",
            "-out", db_path,
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            "makeblastdb failed:\n" + (result.stderr or result.stdout).strip()
        )
    return db_path


def _run_blastn(mrna_path, db_path, xml_path, max_pre_hits, threads):
    result = subprocess.run(
        [
            "blastn",
            "-query", mrna_path,
            "-db", db_path,
            "-outfmt", "5",
            "-out", xml_path,
            "-num_threads", str(threads),
            "-evalue", "10",
            "-max_target_seqs", str(max_pre_hits),
            "-ungapped",
            "-dust", "no",
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            "blastn failed:\n" + (result.stderr or result.stdout).strip()
        )


def _make_exon(chr_id, start, end, strand, exon_id, parent, info):
    return (
        f"{chr_id}\tTBtools\texon\t{start}\t{end}\t.\t{strand}\t.\t"
        f"ID=exon{exon_id};Parent={parent};Info={','.join(str(i) for i in info)}"
    )


def _query_seq(mrna_index, mrna_id):
    seq = mrna_index.sequence(mrna_id)
    return re.sub(r"\s+", "", seq).upper()


def reconstruct_gxf(
    mrna_path,
    genome_path,
    gff3_path,
    no_good_path,
    search_range=20000,
    max_pre_hits=10,
    threads=2,
    log=None,
    is_cancelled=None,
):
    """Reconstruct gene structures and write TBtools-compatible GFF3.

    Returns a RebuildResult with query/reconstructed/no-good/exon counts.
    """

    def emit(message):
        if log is not None:
            log(message)

    for label, path in (("DNA", genome_path), ("mRNA", mrna_path)):
        if not os.path.isfile(path):
            raise ValueError(f"Input {label} file not found: {path}")

    mrna_index = FastaIndex(mrna_path)
    genome_index = FastaIndex(genome_path)
    result = RebuildResult(gff3_path=gff3_path, no_good_path=no_good_path)

    work_dir = tempfile.mkdtemp(prefix="gntools_gxf_rebuild_")
    xml_path = os.path.join(work_dir, "blast.xml")
    try:
        emit("[GXFReBuild] Building BLAST database for the genome FASTA...")
        db_path = _blast_database(genome_path, work_dir)
        if is_cancelled is not None and is_cancelled():
            raise RuntimeError("Cancelled")
        emit(
            f"[GXFReBuild] Running blastn (max pre-hits {max_pre_hits}, "
            f"{threads} thread(s))..."
        )
        _run_blastn(mrna_path, db_path, xml_path, max_pre_hits, threads)
        emit("[GXFReBuild] Reconstructing gene structures...")

        gff_lines = ["##gff-version 3"]
        no_good_lines = []

        with open(xml_path, "rb") as handle:
            records = NCBIXML.parse(handle)
            for record in records:
                if is_cancelled is not None and is_cancelled():
                    raise RuntimeError("Cancelled")
                result.queries += 1
                query_def = getattr(record, "query", "") or ""
                query_len = int(record.query_length or 0)
                if not query_len:
                    no_good_lines.append(query_def)
                    result.no_good += 1
                    continue

                btr = []
                positive = [0] * query_len
                negative = [0] * query_len
                if record.alignments:
                    alignment = record.alignments[0]
                    for hsp in alignment.hsps:
                        item = _Hsp(
                            qstart=int(hsp.query_start),
                            qend=int(hsp.query_end),
                            sstart=int(hsp.sbjct_start),
                            send=int(hsp.sbjct_end),
                            evalue=float(hsp.expect),
                            bitscore=float(getattr(hsp, "bitscore", None) or getattr(hsp, "bits", 0) or 0),
                            length=int(hsp.align_length),
                        )
                        btr.append(item)
                        if item.send - item.sstart > 0:
                            for pos in range(item.qstart, item.qend):
                                if 0 <= pos < query_len:
                                    positive[pos] = 1
                        else:
                            for pos in range(item.qstart, item.qend):
                                if 0 <= pos < query_len:
                                    negative[pos] = 1

                if not btr:
                    emit(f"[GXFReBuild] No BLAST match: {query_def}")
                    no_good_lines.append(query_def)
                    result.no_good += 1
                    continue

                is_rc = sum(positive) < sum(negative)
                kept = [item for item in btr if (item.send < item.sstart) == is_rc]
                if not kept:
                    no_good_lines.append(query_def)
                    result.no_good += 1
                    continue

                best_start = kept[0].sstart
                kept = [
                    item for item in kept
                    if abs(item.sstart - best_start) <= search_range
                ]
                kept.sort(key=lambda item: item.sort_key())

                if not kept:
                    no_good_lines.append(query_def)
                    result.no_good += 1
                    continue

                mrna_id = re.split(r"\s+", query_def)[0]
                first_hit_def = (
                    record.alignments[0].hit_def if record.alignments else ""
                )
                genome_id = re.split(r"\s+", first_hit_def)[0]
                query_seq = _query_seq(mrna_index, mrna_id)
                if not query_seq:
                    emit(
                        f"[GXFReBuild] mRNA sequence not found for '{mrna_id}'"
                    )
                    no_good_lines.append(query_def)
                    result.no_good += 1
                    continue
                if len(query_seq) != query_len:
                    query_len = len(query_seq)

                exon_id = 0
                first = kept[0]

                if first.qstart > 1:
                    if is_rc:
                        start_seq = reverse_complement(
                            query_seq[: first.qstart - 1]
                        )
                        start_seq = re.sub(r"\s+", "", start_seq).upper()
                        subject = genome_index.subseq(
                            genome_id, first.sstart, first.sstart + search_range
                        )
                        subject = re.sub(r"\s+", "", subject).upper()
                        found = subject.find(start_seq)
                        if found <= 0:
                            no_good_lines.append(query_def)
                            result.no_good += 1
                        cur_pos = first.sstart + found + 1
                        gff_lines.append(
                            _make_exon(
                                genome_id, cur_pos, cur_pos + len(start_seq),
                                "-", exon_id, mrna_id,
                                [1, first.qstart - 1],
                            )
                        )
                        exon_id += 1
                        result.exons += 1
                    else:
                        start_seq = query_seq[: first.qstart - 1]
                        subject = genome_index.subseq(
                            genome_id,
                            first.sstart - search_range,
                            first.sstart - 1,
                        )
                        subject = re.sub(r"\s+", "", subject).upper()
                        max_k = 0
                        cur_k = 0
                        while cur_k != -1:
                            max_k = cur_k
                            cur_k = subject.find(start_seq, cur_k + 1)
                        # TBtools writes the ID whenever the loop exhausts
                        # (cur_k is always -1 here); kept for compatibility.
                        if cur_k <= 0:
                            no_good_lines.append(query_def)
                            result.no_good += 1
                        max_k = max_k + first.sstart - search_range
                        gff_lines.append(
                            _make_exon(
                                genome_id, max_k + 1,
                                max_k + first.qstart - 1, "+", exon_id,
                                mrna_id, [1, first.qstart - 1],
                            )
                        )
                        exon_id += 1
                        result.exons += 1

                included = []
                used = [0, 0]
                cur_index = 1
                while cur_index < len(kept):
                    pre_index = used[-1]
                    pre_pre_index = used[-2]
                    pre = kept[pre_index]
                    pre_pre = kept[pre_pre_index]
                    cur = kept[cur_index]

                    if pre.qend >= cur.qend:
                        included.append(cur_index)
                        cur_index += 1
                        continue
                    if (
                        cur_index < len(kept) - 1
                        and pre.qend + 1 >= kept[cur_index + 1].qstart
                        and kept[cur_index + 1].qend > cur.qend
                    ):
                        included.append(cur_index)
                        cur_index += 1
                        continue
                    if (
                        pre_index > 1
                        and pre_pre.qend > cur.qstart
                        and pre.qend < cur.qend
                    ):
                        included.append(pre_index)
                        used.pop()
                        cur_index -= 1
                        continue
                    if cur.qstart < pre.qstart and pre.qend < cur.qend:
                        included.append(pre_index)
                        used.pop()
                        cur_index -= 1
                        continue
                    if not is_rc:
                        if abs(pre.send - cur.sstart) > search_range:
                            included.append(cur_index)
                            cur_index += 1
                            continue
                    else:
                        if abs(pre.sstart - cur.send) > search_range:
                            included.append(cur_index)
                            cur_index += 1
                            continue
                    if pre.qend >= cur.qstart:
                        step = pre.qend - cur.qstart + 1
                        if pre.evalue < cur.evalue:
                            cur.qstart += step
                            if not is_rc:
                                cur.sstart += step
                            else:
                                cur.sstart -= step
                        else:
                            pre.qend -= step
                            if not is_rc:
                                pre.send -= step
                            else:
                                pre.send += step
                    elif pre.qend < cur.qstart - 1:
                        search_seq = query_seq[pre.qend: cur.qstart]
                        if is_rc:
                            search_seq = reverse_complement(search_seq)
                            search_seq = re.sub(r"\s+", "", search_seq).upper()
                        subject = genome_index.subseq(
                            genome_id, pre.send, cur.sstart - 1
                        )
                        subject = re.sub(r"\s+", "", subject).upper()
                        found = subject.find(search_seq)
                        cur_start = found + pre.send + 1
                        strand = "-" if is_rc else "+"
                        gff_lines.append(
                            _make_exon(
                                genome_id, cur_start + 1,
                                cur_start + len(search_seq) - 1, strand,
                                exon_id, mrna_id,
                                [pre.qend + 1, cur.qstart - 1],
                            )
                        )
                        exon_id += 1
                        result.exons += 1
                    used.append(cur_index)
                    cur_index += 1

                included_set = set(included)
                clean = [
                    item for idx, item in enumerate(kept) if idx not in included_set
                ]
                if not clean:
                    no_good_lines.append(query_def)
                    result.no_good += 1
                    continue

                for item in clean:
                    if is_rc:
                        gff_lines.append(
                            _make_exon(
                                genome_id, item.send, item.sstart, "-",
                                exon_id, mrna_id, [item.qstart, item.qend],
                            )
                        )
                    else:
                        gff_lines.append(
                            _make_exon(
                                genome_id, item.sstart, item.send, "+",
                                exon_id, mrna_id, [item.qstart, item.qend],
                            )
                        )
                    exon_id += 1
                    result.exons += 1

                last = clean[-1]
                if last.qend < len(query_seq):
                    if is_rc:
                        end_seq = reverse_complement(query_seq[last.qend:])
                        end_seq = re.sub(r"\s+", "", end_seq).upper()
                        subject = genome_index.subseq(
                            genome_id, last.send - search_range, last.send
                        )
                        subject = re.sub(r"\s+", "", subject).upper()
                        found = subject.find(end_seq)
                        if found == -1:
                            emit(
                                f"[GXFReBuild] Warning: query '{mrna_id}' and "
                                f"genome '{genome_id}' do not match at the 3' end."
                            )
                            found = 100
                            no_good_lines.append(query_def)
                            result.no_good += 1
                        end_pos = found + last.send - search_range
                        gff_lines.append(
                            _make_exon(
                                genome_id, end_pos + 1,
                                end_pos + len(end_seq), "-", exon_id,
                                mrna_id, [last.qend + 1, len(query_seq)],
                            )
                        )
                    else:
                        end_seq = query_seq[last.qend:]
                        subject = genome_index.subseq(
                            genome_id, last.send, last.send + search_range
                        )
                        subject = re.sub(r"\s+", "", subject).upper()
                        found = subject.find(end_seq)
                        if found == -1:
                            emit(
                                f"[GXFReBuild] Warning: query '{mrna_id}' and "
                                f"genome '{genome_id}' do not match at the 3' end."
                            )
                            found = 100
                            no_good_lines.append(query_def)
                            result.no_good += 1
                        end_pos = found + last.send
                        gff_lines.append(
                            _make_exon(
                                genome_id, end_pos,
                                end_pos + len(end_seq), "+", exon_id,
                                mrna_id, [last.qend + 1, len(query_seq)],
                            )
                        )
                    exon_id += 1
                    result.exons += 1

                result.reconstructed += 1

        with open(gff3_path, "w", encoding="utf-8") as handle:
            handle.write("\n".join(gff_lines) + "\n")
        with open(no_good_path, "w", encoding="utf-8") as handle:
            for line in no_good_lines:
                handle.write(line + "\n")
    finally:
        for name in os.listdir(work_dir):
            try:
                os.remove(os.path.join(work_dir, name))
            except OSError:
                pass
        try:
            os.rmdir(work_dir)
        except OSError:
            pass

    return result

# ==================== GTK page controller ====================

PREVIEW_LIMIT = 1_000_000

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.widgets import bind_file_chooser  # noqa: E402


def _format_preview(text):
    if len(text) > PREVIEW_LIMIT:
        return (
            text[:PREVIEW_LIMIT]
            + "\n# ... Result truncated at 1,000,000 characters. "
            "Set an output file to save the full content.\n"
        )
    return text


class GxfReBuildFromSequencesController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.mrna_entry = builder.get_object("mrna_entry")
        self.mrna_browse_btn = builder.get_object("mrna_browse_btn")
        self.dna_entry = builder.get_object("dna_entry")
        self.dna_browse_btn = builder.get_object("dna_browse_btn")
        self.output_gff3_entry = builder.get_object("output_gff3_entry")
        self.output_gff3_btn = builder.get_object("output_gff3_btn")
        self.output_nogood_entry = builder.get_object("output_nogood_entry")
        self.output_nogood_btn = builder.get_object("output_nogood_btn")
        self.search_range_entry = builder.get_object("search_range_entry")
        self.max_pre_hits_entry = builder.get_object("max_pre_hits_entry")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._busy = False
        self._temp_dir = None
        self._connect_signals()
        self._setup_dnd()

    # ---------- Signals ----------
    def _connect_signals(self):
        bind_file_chooser(
            self.mrna_browse_btn,
            self.mrna_entry,
            self.window,
            mode="open",
            title="Select Input mRNA Fasta File",
        )
        bind_file_chooser(
            self.dna_browse_btn,
            self.dna_entry,
            self.window,
            mode="open",
            title="Select Input DNA Fasta File",
        )
        bind_file_chooser(
            self.output_gff3_btn,
            self.output_gff3_entry,
            self.window,
            mode="save",
            title="Save Output GFF3 File",
        )
        bind_file_chooser(
            self.output_nogood_btn,
            self.output_nogood_entry,
            self.window,
            mode="save",
            title="Save Not Good ID File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        for entry, is_output in (
            (self.mrna_entry, False),
            (self.dna_entry, False),
            (self.output_gff3_entry, True),
            (self.output_nogood_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry, is_output)
            entry.add_controller(target)

    def _on_entry_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if os.path.isdir(path):
            if not is_output:
                return False
            entry.set_text(path)
        else:
            entry.set_text(path)
        return True

    # ---------- Helpers ----------
    def _append_log(self, text):
        def update():
            buf = self.log_textview.get_buffer()
            buf.insert(buf.get_end_iter(), text + "\n")
            mark = buf.create_mark(None, buf.get_end_iter(), False)
            self.log_textview.scroll_mark_onscreen(mark)

        GLib.idle_add(update)

    def _set_result(self, text):
        def update():
            self.result_textview.get_buffer().set_text(text)

        GLib.idle_add(update)

    def _start_pulse(self):
        self.progress_bar.set_fraction(0.0)

        def pulse():
            self.progress_bar.pulse()
            return True

        self._pulse_id = GLib.timeout_add(100, pulse)

    def _stop_pulse(self):
        if self._pulse_id is not None:
            GLib.source_remove(self._pulse_id)
            self._pulse_id = None
        self.progress_bar.set_fraction(0.0)

    def _resolve_output(self, entry, default_name):
        text = entry.get_text().strip()
        if not text:
            return None
        if os.path.isdir(text):
            return os.path.join(text, default_name)
        return text

    def _make_inline_path(self, default_name):
        if self._temp_dir is None:
            self._temp_dir = tempfile.mkdtemp(prefix="gntools_gxf_rebuild_out_")
        return os.path.join(self._temp_dir, default_name)

    def _cleanup_inline(self, paths):
        for path in paths:
            if not path:
                continue
            try:
                os.remove(path)
            except OSError:
                pass
        if self._temp_dir is not None:
            try:
                os.rmdir(self._temp_dir)
            except OSError:
                pass
            self._temp_dir = None

    @staticmethod
    def _read_text(path):
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                return handle.read()
        except OSError:
            return ""

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        if self._busy:
            return
        mrna_path = self.mrna_entry.get_text().strip()
        dna_path = self.dna_entry.get_text().strip()
        if not mrna_path or not os.path.isfile(mrna_path):
            self._append_log(
                f"[GXFReBuild] Error: mRNA FASTA file not found: "
                f"{mrna_path or '(not set)'}"
            )
            return
        if not dna_path or not os.path.isfile(dna_path):
            self._append_log(
                f"[GXFReBuild] Error: DNA FASTA file not found: "
                f"{dna_path or '(not set)'}"
            )
            return
        try:
            search_range = int(self.search_range_entry.get_text().strip())
            if search_range <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                "[GXFReBuild] Error: Search Range must be a positive integer."
            )
            return
        try:
            max_pre_hits = int(self.max_pre_hits_entry.get_text().strip())
            if max_pre_hits <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                "[GXFReBuild] Error: Max Pre Hits must be a positive integer."
            )
            return

        stem = os.path.splitext(os.path.basename(mrna_path))[0]
        gff3_name = f"{stem}.rebuilt.gff3"
        nogood_name = f"{stem}.noGoodIDs.txt"
        gff3_path = self._resolve_output(self.output_gff3_entry, gff3_name)
        nogood_path = self._resolve_output(self.output_nogood_entry, nogood_name)
        gff3_inline = gff3_path is None
        nogood_inline = nogood_path is None
        if gff3_inline:
            gff3_path = self._make_inline_path(gff3_name)
        if nogood_inline:
            nogood_path = self._make_inline_path(nogood_name)

        self._busy = True
        btn.set_sensitive(False)
        self._start_pulse()
        self._append_log(
            f"[GXFReBuild] Starting: mRNA={mrna_path} genome={dna_path}"
        )
        self._append_log(
            f"[GXFReBuild] Options: Search Range={search_range}, "
            f"Max Pre Hits={max_pre_hits}"
        )

        def on_task_done(result, error):
            self._stop_pulse()
            btn.set_sensitive(True)
            self._busy = False
            if error is not None:
                self._append_log(f"[GXFReBuild] Error: {error}")
                self._set_result(f"# GXF Re-build from Sequences\n\nError:\n{error}\n")
                self._cleanup_inline(
                    [gff3_path if gff3_inline else None,
                     nogood_path if nogood_inline else None]
                )
                return

            gff3_text = self._read_text(gff3_path) if gff3_inline else ""
            nogood_text = self._read_text(nogood_path) if nogood_inline else ""
            lines = [
                "# GXF Re-build from Sequences",
                f"Queries: {result.queries}",
                f"Reconstructed: {result.reconstructed}",
                f"Not good IDs: {result.no_good}",
                f"Exon records: {result.exons}",
                "",
                f"mRNA input: {mrna_path}",
                f"Genome input: {dna_path}",
                f"GFF3 output: {gff3_path if not gff3_inline else '(Result tab only)'}",
                f"Not good ID output: "
                f"{nogood_path if not nogood_inline else '(Result tab only)'}",
            ]
            if gff3_inline or nogood_inline:
                lines.append("")
                lines.append("Note: TBtools also reports genes whose ends were "
                             "extended as 'not good'; the list follows its rule "
                             "exactly.")
            if gff3_inline:
                lines.extend(
                    ["", "--- Reconstructed GFF3 ---", _format_preview(gff3_text)]
                )
            if nogood_inline:
                lines.extend(
                    ["", "--- Not good IDs ---", _format_preview(nogood_text)]
                )
            self._set_result("\n".join(lines) + "\n")
            self._append_log(
                f"[GXFReBuild] Finished: {result.reconstructed} reconstructed, "
                f"{result.no_good} not good, {result.exons} exon record(s)."
            )
            if not gff3_inline:
                self._append_log(f"[GXFReBuild] GFF3 written to: {gff3_path}")
            if not nogood_inline:
                self._append_log(
                    f"[GXFReBuild] Not good IDs written to: {nogood_path}"
                )
            self._cleanup_inline(
                [gff3_path if gff3_inline else None,
                 nogood_path if nogood_inline else None]
            )

        def worker():
            try:
                result = reconstruct_gxf(
                    mrna_path,
                    dna_path,
                    gff3_path,
                    nogood_path,
                    search_range=search_range,
                    max_pre_hits=max_pre_hits,
                    threads=2,
                    log=self._append_log,
                )
            except Exception as exc:  # noqa: BLE001 - reported in the UI
                GLib.idle_add(on_task_done, None, str(exc))
                return
            GLib.idle_add(on_task_done, result, None)

        threading.Thread(target=worker, daemon=True).start()
