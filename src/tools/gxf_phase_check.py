# gxf_phase_check.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Phase Check: validate and correct CDS phases, split corrected/problematic
# records and write the phase report. Mirrors TBtools GffCdsPhaseProcessor /
# PhaseValidator / PhaseReportWriter.

import os
import time

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import (  # noqa: E402
    GTF,
    detect_gxf_type,
    gtf_to_gff,
    iter_gxf,
    write_records,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

VALID = "VALID"
CORRECTED = "CORRECTED"
INVALID_LENGTH = "INVALID_LENGTH"
UNCORRECTABLE = "UNCORRECTABLE"


class _Cds:
    __slots__ = ("transcript_id", "chr", "start", "end", "strand", "phase",
                 "cds_id")

    def __init__(self, transcript_id, chr_id, start, end, strand, phase, cds_id):
        self.transcript_id = transcript_id
        self.chr = chr_id
        self.start = start
        self.end = end
        self.strand = strand
        self.phase = phase
        self.cds_id = cds_id

    def length(self):
        return self.end - self.start + 1

    def missing_phase(self):
        return self.phase == -1


class _Transcript:
    def __init__(self, transcript_id, strand):
        self.transcript_id = transcript_id
        self.strand = strand
        self.cds = []

    def ordered_cds(self):
        return sorted(
            self.cds,
            key=lambda item: item.start if self.strand == "+" else -item.end,
        )

    def total_length(self):
        return sum(item.length() for item in self.cds)


class _Result:
    __slots__ = ("transcript_id", "status", "problems", "corrections",
                 "total_length")

    def __init__(self, transcript_id, status, total_length):
        self.transcript_id = transcript_id
        self.status = status
        self.problems = []
        self.corrections = []
        self.total_length = total_length

    def problematic(self):
        return self.status in (INVALID_LENGTH, UNCORRECTABLE)

    def valid(self):
        return self.status in (VALID, CORRECTED)

    def status_description(self):
        if self.status == VALID:
            return "All CDS phases are correct"
        if self.status == CORRECTED:
            return "Phase errors corrected"
        if self.status == INVALID_LENGTH:
            return (f"Total CDS length ({self.total_length}) is not divisible "
                    f"by 3")
        return "Phase errors cannot be corrected"


def _expected_phases(cds_list):
    phases = []
    cumulative = 0
    for index, cds in enumerate(cds_list):
        if index == 0:
            phases.append(0)
        else:
            remainder = cumulative % 3
            phases.append(0 if remainder == 0 else 3 - remainder)
        cumulative += cds.length()
    return phases


def _validate(transcript):
    if not transcript.cds:
        result = _Result(transcript.transcript_id, INVALID_LENGTH, 0)
        result.problems.append("Transcript has no CDS features")
        return result
    total = transcript.total_length()
    if total % 3 != 0:
        result = _Result(transcript.transcript_id, INVALID_LENGTH, total)
        result.problems.append(
            f"Total CDS length ({total}) is not divisible by 3"
        )
        return result
    ordered = transcript.ordered_cds()
    expected = _expected_phases(ordered)
    result = _Result(transcript.transcript_id, VALID, total)
    has_errors = False
    for cds, want in zip(ordered, expected):
        if cds.missing_phase():
            has_errors = True
            result.problems.append(
                f"CDS {cds.cds_id}: missing phase information, expected {want} "
                f"(position {cds.start}-{cds.end})"
            )
            result.corrections.append(
                f"CDS {cds.cds_id}: set phase to {want} (was missing)"
            )
        elif cds.phase != want:
            has_errors = True
            result.problems.append(
                f"CDS {cds.cds_id}: expected phase {want}, found {cds.phase} "
                f"(position {cds.start}-{cds.end})"
            )
            result.corrections.append(
                f"CDS {cds.cds_id}: corrected phase from {cds.phase} to {want}"
            )
    if has_errors:
        result.status = CORRECTED
    return result


def _correct(transcript):
    result = _validate(transcript)
    if result.status != CORRECTED:
        return result
    ordered = transcript.ordered_cds()
    for cds, want in zip(ordered, _expected_phases(ordered)):
        cds.phase = want
    return result


def _parse_phase(value):
    if value is None or value == "." or not value.strip():
        return -1
    try:
        phase = int(value.strip())
    except ValueError:
        return -1
    return phase if 0 <= phase <= 2 else -1


def _strand(record):
    return record.strand[0] if record.strand[:1] in ("+", "-") else "+"


def _first(attributes, key):
    values = attributes.get(key)
    return values[0] if values else None


def _associated_transcript(record):
    feature = record.feature
    if feature in ("mRNA", "transcript"):
        return _first(record.attributes, "ID")
    if feature in (
        "CDS", "exon", "UTR", "five_prime_UTR", "three_prime_UTR",
        "5_prime_utr", "3_prime_utr", "start_codon", "stop_codon",
    ):
        return _first(record.attributes, "Parent")
    return None


def _cds_id(record):
    value = _first(record.attributes, "ID")
    if value:
        return value
    return f"{record.chr}:{record.start}-{record.end}"


def phase_check(in_path, out_dir):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    is_gtf = gxf_type == GTF
    transcripts = {}
    gene_to_transcripts = {}
    records = []
    for record in iter_gxf(in_path, gxf_type):
        if is_gtf:
            gtf_to_gff(record)
        records.append(record)
        if record.feature == "CDS":
            parent = _first(record.attributes, "Parent")
            if not parent:
                continue
            transcript = transcripts.get(parent)
            if transcript is None:
                transcript = _Transcript(parent, _strand(record))
                transcripts[parent] = transcript
            try:
                start = int(record.start)
                end = int(record.end)
            except ValueError:
                start = end = 0
            transcript.cds.append(
                _Cds(parent, record.chr, start, end, _strand(record),
                     _parse_phase(record.phase), _cds_id(record))
            )
        elif record.feature in ("mRNA", "transcript"):
            transcript_id = _first(record.attributes, "ID")
            gene_id = _first(record.attributes, "Parent")
            if transcript_id and gene_id:
                gene_to_transcripts.setdefault(gene_id, []).append(transcript_id)

    results = {tid: _correct(transcript) for tid, transcript in transcripts.items()}

    base = os.path.splitext(os.path.basename(in_path))[0]
    corrected_path = os.path.join(out_dir, base + "_corrected.gff3")
    problems_path = os.path.join(out_dir, base + "_problems.gff3")
    report_path = os.path.join(out_dir, base + "_report.txt")
    summary_path = os.path.join(out_dir, base + "_problematic_summary.txt")

    corrected_records = []
    problem_records = []
    for record in records:
        transcript_id = _associated_transcript(record)
        result = results.get(transcript_id) if transcript_id else None
        problematic = result is not None and result.problematic()
        if (record.feature == "CDS" and result is not None
                and result.status == CORRECTED):
            transcript = transcripts[transcript_id]
            target = _cds_id(record)
            for cds in transcript.ordered_cds():
                if cds.cds_id == target:
                    record.phase = str(cds.phase)
                    break
        if problematic:
            problem_records.append(record)
        else:
            corrected_records.append(record)

    write_records(corrected_path, corrected_records, gxf_type)
    write_records(problems_path, problem_records, gxf_type)
    _write_report(report_path, results)
    _write_summary(summary_path, results)

    valid = sum(1 for result in results.values() if result.valid())
    problematic_total = sum(
        1 for result in results.values() if result.problematic()
    )
    return {
        "type": gxf_type,
        "transcripts": len(results),
        "valid": valid,
        "problematic": problematic_total,
        "corrected": sum(
            1 for result in results.values() if result.status == CORRECTED
        ),
        "corrected_records": len(corrected_records),
        "problem_records": len(problem_records),
        "corrected_path": corrected_path,
        "problems_path": problems_path,
        "report_path": report_path,
        "summary_path": summary_path,
    }


def _write_report(path, results):
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    total = len(results)
    valid = sum(1 for r in results.values() if r.valid())
    problematic = sum(1 for r in results.values() if r.problematic())
    corrected = sum(1 for r in results.values() if r.status == CORRECTED)
    invalid = sum(1 for r in results.values() if r.status == INVALID_LENGTH)
    uncorrectable = sum(
        1 for r in results.values() if r.status == UNCORRECTABLE
    )
    with open(path, "w", encoding="utf-8") as writer:
        writer.write("# GFF3/GTF CDS Phase Correction Report\n")
        writer.write(f"# Generated on: {stamp}\n")
        writer.write(f"# Report File: {os.path.abspath(path)}\n")
        writer.write("\n")
        writer.write("## Summary Statistics\n")
        writer.write("======================\n\n")
        writer.write(f"Total Transcripts Processed: {total}\n")
        writer.write(f"Valid Transcripts: {valid} ({100.0 * valid / total:.2f}%)\n")
        writer.write(
            f"Problematic Transcripts: {problematic} "
            f"({100.0 * problematic / total:.2f}%)\n"
        )
        writer.write("\n")
        writer.write("Breakdown by Status:\n")
        writer.write(f"- Valid (no changes needed): {valid - corrected}\n")
        writer.write(f"- Corrected (phase errors fixed): {corrected}\n")
        writer.write(
            f"- Invalid Length (CDS length not divisible by 3): {invalid}\n"
        )
        writer.write(
            f"- Uncorrectable (phase errors could not be fixed): "
            f"{uncorrectable}\n"
        )
        writer.write("\n")
        writer.write("## Detailed Results\n")
        writer.write("===================\n\n")
        writer.write("### Problematic Transcripts\n")
        writer.write("----------------------------\n\n")
        found = False
        for result in results.values():
            if not result.problematic():
                continue
            found = True
            _write_details(writer, result)
            writer.write("\n")
        if not found:
            writer.write("No problematic transcripts found.\n\n")
        writer.write("### Corrected Transcripts\n")
        writer.write("-------------------------\n\n")
        found = False
        for result in results.values():
            if result.status != CORRECTED:
                continue
            found = True
            _write_details(writer, result)
            writer.write("\n")
        if not found:
            writer.write("No transcripts required phase corrections.\n\n")


def _write_details(writer, result):
    writer.write(f"Transcript ID: {result.transcript_id}\n")
    writer.write(f"Status: {result.status_description()}\n")
    writer.write(f"Total CDS Length: {result.total_length} bp\n")
    if result.problems:
        writer.write("Problems Found:\n")
        for problem in result.problems:
            writer.write(f"  - {problem}\n")
    if result.corrections:
        writer.write("Corrections Applied:\n")
        for correction in result.corrections:
            writer.write(f"  - {correction}\n")


def _write_summary(path, results):
    with open(path, "w", encoding="utf-8") as writer:
        writer.write("# Problematic Transcript IDs\n")
        writer.write("# One transcript ID per line\n")
        writer.write("# Format: TranscriptID\\tProblemDescription\n\n")
        for result in results.values():
            if not result.problematic():
                continue
            writer.write(
                f"{result.transcript_id}\t{result.status_description()}\n"
            )


class GxfPhaseCheckController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.output_entry = self.builder.get_object("output_dir_entry")
        self.output_btn = self.builder.get_object("output_dir_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="select_folder", title="Select Output Directory",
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
        out_dir = self.output_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[GXFPhase] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        if not out_dir:
            out_dir = os.path.dirname(in_path) or "."
        if not os.path.isdir(out_dir):
            self._append_log(
                f"[GXFPhase] Error: output directory not found: {out_dir}"
            )
            return

        self._append_log(f"[GXFPhase] Starting: {in_path} -> {out_dir}")
        self._append_log(
            "[GXFPhase] Corrected CDS phases go to <input>_corrected.gff3; "
            "problematic transcripts to <input>_problems.gff3."
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFPhase] Error: {error}")
                self._set_result(f"# GXF Phase Check\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFPhase] Finished: {stats['transcripts']} transcript(s), "
                f"{stats['valid']} valid, {stats['problematic']} problematic, "
                f"{stats['corrected']} corrected."
            )
            for key in (
                "corrected_path", "problems_path", "report_path", "summary_path"
            ):
                self._append_log(f"[GXFPhase] Output: {stats[key]}")
            self._set_result(
                "# GXF Phase Check\n"
                f"Input: {in_path}\n"
                f"Output directory: {out_dir}\n"
                f"Input format: {stats['type']}\n"
                f"Transcripts: {stats['transcripts']}\n"
                f"Valid: {stats['valid']}\n"
                f"Corrected: {stats['corrected']}\n"
                f"Problematic: {stats['problematic']}\n"
                f"Records written to _corrected: {stats['corrected_records']}\n"
                f"Records written to _problems: {stats['problem_records']}\n"
                "\nFiles:\n"
                f"  {stats['corrected_path']}\n"
                f"  {stats['problems_path']}\n"
                f"  {stats['report_path']}\n"
                f"  {stats['summary_path']}\n"
            )

        self.run_in_background(lambda: phase_check(in_path, out_dir), done)