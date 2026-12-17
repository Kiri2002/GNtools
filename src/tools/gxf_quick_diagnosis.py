# gxf_quick_diagnosis.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GXF Quick Diagnosis: report transcripts with CDS phase problems, unusual CDS
# lengths or excessive UTR fractions. Ports TBtools GsaQuickDiagnosis,
# Gff3PhaseValidator and Gff3LengthAnomalyChecker for the phase/length checks
# (the optional CPC2 coding-potential step is not ported).

import os
import re

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_io import (  # noqa: E402
    GTF,
    detect_gxf_type,
    gtf_to_gff,
    iter_gxf,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

MIN_CDS_NT = 90
MAX_CDS_NT = 10500
UTR5_FRAC_MAX = 0.15
UTR3_FRAC_MAX = 0.3

_UTR5 = {"five_prime_utr", "five_prime_utr_region", "5'utr"}
_UTR3 = {"three_prime_utr", "three_prime_utr_region", "3'utr"}


class _Agg:
    __slots__ = ("id", "cds", "utr5", "utr3", "trans_start", "trans_end",
                 "min_span", "max_span")

    def __init__(self, trans_id):
        self.id = trans_id
        self.cds = 0
        self.utr5 = 0
        self.utr3 = 0
        self.trans_start = None
        self.trans_end = None
        self.min_span = None
        self.max_span = None

    def update_span(self, start, end):
        if self.min_span is None or start < self.min_span:
            self.min_span = start
        if self.max_span is None or end > self.max_span:
            self.max_span = end

    def transcript_len(self):
        if (self.trans_start is not None and self.trans_end is not None
                and self.trans_end >= self.trans_start):
            return self.trans_end - self.trans_start + 1
        if (self.min_span is not None and self.max_span is not None
                and self.max_span >= self.min_span):
            return self.max_span - self.min_span + 1
        return -1


def _first_attr(attributes, key):
    values = attributes.get(key)
    if not values:
        return None
    value = values[0].strip()
    return value.split(",")[0] if value else None


def _phase_issues(records):
    issues = []
    parent_to_cds = {}
    for record in records:
        if record.feature.lower() != "cds":
            continue
        parent = _first_attr(record.attributes, "Parent")
        if not parent:
            issues.append((None, "Missing Parent attribute"))
            continue
        try:
            start = int(record.start)
            end = int(record.end)
        except ValueError:
            issues.append(
                (parent, f"Invalid start/end: {record.start}-{record.end}")
            )
            continue
        if start <= 0 or end <= 0 or end < start:
            issues.append(
                (parent, f"Invalid start/end: {record.start}-{record.end}")
            )
            continue
        if record.strand not in ("+", "-"):
            issues.append((parent, f"Invalid strand: {record.strand}"))
            continue
        phase = record.phase
        if phase not in ("0", "1", "2"):
            issues.append((parent, f"Invalid phase: {phase}"))
            continue
        parent_to_cds.setdefault(parent, []).append(
            (start, end, record.strand, int(phase))
        )

    for parent, cds_list in parent_to_cds.items():
        strand = cds_list[0][2]
        cds_list.sort(key=lambda item: item[0], reverse=(strand == "-"))
        cum = 0
        for start, end, _strand, phase in cds_list:
            expected = (3 - cum % 3) % 3
            if phase != expected:
                issues.append(
                    (parent, f"Phase={phase} but expected={expected}, "
                             f"cumLen={cum}")
                )
            cum += max(0, end - start + 1)
        if cum % 3 != 0:
            issues.append(
                (parent, f"Total CDS length not multiple of 3: {cum}")
            )
    return issues


def _length_issues(records, relax):
    id_to_agg = {}
    for record in records:
        try:
            start = int(record.start)
            end = int(record.end)
        except ValueError:
            continue
        if start <= 0 or end <= 0 or end < start:
            continue
        type_lc = record.feature.lower()
        if type_lc in ("mrna", "transcript"):
            trans_id = _first_attr(record.attributes, "ID")
            if not trans_id:
                continue
            agg = id_to_agg.setdefault(trans_id, _Agg(trans_id))
            agg.trans_start = start
            agg.trans_end = end
            agg.update_span(start, end)
            continue
        parents = record.attributes.get("Parent") or []
        if not parents:
            continue
        for parent in parents:
            parent = parent.strip()
            if not parent:
                continue
            agg = id_to_agg.setdefault(parent, _Agg(parent))
            agg.update_span(start, end)
            if type_lc == "cds":
                agg.cds += end - start + 1
            elif type_lc in _UTR5:
                agg.utr5 += end - start + 1
            elif type_lc in _UTR3:
                agg.utr3 += end - start + 1

    utr5_max = UTR5_FRAC_MAX * (1.0 + max(0.0, relax))
    utr3_max = UTR3_FRAC_MAX * (1.0 + max(0.0, relax))
    issues = []
    for agg in id_to_agg.values():
        if 0 < agg.cds < MIN_CDS_NT:
            issues.append(
                (agg.id, f"CDS too short: {agg.cds} nt (< {MIN_CDS_NT})")
            )
        if agg.cds > MAX_CDS_NT:
            issues.append(
                (agg.id, f"CDS too long: {agg.cds} nt (> {MAX_CDS_NT})")
            )
        tlen = agg.transcript_len()
        if tlen <= 0:
            continue
        if agg.utr5 > 0 and agg.utr5 / tlen > utr5_max:
            issues.append(
                (
                    agg.id,
                    f"5'UTR fraction {100.0 * agg.utr5 / tlen:.2f}% exceeds "
                    f"{100.0 * utr5_max:.2f}% (utr5={agg.utr5}, "
                    f"transcript={tlen})",
                )
            )
        if agg.utr3 > 0 and agg.utr3 / tlen > utr3_max:
            issues.append(
                (
                    agg.id,
                    f"3'UTR fraction {100.0 * agg.utr3 / tlen:.2f}% exceeds "
                    f"{100.0 * utr3_max:.2f}% (utr3={agg.utr3}, "
                    f"transcript={tlen})",
                )
            )
    issues.sort(key=lambda item: item[0])
    return issues


def _short_problem(message):
    if "Invalid phase: ." in message:
        return "NO PHASE"
    if "Phase=" in message:
        return "INVALID PHASE"
    if "CDS" in message:
        return "CDS"
    if "5'UTR" in message:
        return "5'UTR"
    if "3'UTR" in message:
        return "3'UTR"
    return message


def diagnose_gxf(in_path, out_path, check_utr=False, relax=0.5):
    gxf_type = detect_gxf_type(in_path)
    if gxf_type is None:
        raise ValueError(
            "Cannot decide whether the input file is GFF3 or GTF format."
        )
    records = []
    for record in iter_gxf(in_path, gxf_type):
        if gxf_type == GTF:
            gtf_to_gff(record)
        records.append(record)

    problems = {}
    order = []
    for trans_id, message in _length_issues(records, relax):
        if not check_utr and "UTR fraction" in message:
            continue
        if trans_id not in problems:
            problems[trans_id] = []
            order.append(trans_id)
        problems[trans_id].append(message)
    for trans_id, message in _phase_issues(records):
        if trans_id not in problems:
            problems[trans_id] = []
            order.append(trans_id)
        problems[trans_id].append(message)

    with open(out_path, "w", encoding="utf-8") as writer:
        writer.write(
            f"#Found totally {len(problems)} transcripts with potential "
            f"annotation issues.\n"
        )
        for trans_id in order:
            text = "".join(
                _short_problem(message) + ";"
                for message in problems[trans_id]
            )
            writer.write(f"{trans_id}\t{text}\n")
    return {
        "type": gxf_type,
        "transcripts": len(problems),
        "issues": sum(len(value) for value in problems.values()),
    }


class GxfQuickDiagnosisController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_gxf_entry")
        self.input_btn = self.builder.get_object("input_gxf_btn")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")
        self.check_utr_check = self.builder.get_object("check_utr_check")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Input GFF3/GTF File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Diagnosis Table",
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
                f"[GXFDiagnosis] Error: input GXF file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        check_utr = self.check_utr_check.get_active()
        if not out_path:
            out_path = os.path.join(
                os.path.dirname(in_path) or ".",
                os.path.splitext(os.path.basename(in_path))[0]
                + ".diagnosis.xls",
            )
        elif os.path.isdir(out_path):
            out_path = os.path.join(
                out_path,
                os.path.splitext(os.path.basename(in_path))[0]
                + ".diagnosis.xls",
            )

        self._append_log(f"[GXFDiagnosis] Starting: {in_path} -> {out_path}")
        self._append_log(f"[GXFDiagnosis] Check UTR fractions: {check_utr}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GXFDiagnosis] Error: {error}")
                self._set_result(f"# GXF Quick Diagnosis\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GXFDiagnosis] Finished: {stats['transcripts']} transcript(s) "
                f"with {stats['issues']} issue(s)."
            )
            self._append_log(f"[GXFDiagnosis] Output: {out_path}")
            self._set_result(
                "# GXF Quick Diagnosis\n"
                f"Input: {in_path}\n"
                f"Output: {out_path}\n"
                f"Input format: {stats['type']}\n"
                f"Check UTR fractions: {check_utr}\n"
                f"Transcripts with issues: {stats['transcripts']}\n"
                f"Total issues: {stats['issues']}\n"
                "\nNote: CDS phase and length/UTR checks are included; the "
                "optional CPC2 coding-potential check is not available.\n"
            )

        self.run_in_background(
            lambda: diagnose_gxf(in_path, out_path, check_utr, 0.5), done
        )