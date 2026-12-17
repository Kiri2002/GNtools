# blast_anno.py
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
# Core-only Python ports of two TBtools BLAST annotation helpers:
#
#   * "Quick Protein Anno" (biocjava.GUIexcutors.Blast.QuickProteinAnno):
#     DIAMOND blastp against a SwissProt FASTA, then
#     BlastXMLSummaryTable.summary() on the XML output.
#   * "Quick Gene Family Identification"
#     (biocjava.bioDoer.BLAST.ReciprocalBlast.QuickGeneFamilyIdentification):
#     self-BLAST of the reference peptide set, iterative family expansion
#     with Needleman-Wunsch similarity, then a query-vs-reference BLAST and
#     the final family ID/sequence files.
#
# The native DIAMOND/BLAST+ executables are invoked through argument lists
# (never a shell).  Command construction, output names and the intermediate
# files match the Java reference, so the resulting files are byte-compatible.
# The DIAMOND wrapper plumbing, the FASTA formatter/index (MakeFastaIndex +
# SeqExtracterAccordingFAindex), the BLAST XML summary table and the
# CompareTwoSeqSet port are reused from the already verified TBtools ports.

from __future__ import annotations

import os
import re
import shutil
import struct
import tempfile
from decimal import Decimal, ROUND_HALF_UP

from .blast_extra import (
    _common_nuc_format,
    _format_big_fasta,
    _load_index,
)
from .blast_wrappers import (
    _diamond_executable,
    _emit,
    _java_double_str,
    _java_split_tab,
    _java_trim,
    _link_name,
    _link_or_copy,
    _require_file,
    _run_command,
    _two_set_compare,
)
from .blast_xml_tables import _java_double_to_string, xml_to_table

__all__ = ["quick_protein_anno", "quick_gene_family_identification"]

# DiamondWrapper defaults used by QuickProteinAnno.
_QUICK_ANNO_EVALUE = 0.001

# QuickBlastP.quickSimpleBLASTP() constants.
_QUICK_BLASTP_EVALUE = "1e-5"
_QUICK_BLASTP_MAX_TARGETS = "500"


# ---------------------------------------------------------------------------
# Small Java compatibility helpers
# ---------------------------------------------------------------------------

def _f32(value):
    """Round a Python float to IEEE-754 single precision."""
    return struct.unpack("<f", struct.pack("<f", float(value)))[0]


def _format_percent(value):
    """``String.format("%.2f", value)`` (round half up on Double.toString)."""
    text = _java_double_to_string(float(value))
    if text in ("NaN", "Infinity", "-Infinity"):
        return text
    quantized = Decimal(text).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
    return format(quantized, "f")


def _fasta_format_id(header):
    """Fasta.getFormatId(): first whitespace token of the (trimmed) id."""
    return re.split(r"\s+", header, maxsplit=1)[0] if header else ""


def _user_home():
    return os.path.expanduser("~")


def _find_first_file(root, name):
    for directory, _dirnames, filenames in os.walk(root):
        for filename in filenames:
            if filename == name:
                return os.path.join(directory, filename)
    return None


def _resolve_diamond_executable(bin_dir=None):
    """Port of DiamondWrapper.getDiamondExecutablePath() (POSIX only)."""
    if bin_dir:
        root = os.fspath(bin_dir)
        if os.path.isfile(root):
            return root
        for candidate in (
            os.path.join(root, "diamond"),
            os.path.join(root, "bin", "diamond"),
        ):
            if os.path.isfile(candidate):
                return candidate
    return _diamond_executable()


# ---------------------------------------------------------------------------
# DiamondWrapper.compare() with explicit parameters
# ---------------------------------------------------------------------------

def _diamond_compare(query_fasta, subject_fasta, out_file, threads, hits,
                     evalue, out_fmt, log, bin_dir=None):
    """Port of DiamondWrapper.compare() for the two annotation workflows.

    ``blast_wrappers._diamond_compare`` hardcodes the ReciprocalBlast command
    (8 threads, 500 hits, XML); this variant takes the parameters from
    QuickProteinAnno / QuickBlastP but uses the same linking, make-db and
    query-link cleanup semantics.
    """
    out_file = os.path.abspath(os.fspath(out_file))
    parent = os.path.dirname(out_file)
    if not os.path.isdir(parent):
        raise ValueError("Output directory does not exist: %s" % parent)
    if not os.access(parent, os.W_OK):
        raise ValueError("Output directory is not writable: %s" % parent)

    executable = _resolve_diamond_executable(bin_dir)
    if os.path.sep in executable or os.path.isfile(executable):
        if not os.path.isfile(executable):
            raise RuntimeError("DIAMOND executable not found: %s" % executable)
    elif shutil.which(executable) is None:
        raise RuntimeError("DIAMOND executable not found in PATH")

    index_name = _link_name(parent, subject_fasta)
    _link_or_copy(subject_fasta, index_name)
    if not os.path.exists(index_name + ".dmnd"):
        _run_command(
            [
                executable, "makedb",
                "--threads", str(int(threads)),
                "--db", os.path.basename(index_name),
                "--in", os.path.basename(index_name),
            ],
            parent,
            log,
            "diamond makedb",
        )

    query_link = _link_name(parent, query_fasta)
    _link_or_copy(query_fasta, query_link)
    try:
        _run_command(
            [
                executable, "blastp",
                "--outfmt", str(out_fmt),
                "--threads", str(int(threads)),
                "--max-target-seqs", str(int(hits)),
                "-e", _java_double_str(float(evalue)),
                "--db", os.path.basename(index_name),
                "--query", os.path.basename(query_link),
                "--out", os.path.basename(out_file),
            ],
            parent,
            log,
            "diamond blastp",
        )
    finally:
        # DiamondWrapper.blast() always deletes the query link.  When query
        # and subject share a basename the link is the index link too; the
        # .dmnd file stays behind, exactly like TBtools.
        try:
            os.unlink(query_link)
        except OSError:
            pass


def _quick_simple_blastp(query_pep, subject_pep, out_file, threads,
                         use_diamond, log):
    """Port of QuickBlastP.quickSimpleBLASTP()."""
    if use_diamond:
        _emit(log, "Trying to Invoke Diamond for Alignment ")
        bin_path = None
        plugin_dir = os.path.join(_user_home(), ".Plugin")
        if os.path.isdir(plugin_dir):
            _emit(log, "Looking for Diamond in .TBtools")
            executable = _find_first_file(plugin_dir, "diamond")
            if executable:
                bin_path = os.path.dirname(executable)
                _emit(log, "binPath " + str(bin_path))
        if bin_path is None:
            _emit(log, "Using diamond in the Environment")
        _diamond_compare(
            query_pep, subject_pep, out_file, threads, 500,
            float(_QUICK_BLASTP_EVALUE), "6", log, bin_dir=bin_path,
        )
        return

    # QuickBlastP does not set a hit cap on CompareTwoSeqSet; it appends
    # "-max_target_seqs 500" through the extra BLAST option string instead
    # (passing both would duplicate the option and BLAST+ would refuse it).
    result = _two_set_compare(
        query_pep, subject_pep, out_file, "",
        threads, _QUICK_BLASTP_EVALUE, "", "",
        "-parse_seqids", "-max_target_seqs " + _QUICK_BLASTP_MAX_TARGETS, "6",
        clean_database=True,
        persistent_database=False,
        log=log,
    )
    if result["status"] != "SUCCESS":
        raise RuntimeError(result.get("error") or "BLAST failed")


# ---------------------------------------------------------------------------
# FastaIDSimplifier
# ---------------------------------------------------------------------------

class _FastaChunkReader:
    """Port of toolsKit.FileReader.FastaChunkReader (8192-byte chunks)."""

    def __init__(self, path, chunk_size=8192):
        with open(path, "rb") as handle:
            data = handle.read()
        if not data:
            # BufferedChunkReader passes readedBytesNum (-1) to new String().
            raise ValueError("Cannot parse an empty FASTA file: %s" % path)
        # BufferedChunkReader decodes every raw chunk with the platform
        # charset; decode per chunk so split multi-byte characters behave
        # like Java's ``new String(bytes, 0, readedBytesNum)``.
        self._chunks = [
            data[start:start + chunk_size].decode("utf-8", errors="replace")
            for start in range(0, len(data), chunk_size)
        ]
        self._index = 1
        self._cur = self._chunks[0]
        self._i = 0
        self._cur_len = len(self._cur)
        self._last_char = "\n"
        self._id_chunk = True
        self.get_next()

    def _bcr_get_next(self):
        if self._index < len(self._chunks):
            chunk = self._chunks[self._index]
            self._index += 1
            return chunk
        return ""

    def _bcr_has_next(self):
        return self._index < len(self._chunks)

    def has_next(self):
        return self._bcr_has_next() or bool(self._cur)

    def is_id_chunk(self):
        return self._id_chunk

    def get_next(self):
        builder = []
        while self._i < self._cur_len:
            char = self._cur[self._i]
            if char == ">" and self._last_char in ("\n", "\r"):
                self._id_chunk = True
                self._last_char = char
                return "".join(builder)
            if self._id_chunk and char in ("\n", "\r"):
                self._id_chunk = False
                self._last_char = char
                return "".join(builder)
            builder.append(char)
            self._last_char = char
            self._i += 1
        if self._bcr_has_next():
            self._cur = self._bcr_get_next()
            self._i = 0
            self._cur_len = len(self._cur)
        else:
            self._cur = ""
        return "".join(builder)


_ID_SIMPLIFIER_PATTERNS = [
    re.compile(r"^>transcript:(\S+)", re.ASCII),
    re.compile(r"^>gb\|(\S+)\|", re.ASCII),
    re.compile(r"^>emb\|(\S+)\|", re.ASCII),
    re.compile(r"^>dbj\|(\S+)\|", re.ASCII),
    re.compile(r"^>pir\|\|(\S+)", re.ASCII),
    re.compile(r"^>prf\|\|(\S+)", re.ASCII),
    re.compile(r"^>sp\|(\S+)\|", re.ASCII),
    re.compile(r"^>pdb\|(\S+)\|", re.ASCII),
    re.compile(r"^>pat\|\S+\|(\S+)", re.ASCII),
    re.compile(r"^>bbs\|(\S+)", re.ASCII),
    re.compile(r"^>gnl\|\S+\|(\S+)", re.ASCII),
    re.compile(r"^>ref\|(\S+)\|", re.ASCII),
    re.compile(r"^>lcl\|(\S+)", re.ASCII),
    re.compile(r"^>gi\|(\S+)\|", re.ASCII),
    re.compile(r"^>([-\w.:]+)", re.ASCII),
]


def _fasta_id_simplifier(in_file, out_file):
    """Port of FastaIDSimplifier.process(File, File) (no version removal)."""
    reader = _FastaChunkReader(in_file, 8192)
    with open(out_file, "w", encoding="utf-8", newline="") as writer:
        while reader.has_next():
            id_builder = []
            while reader.is_id_chunk() and reader.has_next():
                id_builder.append(reader.get_next())
            cur_id = "".join(id_builder)
            for pattern in _ID_SIMPLIFIER_PATTERNS:
                match = pattern.search(cur_id)
                if match is None:
                    continue
                cur_id = match.group(1)
                break
            writer.write(">" + cur_id)
            while not reader.is_id_chunk() and reader.has_next():
                writer.write(reader.get_next())


# ---------------------------------------------------------------------------
# Needleman-Wunsch alignment (CalculateSimilarity + family expansion)
# ---------------------------------------------------------------------------

_BLOSUM62_TEXT = """\
#  Matrix made by matblas from blosum62.iij
#  * column uses minimum score
#  BLOSUM Clustered Scoring Matrix in 1/2 Bit Units
#  Blocks Database = /data/blocks_5.0/blocks.dat
#  Cluster Percentage: >= 62
#  Entropy =   0.6979, Expected =  -0.5209
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X  *  .
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0 -4 -4
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1 -4 -4
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1 -4 -4
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1 -4 -4
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2 -4 -4
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1 -4 -4
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4 -4
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1 -4 -4
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1 -4 -4
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1 -4 -4
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1 -4 -4
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1 -4 -4
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1 -4 -4
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1 -4 -4
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2 -4 -4
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0 -4 -4
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0 -4 -4
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2 -4 -4
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1 -4 -4
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1 -4 -4
B -2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1 -4 -4
Z -1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4 -4
X  0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1 -4 -4
* -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4  1  1
. -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4  1  1
"""


def _build_blosum62():
    """Port of ScoringMatrix.initializedScoringMatrix(BLOSUM62)."""
    lines = _BLOSUM62_TEXT.splitlines()
    header_names = None
    scores = {}
    for line in lines:
        if line.startswith("#") or not line.startswith(" "):
            continue
        header_names = re.split(r"\s+", line)
        break
    if header_names is None:
        raise RuntimeError("BLOSUM62 matrix header is missing")
    start = lines.index(next(line for line in lines
                             if line.startswith(" ")
                             and not line.startswith("#"))) + 1
    for line in lines[start:]:
        if line.startswith("#") or line == "":
            continue
        cur_row = re.split(r"\s+", line)
        for _col in range(1, len(header_names)):
            row_name = cur_row[0]
            for row in range(1, len(cur_row)):
                col_name = header_names[row]
                value = int(cur_row[row])
                scores[row_name + "-" + col_name] = value
                scores[col_name + "-" + row_name] = value
    return scores


_BLOSUM62 = _build_blosum62()


class _NeedleManWunschAlign:
    """Port of biocjava.bioDoer.Aligner.NeedleMan.NeedleManWunschAlign.

    Only the EMBOSS text output (and the counts it derives) is provided; the
    similarity is what QuickGeneFamilyIdentification consumes.
    """

    def __init__(self):
        self.x_id = ""
        self.y_id = ""
        self.x_seq = ""
        self.y_seq = ""
        self.gap_open = _f32(10.0)
        self.gap_extension = _f32(0.5)
        self.end_gap_open = _f32(10.0)
        self.end_gap_extend = _f32(0.5)
        self.end_weight = False

    def _match_score(self, a, b):
        key = a + "-" + b
        value = _BLOSUM62.get(key)
        if value is None:
            return _BLOSUM62["*-*"]
        return value

    def _score(self, a, b):
        return _f32(self._match_score(a, b))

    def align(self):
        if not self.end_weight:
            self.end_gap_open = _f32(0.0)
            self.end_gap_extend = _f32(0.0)
            self.end_weight = True

        x_aln = list(self.x_seq.upper())
        y_aln = list(self.y_seq.upper())
        x_len = len(x_aln)
        y_len = len(y_aln)
        if x_len == 0 or y_len == 0:
            raise ValueError("Cannot align an empty sequence")

        match_run = [[0.0] * y_len for _ in range(x_len)]
        y_gap_run = [[0.0] * y_len for _ in range(x_len)]
        x_gap_run = [[0.0] * y_len for _ in range(x_len)]

        match_run[0][0] = _f32(self._score(x_aln[0], y_aln[0]))
        y_gap_run[0][0] = _f32(-self.end_gap_open - self.gap_open)
        x_gap_run[0][0] = _f32(-self.end_gap_open - self.gap_open)

        for x_pos in range(1, x_len):
            match_run[x_pos][0] = _f32(
                self._score(x_aln[x_pos], y_aln[0])
                - _f32(self.end_gap_open
                       + _f32((x_pos - 1) * self.end_gap_extend))
            )
            x_open_gap = _f32(match_run[x_pos - 1][0] - self.gap_open)
            x_extend_gap = _f32(x_gap_run[x_pos - 1][0] - self.gap_extension)
            x_gap_run[x_pos][0] = (
                x_open_gap if x_open_gap > x_extend_gap else x_extend_gap
            )
            y_gap_run[x_pos][0] = _f32(
                -self.end_gap_open
                - _f32(x_pos * self.end_gap_extend)
                - self.gap_open
            )

        y_gap_run[x_len - 1][0] = _f32(
            y_gap_run[x_len - 1][0] - self.end_gap_open
        )
        y_gap_run[x_len - 1][0] = _f32(
            y_gap_run[x_len - 1][0] + self.gap_open
        )

        for y_pos in range(1, y_len):
            match_run[0][y_pos] = _f32(
                self._score(x_aln[0], y_aln[y_pos])
                - _f32(self.end_gap_open
                       + _f32((y_pos - 1) * self.end_gap_extend))
            )
            y_open_gap = _f32(match_run[0][y_pos - 1] - self.gap_open)
            y_extend_gap = _f32(y_gap_run[0][y_pos - 1] - self.gap_extension)
            y_gap_run[0][y_pos] = (
                y_open_gap if y_open_gap > y_extend_gap else y_extend_gap
            )
            x_gap_run[0][y_pos] = _f32(
                -self.end_gap_open
                - _f32(y_pos * self.end_gap_extend)
                - self.gap_open
            )

        x_gap_run[0][y_len - 1] = _f32(
            x_gap_run[0][y_len - 1] - self.end_gap_open
        )
        x_gap_run[0][y_len - 1] = _f32(
            x_gap_run[0][y_len - 1] + self.gap_open
        )

        for y_pos in range(1, y_len):
            for x_pos in range(1, x_len):
                cur_match_score = self._score(x_aln[x_pos], y_aln[y_pos])
                pre_match_score = match_run[x_pos - 1][y_pos - 1]
                pre_x_gap_score = x_gap_run[x_pos - 1][y_pos - 1]
                pre_y_gap_score = y_gap_run[x_pos - 1][y_pos - 1]
                if (pre_match_score > pre_x_gap_score
                        and pre_match_score > pre_y_gap_score):
                    match_run[x_pos][y_pos] = _f32(
                        cur_match_score + pre_match_score
                    )
                elif pre_x_gap_score > pre_y_gap_score:
                    match_run[x_pos][y_pos] = _f32(
                        cur_match_score + pre_x_gap_score
                    )
                else:
                    match_run[x_pos][y_pos] = _f32(
                        cur_match_score + pre_y_gap_score
                    )

                if y_pos == y_len - 1:
                    cur_y_open_gap = _f32(
                        match_run[x_pos - 1][y_pos] - self.end_gap_open
                    )
                    cur_y_extension_gap = _f32(
                        x_gap_run[x_pos - 1][y_pos] - self.end_gap_extend
                    )
                else:
                    cur_y_open_gap = match_run[x_pos - 1][y_pos]
                    if match_run[x_pos - 1][y_pos] < y_gap_run[x_pos - 1][y_pos]:
                        cur_y_open_gap = y_gap_run[x_pos - 1][y_pos]
                    cur_y_open_gap = _f32(cur_y_open_gap - self.gap_open)
                    cur_y_extension_gap = _f32(
                        x_gap_run[x_pos - 1][y_pos] - self.gap_extension
                    )
                x_gap_run[x_pos][y_pos] = (
                    cur_y_open_gap if cur_y_open_gap > cur_y_extension_gap
                    else cur_y_extension_gap
                )

                if x_pos == x_len - 1:
                    cur_x_open_gap = _f32(
                        match_run[x_pos][y_pos - 1] - self.end_gap_open
                    )
                    cur_x_extension_gap = _f32(
                        y_gap_run[x_pos][y_pos - 1] - self.end_gap_extend
                    )
                else:
                    if match_run[x_pos][y_pos - 1] > x_gap_run[x_pos][y_pos - 1]:
                        cur_x_open_gap = _f32(
                            match_run[x_pos][y_pos - 1] - self.gap_open
                        )
                    else:
                        cur_x_open_gap = _f32(
                            x_gap_run[x_pos][y_pos - 1] - self.gap_open
                        )
                    cur_x_extension_gap = _f32(
                        y_gap_run[x_pos][y_pos - 1] - self.gap_extension
                    )
                y_gap_run[x_pos][y_pos] = (
                    cur_x_open_gap if cur_x_open_gap > cur_x_extension_gap
                    else cur_x_extension_gap
                )

        direct = [[None] * y_len for _ in range(x_len)]
        pre_direct = None
        x_pos = x_len - 1
        y_pos = y_len - 1
        while x_pos >= 0 and y_pos >= 0:
            cur_match_score = match_run[x_pos][y_pos]
            cur_y_gap_score = y_gap_run[x_pos][y_pos]
            cur_x_gap_score = x_gap_run[x_pos][y_pos]
            if (pre_direct == "Up" and x_pos + 1 < x_len
                    and (self.end_gap_extend if y_pos == 0
                         else self.gap_extension)
                    == _f32(x_gap_run[x_pos][y_pos]
                            - x_gap_run[x_pos + 1][y_pos])):
                direct[x_pos][y_pos] = "Up"
                pre_direct = "Up"
                x_pos -= 1
                continue
            if (pre_direct == "Left" and y_pos + 1 < y_len
                    and (self.end_gap_extend if x_pos == 0
                         else self.gap_extension)
                    == _f32(y_gap_run[x_pos][y_pos]
                            - y_gap_run[x_pos][y_pos + 1])):
                direct[x_pos][y_pos] = "Left"
                pre_direct = "Left"
                y_pos -= 1
                continue
            if (cur_match_score >= cur_y_gap_score
                    and cur_match_score >= cur_x_gap_score):
                direct[x_pos][y_pos] = "LeftUp"
                pre_direct = "LeftUp"
                x_pos -= 1
                y_pos -= 1
                continue
            if cur_y_gap_score > cur_x_gap_score:
                direct[x_pos][y_pos] = "Left"
                pre_direct = "Left"
                y_pos -= 1
                continue
            direct[x_pos][y_pos] = "Up"
            pre_direct = "Up"
            x_pos -= 1

        while x_pos >= 0:
            direct[x_pos][0] = "Up"
            x_pos -= 1
        while y_pos >= 0:
            direct[0][y_pos] = "Left"
            y_pos -= 1

        x_aln_sb = []
        y_aln_sb = []
        x_pos = x_len - 1
        y_pos = y_len - 1
        while x_pos >= 0 and y_pos >= 0:
            direction = direct[x_pos][y_pos]
            if direction == "LeftUp":
                x_aln_sb.append(self.x_seq[x_pos])
                y_aln_sb.append(self.y_seq[y_pos])
                x_pos -= 1
                y_pos -= 1
                continue
            if direction == "Up":
                x_aln_sb.append(self.x_seq[x_pos])
                y_aln_sb.append("-")
                x_pos -= 1
                continue
            x_aln_sb.append("-")
            y_aln_sb.append(self.y_seq[y_pos])
            y_pos -= 1
        while x_pos >= 0:
            x_aln_sb.append(self.x_seq[x_pos])
            y_aln_sb.append("-")
            x_pos -= 1
        while y_pos >= 0:
            x_aln_sb.append("-")
            y_aln_sb.append(self.y_seq[y_pos])
            y_pos -= 1

        x_aln_sb.reverse()
        y_aln_sb.reverse()
        aln_sb = []
        for x_char, y_char in zip(x_aln_sb, y_aln_sb):
            if x_char == y_char:
                aln_sb.append("|")
            elif x_char == "-" or y_char == "-":
                aln_sb.append(" ")
            elif self._match_score(x_char, y_char) > 0:
                aln_sb.append(":")
            else:
                aln_sb.append(".")

        align_len = len(x_aln_sb)
        gap_counts = 0
        for char in x_aln_sb:
            if char == "-":
                gap_counts += 1
        for char in y_aln_sb:
            if char == "-":
                gap_counts += 1

        identity_counts = 0
        similarity_counts = 0
        for char in aln_sb:
            if char == "|":
                identity_counts += 1
                similarity_counts += 1
            elif char == ":":
                similarity_counts += 1

        return {
            "align_len": align_len,
            "identity_counts": identity_counts,
            "similarity_count": similarity_counts,
            "gap_count": gap_counts,
            "similarity": _f32(
                _f32(similarity_counts) / _f32(align_len)
            ),
        }


def _calculate_similarity(in_file, out_sim_mat):
    """Port of CalculateSimilarity.process()."""
    records = []
    # FastaReader semantics: skip blank and '#' lines, keep one '\n' per
    # sequence line.
    header = None
    started = False
    chunks = []
    with open(in_file, "r", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            if line == "" or re.fullmatch(r"\s*", line) or line.startswith("#"):
                continue
            if line.startswith(">"):
                if started:
                    records.append((header, "".join(chunks)))
                header = line
                started = True
                chunks = []
            elif not started:
                header = line
                started = True
                chunks = []
            else:
                chunks.append(line + "\n")
    if started:
        records.append((header, "".join(chunks)))

    parsed = []
    for header, seq in records:
        formatted_id = _java_trim(header)
        if formatted_id.startswith(">"):
            formatted_id = formatted_id[1:]
        seq_id = _fasta_format_id(formatted_id)
        parsed.append((seq_id, re.sub(r"\s+", "", seq)))

    matrix = []
    aligner = _NeedleManWunschAlign()
    for x_id, x_seq in parsed:
        row = []
        for y_id, y_seq in parsed:
            aligner.x_id = x_id
            aligner.x_seq = x_seq
            aligner.y_id = y_id
            aligner.y_seq = y_seq
            row.append((y_id, aligner.align()["similarity"]))
        matrix.append((x_id, row))

    with open(out_sim_mat, "w", encoding="utf-8", newline="\n") as writer:
        if matrix:
            first_row = matrix[0][1]
            writer.write(
                "\t" + "\t".join(sim_id for sim_id, _sim in first_row) + "\n"
            )
        else:
            # CalculateSimilarity still writes the (empty) header line.
            writer.write("\n")
        for x_id, row in matrix:
            values = "\t".join(
                _format_percent(sim * 100.0) for _sim_id, sim in row
            )
            writer.write(x_id + "\t" + values + "\n")


def _prepare_fasta_index(path):
    """Port of SeqExtracterAccordingFAindex.quickInitFile()."""
    formatted = path + ".TBtools.fa"
    index_path = formatted + ".fai"
    if not os.path.isfile(index_path):
        _format_big_fasta(path, formatted)
    return _load_index(formatted, index_path)


# ---------------------------------------------------------------------------
# Quick Protein Anno
# ---------------------------------------------------------------------------

def quick_protein_anno(db_file, protein_fasta, out_table, threads=2, hits=20,
                       log=None):
    """Port of biocjava.GUIexcutors.Blast.QuickProteinAnno.process().

    Runs ``diamond blastp --outfmt 5`` (query = ``protein_fasta``,
    subject = ``db_file``) into ``<out_table>.xml`` and then writes the
    ``BlastXMLSummaryTable`` summary to ``out_table``.  The intermediate XML
    is left in place, like TBtools.
    """
    db_file = _require_file(db_file, "SwissProt database FASTA")
    protein_fasta = _require_file(protein_fasta, "protein FASTA")
    if out_table is None or str(out_table) == "":
        raise ValueError("out_table is required")
    out_table = os.fspath(out_table)
    if os.path.isdir(out_table):
        raise ValueError("out_table is a directory: %s" % out_table)
    parent = os.path.dirname(os.path.abspath(out_table))
    if not os.path.isdir(parent):
        raise ValueError("Output directory does not exist: %s" % parent)
    try:
        threads = int(threads)
        hits = int(hits)
    except (TypeError, ValueError):
        raise ValueError("threads and hits must be integers") from None
    if threads <= 0:
        raise ValueError("threads must be greater than 0")
    if hits <= 0:
        raise ValueError("hits must be greater than 0")

    tmp_out = os.path.abspath(out_table) + ".xml"
    _emit(log, "[QuickProteinAnno] Aligning %s against %s"
          % (protein_fasta, db_file))

    diamond_home = None
    executable = shutil.which("diamond")
    if executable:
        # DiamondLocator.getDiamondHome() returns the PATH hit's parent.
        diamond_home = os.path.dirname(executable)
    _diamond_compare(
        protein_fasta, db_file, tmp_out, threads, hits,
        _QUICK_ANNO_EVALUE, "5", log, bin_dir=diamond_home,
    )

    _emit(log, "[QuickProteinAnno] Building the summary table")
    result = xml_to_table(tmp_out, out_table, mode="summary",
                          hit_num=hits, log=log)
    return {
        "status": "ok",
        "xml": tmp_out,
        "out_table": out_table,
        "rows": result["rows"],
    }


# ---------------------------------------------------------------------------
# Quick Gene Family Identification
# ---------------------------------------------------------------------------

def _read_family_ids(path):
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        lines = handle.read().splitlines()
    return set(lines)


def _process_previous_record(hit_ids, family_ids, index, previous_id,
                             aligner, family_id_to_seq, min_sim, log):
    """Port of QuickGeneFamilyIdentification.processPreviousRecord()."""
    iterator = iter(hit_ids)
    try:
        next(iterator)
    except StopIteration:
        return

    count = 0
    # Java's ``int i = 1`` never increments; the loop condition is therefore
    # constant and all remaining hits are inspected while the family set has
    # more than one member.
    if len(family_ids) > 1:
        for cur_hit_id in iterator:
            if cur_hit_id in family_ids:
                count += 1

    denominator = min(len(hit_ids), len(family_ids))
    keep_group = False
    if denominator > 0 and float(count) / float(denominator) > 0.5:
        cur_fa = index.get(previous_id)
        if cur_fa is None:
            raise ValueError(
                "ID not found in reference protein file: %s" % previous_id
            )
        aligner.x_id = _fasta_format_id(cur_fa.name)
        aligner.x_seq = re.sub(r"\s+", "", cur_fa.seq)
        for family_id, family_seq in family_id_to_seq.items():
            aligner.y_id = family_id
            aligner.y_seq = re.sub(r"\s+", "", family_seq)
            cur_sim = _f32(aligner.align()["similarity"] * _f32(100.0))
            if float(cur_sim) >= min_sim:
                keep_group = True
                break
        if keep_group:
            _emit(log, "Add New ID to Target Family:" + previous_id)
            family_ids.add(previous_id)
    hit_ids.clear()


def _auto_fill_family_member(family_ids, index, tmp_blast_tab, log):
    """Port of QuickGeneFamilyIdentification.AutoFillFamilyMember()."""
    start_set = len(family_ids)
    _emit(log, "Start Set:[%d]%s" % (len(family_ids), family_ids))

    target_handle, tmp_target_pep = tempfile.mkstemp(
        prefix="TmpTargetPep", suffix="fa"
    )
    os.close(target_handle)
    sim_handle, tmp_similarity = tempfile.mkstemp(
        prefix="TmpTargetPep", suffix="sim"
    )
    os.close(sim_handle)

    family_id_to_seq = {}
    id_not_found = set()
    try:
        with open(tmp_target_pep, "w", encoding="utf-8", newline="\n") as writer:
            for cur_id in family_ids:
                cur_fa = index.get(cur_id)
                if cur_fa is None:
                    id_not_found.add(cur_id)
                    continue
                writer.write(">" + cur_fa.name + "\n")
                writer.write(cur_fa.seq + "\n")
                family_id_to_seq[cur_fa.name] = cur_fa.seq

        if id_not_found:
            _emit(log, "Several IDs are not found in DB protein file: %s"
                  % id_not_found)
            family_ids.difference_update(id_not_found)

        _calculate_similarity(tmp_target_pep, tmp_similarity)

        min_sim = 100.0
        with open(tmp_similarity, "r", encoding="utf-8") as handle:
            _emit(log, "Skip the First Line:" + handle.readline().rstrip("\n"))
            for line in handle:
                cols = line.rstrip("\n").split("\t")
                for index_col in range(1, len(cols)):
                    value = float(cols[index_col])
                    if min_sim > value:
                        min_sim = value
        _emit(log, "Min Target Protein Sim:%s" % _java_double_str(min_sim))

        aligner = _NeedleManWunschAlign()
        # Java uses a LinkedHashSet that processPreviousRecord() clears at
        # every query-group boundary; a dict gives the same ordered set.
        hit_ids = {}
        previous_id = ""
        with open(tmp_blast_tab, "r", encoding="utf-8",
                  errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\n")
                if line == "":
                    continue
                cols = _java_split_tab(line)
                if len(cols) < 2:
                    continue
                query_id = cols[0]
                subject_id = cols[1]
                if query_id in family_ids:
                    continue
                if previous_id != query_id and hit_ids:
                    _process_previous_record(
                        hit_ids, family_ids, index, previous_id, aligner,
                        family_id_to_seq, min_sim, log,
                    )
                hit_ids[subject_id] = None
                previous_id = query_id

        if not hit_ids:
            _emit(log, "hitIds is Empty.:%s" % hit_ids)
            raise RuntimeError(
                "!!!!! You should provide the full protein sequcne set of the "
                "species (maybe >20000 proteins) \njava.io.IOException: "
                "instead of only sequence of a specific family!!!!!"
            )
        _process_previous_record(
            hit_ids, family_ids, index, previous_id, aligner,
            family_id_to_seq, min_sim, log,
        )
    finally:
        for path in (tmp_target_pep, tmp_similarity):
            try:
                os.unlink(path)
            except OSError:
                pass

    end_set = len(family_ids)
    _emit(log, "End Set:[%d]%s" % (len(family_ids), family_ids))
    return end_set > start_set


def quick_gene_family_identification(query_pep, db_pep, family_id_list,
                                     out_prefix, threads=2, use_diamond=True,
                                     auto_fill=2, log=None):
    """Port of QuickGeneFamilyIdentification.process().

    Parameters
    ----------
    query_pep : str | os.PathLike
        Query protein FASTA (its headers are simplified with
        ``FastaIDSimplifier`` before the query BLAST).
    db_pep : str | os.PathLike
        Reference protein FASTA; a self-BLAST result is cached next to it as
        ``<db_pep>.s2s`` (+ ``.s2s.finished``), like TBtools.
    family_id_list : str | os.PathLike
        Reference family ID list, one ID per line.
    out_prefix : str | os.PathLike
        Output path prefix.  TBtools writes ``<out_prefix>.q2s.tab.xls``,
        ``<out_prefix>.final.IDset.txt`` and
        ``<out_prefix>.final.Seq.fasta``.
    threads : int
        DIAMOND/BLAST+ thread count (TBtools' class default is 4; the GUI
        passes its own field, so the API keeps the requested default of 2).
    use_diamond : bool
        Use DIAMOND (default) or BLAST+ for both searches.
    auto_fill : int
        ``autoFillDbFamilyIterTime`` -- number of family-expansion
        iterations; TBtools defaults it to 2.
    log : callable | None
        Optional log callback.

    Returns
    -------
    dict
        Paths of the three result files and the final ID list.
    """
    query_pep = _require_file(query_pep, "query protein FASTA")
    db_pep = _require_file(db_pep, "reference protein FASTA")
    family_id_list = _require_file(family_id_list, "reference family ID list")
    if out_prefix is None or str(out_prefix) == "":
        raise ValueError("out_prefix is required")
    out_prefix = os.path.abspath(os.fspath(out_prefix))
    if os.path.isdir(out_prefix):
        raise ValueError("out_prefix must be a file prefix, not a directory")
    parent = os.path.dirname(out_prefix)
    if not os.path.isdir(parent):
        raise ValueError("Output directory does not exist: %s" % parent)
    try:
        threads = int(threads)
    except (TypeError, ValueError):
        raise ValueError("threads must be an integer") from None
    if threads <= 0:
        raise ValueError("threads must be greater than 0")
    try:
        auto_fill = int(auto_fill)
    except (TypeError, ValueError):
        raise ValueError("auto_fill must be an integer") from None

    db_pep = os.path.abspath(db_pep)
    query_pep = os.path.abspath(query_pep)

    family_ids = _read_family_ids(family_id_list)
    _emit(log, "Original Faimily ID:%s" % family_ids)

    index = _prepare_fasta_index(db_pep)

    tmp_query_blast_tab = db_pep + ".s2s"
    finished = tmp_query_blast_tab + ".finished"
    if os.path.exists(tmp_query_blast_tab) and os.path.exists(finished):
        _emit(log, os.path.basename(tmp_query_blast_tab) + " Exists.")
        _emit(log, os.path.basename(finished) + " Exists.")
        _emit(log, "Skip Subject 2 Subject Comparision...")
    else:
        _quick_simple_blastp(
            db_pep, db_pep, tmp_query_blast_tab, threads, use_diamond, log
        )
        try:
            open(finished, "x").close()
        except FileExistsError:
            pass

    gain_new = True
    remaining = auto_fill
    while remaining > 0 and gain_new:
        _emit(log, "Auto Fill Family Iteration Remain:%d" % remaining)
        gain_new = _auto_fill_family_member(
            family_ids, index, tmp_query_blast_tab, log
        )
        remaining -= 1

    tmp_blast_tab = out_prefix + ".q2s.tab.xls"
    sim_handle, tmp_query_sim_pep = tempfile.mkstemp(
        prefix="tmp", suffix="querySim"
    )
    os.close(sim_handle)
    try:
        _fasta_id_simplifier(query_pep, tmp_query_sim_pep)
        _quick_simple_blastp(
            tmp_query_sim_pep, db_pep, tmp_blast_tab, threads,
            use_diamond, log,
        )
    finally:
        try:
            os.unlink(tmp_query_sim_pep)
        except OSError:
            pass

    obtained = []
    obtained_seen = set()
    pre_query_id = ""
    with open(tmp_blast_tab, "r", encoding="utf-8",
              errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line == "":
                continue
            cols = _java_split_tab(line)
            if len(cols) < 2:
                continue
            query_id = cols[0]
            if query_id == pre_query_id:
                continue
            pre_query_id = query_id
            subject_id = cols[1]
            if subject_id not in family_ids:
                continue
            if query_id not in obtained_seen:
                obtained_seen.add(query_id)
                obtained.append(query_id)

    _emit(log, "Finally Obtain ID:%s" % obtained)

    id_set_file = out_prefix + ".final.IDset.txt"
    with open(id_set_file, "w", encoding="utf-8", newline="\n") as writer:
        for cur_id in obtained:
            writer.write(cur_id + "\n")

    seq_file = out_prefix + ".final.Seq.fasta"
    query_index = _prepare_fasta_index(query_pep)

    with open(seq_file, "w", encoding="utf-8", newline="\n") as writer:
        for cur_id in obtained:
            cur_fa = query_index.get(cur_id)
            if cur_fa is None:
                raise ValueError(
                    "ID not found in query protein file: %s" % cur_id
                )
            writer.write(">" + _fasta_format_id(cur_fa.name) + "\n")
            writer.write(_common_nuc_format(cur_fa.seq) + "\n")

    return {
        "status": "ok",
        "q2s_table": tmp_blast_tab,
        "id_set_file": id_set_file,
        "seq_file": seq_file,
        "ids": obtained,
    }


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class _AnnoControllerBase(GxfPageController):
    def _wire_drop(self, entries):
        for entry, is_output in entries:
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)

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


class QuickProteinAnnoController(_AnnoControllerBase):
    def setup(self):
        self.db_entry = self.builder.get_object("db_entry")
        self.db_btn = self.builder.get_object("db_btn")
        self.protein_entry = self.builder.get_object("protein_entry")
        self.protein_btn = self.builder.get_object("protein_btn")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.hits_spin = self.builder.get_object("hits_spin")

        bind_file_chooser(
            self.db_btn, self.db_entry, self.window,
            mode="open", title="Select SwissProt Database FASTA",
        )
        bind_file_chooser(
            self.protein_btn, self.protein_entry, self.window,
            mode="open", title="Select Protein FASTA",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Summary Table",
        )
        self._wire_drop((
            (self.db_entry, False),
            (self.protein_entry, False),
            (self.output_entry, True),
        ))
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        db_file = self.db_entry.get_text().strip()
        protein = self.protein_entry.get_text().strip()
        for label, path in (("database", db_file), ("protein", protein)):
            if not path or not os.path.isfile(path):
                self._append_log(
                    f"[QuickProteinAnno] Error: {label} file not found: "
                    f"{path or '(not set)'}"
                )
                return
        out_table = self.output_entry.get_text().strip()
        if not out_table or os.path.isdir(out_table):
            out_table = os.path.join(
                os.path.dirname(protein) or ".",
                os.path.splitext(os.path.basename(protein))[0]
                + ".proteinAnno.xls",
            )
        hits = int(self.hits_spin.get_value())
        self._append_log(
            f"[QuickProteinAnno] Starting: {protein} vs {db_file} -> {out_table}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[QuickProteinAnno] Error: {error}")
                self._set_result(f"# Quick Protein Anno\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[QuickProteinAnno] Finished: {stats['rows']} row(s)."
            )
            preview = ""
            try:
                with open(stats["out_table"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(100000)
            except OSError:
                pass
            self._set_result(
                "# Quick Protein Anno\n"
                f"Database: {db_file}\n"
                f"Protein FASTA: {protein}\n"
                f"Output table: {stats['out_table']}\n"
                f"Rows: {stats['rows']}\n"
                f"Hits: {hits}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: quick_protein_anno(
                db_file, protein, out_table,
                threads=int(self.threads_spin.get_value()), hits=hits,
                log=self._append_log,
            ),
            done,
        )


class QuickGeneFamilyIdentificationController(_AnnoControllerBase):
    def setup(self):
        self.query_entry = self.builder.get_object("query_entry")
        self.query_btn = self.builder.get_object("query_btn")
        self.db_entry = self.builder.get_object("db_entry")
        self.db_btn = self.builder.get_object("db_btn")
        self.family_entry = self.builder.get_object("family_ids_entry")
        self.family_btn = self.builder.get_object("family_ids_btn")
        self.prefix_entry = self.builder.get_object("output_prefix_entry")
        self.prefix_btn = self.builder.get_object("output_prefix_btn")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.autofill_spin = self.builder.get_object("autofill_spin")
        self.diamond_check = self.builder.get_object("use_diamond_check")

        bind_file_chooser(
            self.query_btn, self.query_entry, self.window,
            mode="open", title="Select Query Protein FASTA",
        )
        bind_file_chooser(
            self.db_btn, self.db_entry, self.window,
            mode="open", title="Select Reference Protein FASTA",
        )
        bind_file_chooser(
            self.family_btn, self.family_entry, self.window,
            mode="open", title="Select Reference Family ID List",
        )
        bind_file_chooser(
            self.prefix_btn, self.prefix_entry, self.window,
            mode="save", title="Set Output Directory and Prefix",
        )
        self._wire_drop((
            (self.query_entry, False),
            (self.db_entry, False),
            (self.family_entry, False),
            (self.prefix_entry, True),
        ))
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        query = self.query_entry.get_text().strip()
        db_file = self.db_entry.get_text().strip()
        family_ids = self.family_entry.get_text().strip()
        for label, path in (
            ("query", query), ("reference", db_file), ("family ID list", family_ids),
        ):
            if not path or not os.path.isfile(path):
                self._append_log(
                    f"[QuickGeneFamily] Error: {label} file not found: "
                    f"{path or '(not set)'}"
                )
                return
        prefix = self.prefix_entry.get_text().strip()
        if not prefix:
            prefix = os.path.join(
                os.path.dirname(query) or ".",
                os.path.splitext(os.path.basename(query))[0] + ".geneFamily",
            )
        use_diamond = self.diamond_check.get_active()
        auto_fill = int(self.autofill_spin.get_value())
        self._append_log(
            f"[QuickGeneFamily] Starting: {query} vs {db_file} -> {prefix}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[QuickGeneFamily] Error: {error}")
                self._set_result(f"# Quick Gene Family Identification\n\nError:\n{error}\n")
                return
            ids = stats.get("ids") or []
            self._append_log(
                f"[QuickGeneFamily] Finished: {len(ids)} family member(s)."
            )
            for key in ("id_set_file", "seq_file", "q2s_table"):
                self._append_log(f"[QuickGeneFamily] Output: {stats[key]}")
            self._set_result(
                "# Quick Gene Family Identification\n"
                f"Query: {query}\n"
                f"Reference: {db_file}\n"
                f"Family ID list: {family_ids}\n"
                f"Mode: {'DIAMOND' if use_diamond else 'BLASTP'}\n"
                f"Auto-fill iterations: {auto_fill}\n"
                f"Family members: {len(ids)}\n"
                f"IDs: {', '.join(ids[:50])}"
                + (" ..." if len(ids) > 50 else "") + "\n"
                "\nOutput files:\n"
                f"  {stats['id_set_file']}\n"
                f"  {stats['seq_file']}\n"
                f"  {stats['q2s_table']}\n"
            )

        self.run_in_background(
            lambda: quick_gene_family_identification(
                query, db_file, family_ids, prefix,
                threads=int(self.threads_spin.get_value()),
                use_diamond=use_diamond, auto_fill=auto_fill,
                log=self._append_log,
            ),
            done,
        )
