# blast_extra.py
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
# Core-only Python ports of two more TBtools BLAST tools:
#
#   * "Several Sequences to FastQ" -- makeFqBlastDB.makeDb() and
#     conductFqBlast.initialize()/conductBlast() (TBtools panel
#     FastqBlastGUIPanel).
#   * "Regions Between Two Genomes" -- regionBlast.process() (TBtools panel
#     BlastCompareTwoSeqRegionGUIPanel), including the FASTA formatting/index
#     (MakeFastaIndex) and indexed sub-sequence extraction
#     (SeqExtracterAccordingFAindex) that regionBlast performs on both
#     genomes.
#
# The module only calls the native BLAST+ executables through argument lists
# (never a shell) and reuses the verified CompareTwoSeqSet port in
# blast_wrappers for the per-region BLAST step, so generated files are
# byte-compatible with TBtools.

import gzip
import os
import re
import shutil
import subprocess
import tempfile

from .blast_wrappers import (
    _emit,
    _java_double_str,
    _java_split_tab,
    _java_trim,
    _normalise_out_fmt,
    _outfmt_counts,
    _require_file,
    _split_options,
    _two_set_compare,
)

# ToolProcessRunner timeouts in the Java code are seven days.
_TIMEOUT_SECONDS = 7 * 24 * 60 * 60

# FastqBlastGUIPanel "Short Query Sequences(<=100bp)" option string.
_SHORT_QUERY_OPTS = (
    " -word_size 7 -gapopen 5 -gapextend 2 -penalty -3 -reward 1"
)

_FASTA_LINE_WIDTH = 60
_FASTA_LINE_BYTES = _FASTA_LINE_WIDTH + 1

# makeFqBlastDB.MakeFqBlastDBResultType
_MAKE_DB_SUCCESS = "Success"
_MAKE_DB_OUT_DIR = "OutDirNoExists"
_MAKE_DB_NO_MAKEBLASTDB = "CanntFoundmakeblastdb"
_MAKE_DB_TRANSFORM_ERR = "FqTransformatToFaErr"
_MAKE_DB_ERR = "MakeDbErr"

# conductFqBlast.BlastFqResultType
_FQ_SUCCESS = "Success"
_FQ_NOT_FASTA = "InPutFileNotFasta"
_FQ_DB_DIR = "DbDirNoFound"
_FQ_NO_DB = "NoDBInDbDir"
_FQ_NO_BLASTN = "CanFindBlastn"
_FQ_BLASTN_ERR = "BlastnErr"


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _java_lines(path):
    """Yield lines like BufferedReader.readLine (terminator stripped).

    Python's universal-newline text mode already normalises CRLF/CR to LF;
    Java's readLine also strips the terminator, so the two agree.
    """
    with _open_fastx(path) as handle:
        while True:
            raw = handle.readline()
            if raw == "":
                return
            if raw.endswith("\n"):
                raw = raw[:-1]
            yield raw


def _open_fastx(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _check_fx_type(path):
    """Port of CheckFxType.check() -> 'Fasta' | 'Fastq' | 'NotFx'."""
    with _open_fastx(path) as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            if re.fullmatch(r"\s*", line):
                continue
            if line.startswith("@"):
                return "Fastq"
            if line.startswith(">"):
                return "Fasta"
            # TBtools keeps scanning when a non-blank line is neither a FASTQ
            # nor a FASTA marker.
    return "NotFx"


def _fq_to_fa(fq_path, fa_path):
    """Port of FastqAndFasta.fq2fa(File, File).

    FastqReader reads fixed four-line records and only keeps the id (first
    '@' replaced by '>') and the sequence line.  Missing lines become the
    string "null", exactly as Java's null string concatenation does.
    """
    reader = _java_lines(fq_path)
    with open(fa_path, "w", encoding="utf-8", newline="") as writer:
        while True:
            header = next(reader, None)
            if header is None:
                break
            seq = next(reader, None)
            next(reader, None)  # plus line
            next(reader, None)  # quality line
            if seq is None:
                seq = "null"
            header = re.sub("@", ">", header, count=1)
            writer.write(header + "\n")
            writer.write(seq + "\n")


def _makeblastdb_available():
    return shutil.which("makeblastdb") is not None


def _blastn_available():
    return shutil.which("blastn") is not None


# ---------------------------------------------------------------------------
# 1) makeFqBlastDB.makeDb()
# ---------------------------------------------------------------------------

def make_fq_blast_db(fastx_path, out_db_dir, log=None):
    """Port of makeFqBlastDB.makeDb().

    ``out_db_dir`` is TBtools' ``outDBDir``: the directory that receives the
    database.  The database prefix is derived from the input file name
    (whitespace replaced by '_'), exactly as TBtools does; if a file with that
    name already exists, '.CJ' is appended to the prefix.

    Returns a dict with keys ``status`` (TBtools enum name), ``db_prefix``,
    ``files``, ``command``, ``exit_code`` and ``error``.
    """
    fastx_path = _require_file(fastx_path, "input FastX file")
    out_db_dir = os.fspath(out_db_dir)

    base_name = re.sub(r"[ \t\n\x0b\f\r]+", "_", os.path.basename(fastx_path))
    db_prefix = os.path.join(out_db_dir, base_name)
    if os.path.exists(db_prefix):
        db_prefix = db_prefix + ".CJ"

    result = {
        "status": _MAKE_DB_OUT_DIR,
        "db_prefix": db_prefix,
        "files": [],
        "command": None,
        "exit_code": None,
        "error": "",
    }

    if not os.path.isdir(out_db_dir):
        result["error"] = f"output database directory does not exist: {out_db_dir}"
        _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
        return result

    fx_type = _check_fx_type(fastx_path)
    try:
        if fx_type == "Fastq":
            _fq_to_fa(fastx_path, db_prefix)
        elif fx_type == "Fasta":
            shutil.copyfile(fastx_path, db_prefix)
        else:
            result["status"] = _MAKE_DB_TRANSFORM_ERR
            result["error"] = f"input is not FASTA or FASTQ: {fastx_path}"
            _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
            return result
    except OSError as error:
        result["status"] = _MAKE_DB_TRANSFORM_ERR
        result["error"] = str(error)
        _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
        return result

    if not _makeblastdb_available():
        result["status"] = _MAKE_DB_NO_MAKEBLASTDB
        result["error"] = "makeblastdb is not in PATH"
        _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
        return result

    local_name = os.path.basename(db_prefix)
    argv = [
        "makeblastdb",
        "-blastdb_version", "4",
        "-in", local_name,
        "-input_type", "fasta",
        "-dbtype", "nucl",
        "-out", local_name,
        "-parse_seqids",
    ]
    result["command"] = argv
    _emit(log, "[FqBlast] " + " ".join(argv))
    try:
        completed = subprocess.run(
            argv,
            cwd=out_db_dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            timeout=_TIMEOUT_SECONDS,
        )
        result["exit_code"] = completed.returncode
        for line in (completed.stdout or "").splitlines():
            _emit(log, f"[FqBlast] {line}")
    except OSError as error:
        result["status"] = _MAKE_DB_ERR
        result["error"] = str(error)
        _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
        return result

    # makeFqBlastDB deletes the intermediate FASTA unconditionally and does
    # not inspect makeblastdb's exit code.
    try:
        os.unlink(db_prefix)
    except OSError:
        pass

    try:
        result["files"] = [
            os.path.join(out_db_dir, name)
            for name in sorted(os.listdir(out_db_dir))
            if name.startswith(local_name + ".")
        ]
    except OSError:
        result["files"] = []

    result["status"] = _MAKE_DB_SUCCESS
    return result


# ---------------------------------------------------------------------------
# 2) conductFqBlast.initialize() / conductBlast()
# ---------------------------------------------------------------------------

def initialize_fq_blast_db(db_dir, log=None):
    """Port of conductFqBlast.initialize().

    Scans ``db_dir`` for ``*.nhr`` files and returns the database prefixes in
    the same form TBtools reports (numbered volumes are collapsed to their
    base prefix).  Returns a dict with ``status`` and ``db_prefixes``.
    """
    db_dir = os.fspath(db_dir)
    if not _blastn_available():
        _emit(log, f"[FqBlast] {_FQ_NO_BLASTN}: blastn is not in PATH")
        return {"status": _FQ_NO_BLASTN, "db_prefixes": []}
    if not (os.path.exists(db_dir) and os.path.isdir(db_dir)):
        _emit(log, f"[FqBlast] {_FQ_DB_DIR}: {db_dir}")
        return {"status": _FQ_DB_DIR, "db_prefixes": []}

    prefixes = []
    try:
        names = os.listdir(db_dir)
    except OSError as error:
        _emit(log, f"[FqBlast] {_FQ_BLASTN_ERR}: {error}")
        return {"status": _FQ_BLASTN_ERR, "db_prefixes": []}

    for name in names:
        if not name.endswith(".nhr"):
            continue
        path = os.path.join(db_dir, name)
        match = re.match(r"^(.*)[.]\d+\.nhr$", path)
        if match:
            prefix = match.group(1)
        else:
            prefix = re.sub(r".nhr$", "", path, count=1)
        if prefix not in prefixes:
            prefixes.append(prefix)

    if not prefixes:
        _emit(log, f"[FqBlast] {_FQ_NO_DB}: {db_dir}")
        return {"status": _FQ_NO_DB, "db_prefixes": []}
    return {"status": _FQ_SUCCESS, "db_prefixes": prefixes}


def blast_to_fastq(db_prefix, query_fasta, out_path, blast_short=True,
                   threads=2, evalue="1e-5", outfmt="5",
                   other_blast_opts="", log=None):
    """Port of conductFqBlast.conductBlast() (the panel's run phase).

    ``db_prefix`` is a prefix returned by :func:`initialize_fq_blast_db`.
    ``blast_short`` reproduces the panel's "Short Query Sequences(<=100bp)"
    checkbox: when true TBtools replaces both the e-value and the extra BLAST
    options with its short-query values.
    """
    db_prefix = os.fspath(db_prefix)
    if not db_prefix:
        raise ValueError("db_prefix is required")
    working_dir = os.path.dirname(db_prefix)
    if not working_dir:
        raise ValueError("db_prefix must include a directory")
    if not os.path.isdir(working_dir):
        raise ValueError(f"database directory does not exist: {working_dir}")
    db_name = os.path.basename(db_prefix)
    if not (
        os.path.isfile(os.path.join(working_dir, db_name + ".nhr"))
        or os.path.isfile(os.path.join(working_dir, db_name + ".00.nhr"))
    ):
        raise ValueError(f"BLAST database not found: {db_prefix}")

    query_fasta = _require_file(query_fasta, "query FASTA")
    out_path = os.fspath(out_path)
    if out_path == "":
        raise ValueError("out_path is required")
    if os.path.isdir(out_path):
        raise ValueError(f"out_path is a directory: {out_path}")

    out_fmt = _normalise_out_fmt(outfmt)
    threads = int(threads)
    evalue = str(evalue)

    result = {
        "status": _FQ_SUCCESS,
        "out_path": out_path,
        "db_prefix": db_prefix,
        "blast_type": "blastn",
        "out_fmt": out_fmt,
        "command": None,
        "exit_code": None,
        "queries": 0,
        "hits": 0,
        "error": "",
    }

    if not _blastn_available():
        result["status"] = _FQ_NO_BLASTN
        result["error"] = "blastn is not in PATH"
        _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
        return result

    if _check_fx_type(query_fasta) != "Fasta":
        result["status"] = _FQ_NOT_FASTA
        result["error"] = f"query is not FASTA: {query_fasta}"
        _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
        return result

    if blast_short:
        other_blast_opts = _SHORT_QUERY_OPTS
        evalue = "1000"
    blast_opts = _split_options(other_blast_opts)

    query_handle, query_tmp = tempfile.mkstemp(
        prefix="TBtools", suffix="query", dir=working_dir
    )
    os.close(query_handle)
    out_handle, out_tmp = tempfile.mkstemp(
        prefix="TBtools", suffix="out", dir=working_dir
    )
    os.close(out_handle)

    try:
        shutil.copyfile(query_fasta, query_tmp)
        argv = [
            "blastn",
            "-max_target_seqs", "1000000",
            "-query", os.path.basename(query_tmp),
            "-db", db_name,
            "-outfmt", out_fmt,
            "-out", os.path.basename(out_tmp),
            "-num_threads", str(threads),
            "-evalue", evalue,
        ]
        argv.extend(blast_opts)
        result["command"] = argv
        _emit(log, "[FqBlast] " + " ".join(argv))
        try:
            completed = subprocess.run(
                argv,
                cwd=working_dir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                errors="replace",
                timeout=_TIMEOUT_SECONDS,
            )
            result["exit_code"] = completed.returncode
            for line in (completed.stdout or "").splitlines():
                _emit(log, f"[FqBlast] {line}")
            # TBtools copies the temporary output even when blastn fails.
            parent = os.path.dirname(os.path.abspath(out_path))
            if parent:
                os.makedirs(parent, exist_ok=True)
            shutil.copyfile(out_tmp, out_path)
        except OSError as error:
            result["status"] = _FQ_BLASTN_ERR
            result["error"] = str(error)
            _emit(log, f"[FqBlast] {result['status']}: {result['error']}")
            return result
    finally:
        for path in (query_tmp, out_tmp):
            try:
                os.unlink(path)
            except OSError:
                pass

    result["queries"], result["hits"] = _outfmt_counts(out_fmt, out_path)
    return result


# ---------------------------------------------------------------------------
# 3) MakeFastaIndex + SeqExtracterAccordingFAindex (used by regionBlast)
# ---------------------------------------------------------------------------

class _IndexedSequence:
    __slots__ = ("name", "seq", "length", "offset", "base_per_line",
                 "line_width")

    def __init__(self, name, seq, length, offset, base_per_line, line_width):
        self.name = name
        self.seq = seq
        self.length = length
        self.offset = offset
        self.base_per_line = base_per_line
        self.line_width = line_width


def _iter_raw_fasta_records(path):
    """Light FastaChunkReader-style reader for the formatter.

    Yields ``(header_without_gt, sequence_without_whitespace)``.  Only a '>'
    at the start of a line starts a record.
    """
    header = None
    chunks = []
    with _open_fastx(path) as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:]
                chunks = []
            elif header is not None:
                chunks.append(
                    "".join(ch for ch in line if ch not in " \t\r\n")
                )
            else:
                # FastaChunkReader would treat a leading non-header line as
                # header text; only valid FASTA input is supported here.
                header = line
                chunks = []
    if header is not None:
        yield header, "".join(chunks)


def _format_big_fasta(in_fa, out_fa):
    """Port of MakeFastaIndex.FormatBigFastaFileAndMakeIndex()."""
    offset = 0
    index_lines = []
    with open(out_fa, "w", encoding="utf-8", newline="\n") as writer:
        for header, seq in _iter_raw_fasta_records(in_fa):
            header_text = ">" + header + "\n"
            writer.write(header_text)
            offset += len(header_text.encode("utf-8"))
            lines = [
                seq[start:start + _FASTA_LINE_WIDTH]
                for start in range(0, len(seq), _FASTA_LINE_WIDTH)
            ]
            for line in lines:
                writer.write(line + "\n")
            length = len(seq)
            index_lines.append(
                f"{header}\t{length}\t{offset}\t{_FASTA_LINE_WIDTH}"
                f"\t{_FASTA_LINE_BYTES}\n"
            )
            for line in lines:
                offset += len(line.encode("utf-8")) + 1
    with open(out_fa + ".fai", "w", encoding="utf-8", newline="\n") as writer:
        writer.writelines(index_lines)


def _load_index(formatted_fa, index_path):
    """Port of MakeFastaIndex.FAindexInit() + the indexed sequence reads."""
    entries = {}
    try:
        with open(index_path, "r", encoding="utf-8", errors="replace") as handle:
            index_lines = handle.read().splitlines()
    except OSError:
        return entries

    parsed = []
    for line in index_lines:
        if line == "":
            continue
        info = line.split("\t")
        if len(info) < 5:
            continue
        name = "\t".join(info[:-4])
        length = int(info[-4])
        offset = int(info[-3])
        base_per_line = int(info[-2])
        line_width = int(info[-1])
        key = re.split(r"\s+", info[0])[0] if info[0] else ""
        parsed.append((key, name, length, offset, base_per_line, line_width))

    with open(formatted_fa, "rb") as handle:
        for key, name, length, offset, base_per_line, line_width in parsed:
            byte_count = (
                (length // base_per_line) * line_width
                + (length % base_per_line)
            )
            handle.seek(offset)
            raw = handle.read(byte_count) if byte_count else b""
            text = raw.decode("utf-8", errors="replace")
            if text.endswith("\n"):
                text = text[:-1]
            seq = "".join(ch for ch in text if ch not in " \t\r\n")
            entries[key] = _IndexedSequence(
                name, seq, length, offset, base_per_line, line_width
            )
    return entries


def _prepare_genome_index(genome):
    """Format + index one genome like regionBlast.process() does."""
    absolute = os.path.abspath(genome)
    formatted = absolute + ".TBtools.fa"
    index_path = absolute + ".TBtools.fa.fai"
    if not (os.path.isfile(formatted) and os.path.isfile(index_path)):
        _format_big_fasta(genome, formatted)
    return _load_index(formatted, index_path)


def _common_nuc_format(seq, width=_FASTA_LINE_WIDTH):
    """Port of CommonNuc.format(String, int)."""
    cleaned = "".join(ch for ch in seq if ch not in " \t\r\n")
    if not cleaned:
        return ""
    lines = [
        cleaned[start:start + width]
        for start in range(0, len(cleaned), width)
    ]
    return "\n".join(lines)


def _reverse_complement(seq):
    """Port of Fasta.getRevAndComp() (DNA; unknown -> N/n)."""
    complement = {
        "A": "T", "a": "t", "T": "A", "t": "a",
        "C": "G", "c": "g", "G": "C", "g": "c",
        "U": "A", "u": "a",
    }
    out = []
    for char in reversed(seq):
        if char in complement:
            out.append(complement[char])
        elif char in " \t\r\n":
            continue
        elif char.islower():
            out.append("n")
        else:
            out.append("N")
    return "".join(out)


def _extract_subseq(entries, name, start, end):
    """Port of SeqExtracterAccordingFAindex.getOneFastaSubSeq(..., zeroStart).

    Returns ``(header, sequence)`` or ``None`` when the sequence is missing or
    the start is past the end.  ``start``/``end`` are 0-based, end-exclusive,
    and a start greater than the end selects the reverse complement.
    """
    reverse = start > end
    low, high = (end, start) if reverse else (start, end)
    entry = entries.get(name)
    if entry is None:
        return None
    if low < 0:
        low = 0
    high_end = high - 1
    if low > entry.length:
        return None
    if high_end >= entry.length:
        high_end = entry.length - 1
    if high_end + 1 < low:
        piece = ""
    else:
        piece = entry.seq[low:high_end + 1]
    if reverse:
        coords = f"{high_end + 1} {low + 1}"
        piece = _common_nuc_format(_reverse_complement(piece))
    else:
        coords = f"{low + 1} {high_end + 1}"
        piece = _common_nuc_format(piece)
    header = _java_trim(entry.name + " " + coords)
    return header, piece


# ---------------------------------------------------------------------------
# 4) regionBlast.process()
# ---------------------------------------------------------------------------

def regions_blast(genome_a, genome_b, region_info, out_tab6,
                  blast_type="blastn", evalue=1e-5, threads=2,
                  other_makedb_opts="", other_blast_opts="", log=None):
    """Port of regionBlast.process() ("Regions Between Two Genomes").

    ``region_info`` is the six-column tab-delimited
    ``chrA<TAB>startA<TAB>endA<TAB>chrB<TAB>startB<TAB>endB`` table; the
    coordinates are 0-based and end-exclusive (``zeroStart=true`` in
    regionBlast), and ``start > end`` selects the reverse complement.
    ``blast_type`` is the panel's ``blastn``/``tblastx`` choice.
    ``other_makedb_opts``/``other_blast_opts`` correspond to the panel's
    "OtherDbOpts"/"OtherBlastOpts" fields.  TBtools never forwards those
    fields to regionBlast (its CompareTwoSeqSet is configured without them),
    so they are accepted for page compatibility but deliberately ignored;
    this keeps the generated table identical to TBtools.

    Returns a dict with ``status``, ``out_path``, ``regions`` and ``rows``.
    Raises ValueError for missing/invalid inputs and RuntimeError when the
    underlying CompareTwoSeqSet port cannot run.
    """
    genome_a = _require_file(genome_a, "genome A")
    genome_b = _require_file(genome_b, "genome B")
    region_info = _require_file(region_info, "region info table")
    out_tab6 = os.fspath(out_tab6)
    if out_tab6 == "":
        raise ValueError("out_tab6 is required")
    if os.path.isdir(out_tab6):
        raise ValueError(f"out_tab6 is a directory: {out_tab6}")
    if blast_type not in ("blastn", "tblastx"):
        raise ValueError(f"Unsupported blast type: {blast_type!r}")
    if other_makedb_opts or other_blast_opts:
        _emit(
            log,
            "[RegionBlast] OtherDbOpts/OtherBlastOpts are ignored: TBtools "
            "regionBlast does not forward them.",
        )
    threads = int(threads)
    try:
        evalue_value = float(evalue)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid e-value: {evalue!r}") from error

    entries_a = _prepare_genome_index(genome_a)
    entries_b = _prepare_genome_index(genome_b)
    evalue_text = _java_double_str(evalue_value)

    parent = os.path.dirname(os.path.abspath(out_tab6))
    if parent:
        os.makedirs(parent, exist_ok=True)

    regions = 0
    rows = 0
    with open(region_info, "r", encoding="utf-8", errors="replace") as reader, \
            open(out_tab6, "w", encoding="utf-8", newline="\n") as writer:
        for raw in reader:
            line = raw.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            if line.startswith("#") or re.fullmatch(r"\s*", line):
                continue
            cols = _java_split_tab(line)
            if len(cols) < 6:
                _emit(
                    log,
                    f"[RegionBlast] [Warning]: Skip line:[{line}] which "
                    "contains less than six columns...",
                )
                continue
            chr_a = cols[0]
            try:
                start_a = int(cols[1])
                end_a = int(cols[2])
                chr_b = cols[3]
                start_b = int(cols[4])
                end_b = int(cols[5])
            except ValueError as error:
                raise ValueError(
                    f"Invalid region-info coordinates in line: {line!r}"
                ) from error

            fasta_a = _extract_subseq(entries_a, chr_a, start_a, end_a)
            if fasta_a is None:
                raise ValueError(
                    f"Region sequence not found in genome A: {chr_a} "
                    f"{start_a} {end_a}"
                )
            fasta_b = _extract_subseq(entries_b, chr_b, start_b, end_b)
            if fasta_b is None:
                raise ValueError(
                    f"Region sequence not found in genome B: {chr_b} "
                    f"{start_b} {end_b}"
                )

            tmp_a_handle, tmp_a = tempfile.mkstemp(prefix="tmpFileA", suffix="fa")
            os.close(tmp_a_handle)
            tmp_b_handle, tmp_b = tempfile.mkstemp(prefix="tmpFileB", suffix="fa")
            os.close(tmp_b_handle)
            tmp_result_handle, tmp_result = tempfile.mkstemp(
                prefix="tmpResult", suffix="tab"
            )
            os.close(tmp_result_handle)
            try:
                with open(tmp_a, "w", encoding="utf-8", newline="\n") as handle:
                    handle.write(
                        ">" + chr_a + "#==#" + str(start_a) + "#==#"
                        + str(end_a) + " " + fasta_a[0] + "\n"
                    )
                    handle.write(fasta_a[1] + "\n")
                with open(tmp_b, "w", encoding="utf-8", newline="\n") as handle:
                    handle.write(
                        ">" + chr_b + "#==#" + str(start_b) + "#==#"
                        + str(end_b) + " " + fasta_b[0] + "\n"
                    )
                    handle.write(fasta_b[1] + "\n")

                compare = _two_set_compare(
                    tmp_a, tmp_b, tmp_result, blast_type,
                    threads, evalue_text, "", "", "", "", "6",
                    False, False, log,
                )
                if compare["status"] != "SUCCESS":
                    raise RuntimeError(
                        "BLAST failed for region "
                        f"{chr_a}:{start_a}-{end_a} vs "
                        f"{chr_b}:{start_b}-{end_b}: {compare['status']} "
                        f"{compare.get('error', '')}"
                    )

                with open(tmp_result, "r", encoding="utf-8",
                          errors="replace") as result_reader:
                    for result_line in result_reader:
                        result_line = result_line.rstrip("\n")
                        if result_line.endswith("\r"):
                            result_line = result_line[:-1]
                        blast_cols = _java_split_tab(result_line)
                        if len(blast_cols) < 10:
                            continue
                        region_a = blast_cols[0].split("#==#")
                        region_b = blast_cols[1].split("#==#")
                        if len(region_a) < 2 or len(region_b) < 2:
                            continue
                        blast_cols[0] = region_a[0]
                        blast_cols[1] = region_b[0]
                        offset_a = int(region_a[1])
                        offset_b = int(region_b[1])
                        blast_cols[6] = str(int(blast_cols[6]) + offset_a)
                        blast_cols[7] = str(int(blast_cols[7]) + offset_a)
                        blast_cols[8] = str(int(blast_cols[8]) + offset_b)
                        blast_cols[9] = str(int(blast_cols[9]) + offset_b)
                        writer.write("\t".join(blast_cols) + "\n")
                        rows += 1
                regions += 1
            finally:
                for path in (tmp_a, tmp_b, tmp_result):
                    try:
                        os.unlink(path)
                    except OSError:
                        pass

    return {
        "status": "SUCCESS",
        "out_path": out_tab6,
        "regions": regions,
        "rows": rows,
    }


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    apply_blast_defaults, evalue_text,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_OUTFMT_MAP_FQ = {
    "XML (outfmt 5)": "5",
    "Tabular (outfmt 7)": "7",
    "Pairwise (outfmt 0)": "0",
}


class SeveralSequencesToFastqController(GxfPageController):
    def setup(self):
        self.subject_entry = self.builder.get_object("subject_fastx_entry")
        self.subject_btn = self.builder.get_object("subject_fastx_btn")
        self.db_entry = self.builder.get_object("db_dir_entry")
        self.db_btn = self.builder.get_object("db_dir_btn")
        self.query_view = self.builder.get_object("query_textview")
        self.output_entry = self.builder.get_object("output_blast_entry")
        self.output_btn = self.builder.get_object("output_blast_btn")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.outfmt_combo = self.builder.get_object("outfmt_combo")
        self.blast_opts_entry = self.builder.get_object("blast_opts_entry")
        self.short_check = self.builder.get_object("blast_short_check")
        apply_blast_defaults(self.evalue_entry)

        bind_file_chooser(
            self.subject_btn, self.subject_entry, self.window,
            mode="open", title="Select Subject FastQ/FASTA File",
        )
        bind_file_chooser(
            self.db_btn, self.db_entry, self.window,
            mode="folder", title="Select Database Output Directory",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BLAST Result",
        )
        for entry, is_output in (
            (self.subject_entry, False),
            (self.db_entry, True),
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
        subject = self.subject_entry.get_text().strip()
        db_dir = self.db_entry.get_text().strip()
        if not subject or not os.path.isfile(subject):
            self._append_log(
                f"[BlastToFastq] Error: subject FastQ/FASTA not found: "
                f"{subject or '(not set)'}"
            )
            return
        buffer = self.query_view.get_buffer()
        query_text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        ).lstrip()
        if not query_text.strip():
            self._append_log(
                "[BlastToFastq] Error: the query sequence set is empty."
            )
            return
        if not db_dir:
            db_dir = os.path.join(
                os.path.dirname(subject) or ".",
                os.path.splitext(os.path.basename(subject))[0] + ".fqBLASTDB",
            )
        os.makedirs(db_dir, exist_ok=True)
        out_fmt = _OUTFMT_MAP_FQ.get(
            self.outfmt_combo.get_active_id() or "XML (outfmt 5)", "5"
        )
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            out_path = os.path.join(
                db_dir,
                os.path.splitext(os.path.basename(subject))[0]
                + ".fqblast" + (".xml" if out_fmt == "5" else ".txt"),
            )
        threads = int(self.threads_spin.get_value())
        blast_short = self.short_check.get_active()

        work_dir = tempfile.mkdtemp(prefix="gntools_fqblast_")
        query_path = os.path.join(work_dir, "query.fa")
        with open(query_path, "w", encoding="utf-8") as writer:
            writer.write(
                query_text if query_text.startswith(">")
                else ">Query\n" + query_text
            )
            if not query_text.endswith("\n"):
                writer.write("\n")

        self._append_log(
            f"[BlastToFastq] Starting: {subject} -> database {db_dir}, "
            f"result {out_path}"
        )

        def work():
            try:
                db_result = make_fq_blast_db(subject, db_dir, log=self._append_log)
                if db_result["status"] != "Success":
                    return None, db_result
                resolved_dir = db_dir
                init = initialize_fq_blast_db(resolved_dir, log=self._append_log)
                prefixes = init.get("db_prefixes") or []
                prefix = prefixes[0] if prefixes else (db_result.get("db_prefix") or "")
                result = blast_to_fastq(
                    prefix, query_path, out_path,
                    blast_short=blast_short, threads=threads,
                    evalue=evalue_text(self.evalue_entry),
                    outfmt=out_fmt,
                    other_blast_opts=self.blast_opts_entry.get_text().strip(),
                    log=self._append_log,
                )
                return result, db_result
            finally:
                shutil.rmtree(work_dir, ignore_errors=True)

        def done(payload, error):
            if error is not None:
                self._append_log(f"[BlastToFastq] Error: {error}")
                self._set_result(f"# Several Sequences to FastQ\n\nError:\n{error}\n")
                return
            result, db_result = payload
            if result is None:
                self._append_log(
                    f"[BlastToFastq] Database build failed: "
                    f"{db_result['status']} {db_result.get('error', '')}"
                )
                self._set_result(
                    "# Several Sequences to FastQ\n"
                    f"Database status: {db_result['status']}\n"
                    f"Error: {db_result.get('error', '')}\n"
                )
                return
            self._append_log(
                f"[BlastToFastq] {result['status']}: {result['queries']} "
                f"query(s), {result['hits']} hit(s), exit "
                f"{result['exit_code']}."
            )
            self._append_log(f"[BlastToFastq] Output: {result['out_path']}")
            self._set_result(
                "# Several Sequences to FastQ\n"
                f"Subject: {subject}\n"
                f"Database directory: {db_dir}\n"
                f"Database status: {db_result['status']}\n"
                f"BLAST status: {result['status']}\n"
                f"Result: {result['out_path']}\n"
                f"Queries: {result['queries']}\n"
                f"Hits: {result['hits']}\n"
                f"BLAST exit code: {result['exit_code']}\n"
                f"Short-BLAST mode: {blast_short}\n"
            )

        self.run_in_background(work, done)


class RegionsBetweenTwoGenomesController(GxfPageController):
    def setup(self):
        self.genome_a_entry = self.builder.get_object("genome_a_entry")
        self.genome_a_btn = self.builder.get_object("genome_a_btn")
        self.genome_b_entry = self.builder.get_object("genome_b_entry")
        self.genome_b_btn = self.builder.get_object("genome_b_btn")
        self.region_entry = self.builder.get_object("region_info_entry")
        self.region_btn = self.builder.get_object("region_info_btn")
        self.output_entry = self.builder.get_object("output_tab6_entry")
        self.output_btn = self.builder.get_object("output_tab6_btn")
        self.blast_combo = self.builder.get_object("blast_type_combo")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        apply_blast_defaults(self.evalue_entry)

        for btn, entry, title in (
            (self.genome_a_btn, self.genome_a_entry, "Select Genome A FASTA"),
            (self.genome_b_btn, self.genome_b_entry, "Select Genome B FASTA"),
            (self.region_btn, self.region_entry, "Select Region Info Table"),
        ):
            bind_file_chooser(btn, entry, self.window, mode="open", title=title)
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Tab6 Table",
        )
        for entry, is_output in (
            (self.genome_a_entry, False),
            (self.genome_b_entry, False),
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
        genome_a = self.genome_a_entry.get_text().strip()
        genome_b = self.genome_b_entry.get_text().strip()
        region_info = self.region_entry.get_text().strip()
        for label, path in (
            ("genome A", genome_a), ("genome B", genome_b),
            ("region info", region_info),
        ):
            if not path or not os.path.isfile(path):
                self._append_log(
                    f"[GenomeRegions] Error: {label} file not found: "
                    f"{path or '(not set)'}"
                )
                return
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            stem = os.path.splitext(os.path.basename(genome_a))[0]
            out_path = os.path.join(
                os.path.dirname(genome_a) or ".", stem + ".regions.blast.txt"
            )
        blast_type = self.blast_combo.get_active_id() or "blastn"
        self._append_log(
            f"[GenomeRegions] Starting: {blast_type} {genome_a} vs {genome_b} "
            f"-> {out_path}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GenomeRegions] Error: {error}")
                self._set_result(f"# Regions Between Two Genomes\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GenomeRegions] Finished: {stats['regions']} region(s), "
                f"{stats['rows']} row(s)."
            )
            self._append_log(f"[GenomeRegions] Output: {stats['out_path']}")
            self._set_result(
                "# Regions Between Two Genomes\n"
                f"Genome A: {genome_a}\n"
                f"Genome B: {genome_b}\n"
                f"Region info: {region_info}\n"
                f"Program: {blast_type}\n"
                f"Output table: {stats['out_path']}\n"
                f"Regions: {stats['regions']}\n"
                f"Rows: {stats['rows']}\n"
            )

        self.run_in_background(
            lambda: regions_blast(
                genome_a, genome_b, region_info, out_path,
                blast_type=blast_type,
                evalue=evalue_text(self.evalue_entry),
                threads=int(self.threads_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
