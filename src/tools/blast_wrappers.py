# blast_wrappers.py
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
# Core-only Python ports of TBtools' BLAST wrappers:
#
#   * CompareTwoSeqSet.compare()  -- "Blast Compare 2 Seq [Sets]" /
#     "Blast Several Sequences 2 A Big Database" pages.
#   * ReciprocalBlast.conductBlast() -- "Reciprocal BLAST" page, including
#     the DiamondWrapper code path and the SelfDefinedTable round-trip.
#
# Both ports call the native NCBI BLAST+ executables (and diamond, when
# requested) with argument lists, never through a shell.  The Java sources
# are the reference for command construction, output naming and the
# intermediate table format, so the generated files are byte-compatible.

import gzip
import math
import os
import re
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from decimal import Decimal

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    DEFAULT_ALIGNMENTS_TEXT, DEFAULT_EVALUE, DEFAULT_HITS_TEXT,
    DEFAULT_OUTFMT, apply_blast_defaults, blast_outfmt,
    blast_program_for_types, detect_fasta_type, evalue_text, head_lines,
    max_threads, run_process, run_cancellable,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_BLAST_TYPES = ("blastn", "blastp", "blastx", "tblastn", "tblastx")

# ToolProcessRunner timeouts in the Java code are seven days; keep a sane
# upper bound but do not time out normal runs.
_TIMEOUT_SECONDS = 7 * 24 * 60 * 60

# SelfDefinedTableReader defaults (used by ReciprocalBlast without setters).
_TABLE_MIN_QCOV = 0.0
_TABLE_MAX_EVALUE = 1.0e-5


# ---------------------------------------------------------------------------
# Small helpers shared by both workflows
# ---------------------------------------------------------------------------

def _emit(log, message):
    if log is None:
        return
    try:
        log(message)
    except TypeError:
        # A file-like object was supplied instead of a callable.
        log.write(message + "\n")


def _java_trim(text):
    """Java String.trim(): only strips chars <= U+0020."""
    start = 0
    end = len(text)
    while start < end and text[start] <= " ":
        start += 1
    while end > start and text[end - 1] <= " ":
        end -= 1
    return text[start:end]


def _java_split_tab(line):
    """Java String.split("\\t"): trailing empty fields are dropped."""
    parts = line.split("\t")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def _java_double_str(value):
    """Java Double.toString(double) formatting.

    Python's repr() and Java 17's Double.toString() both yield the shortest
    round-tripping decimal, but they choose different notation thresholds and
    exponent spellings.  Normalise Python's shortest digits to Java's rules:
    plain decimal for 1e-3 <= |x| < 1e7, otherwise d.dddEexp without '+' and
    with at least one fractional digit.
    """
    value = float(value)
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    if value == 0.0:
        return "-0.0" if math.copysign(1.0, value) < 0 else "0.0"
    if abs(value) == 5e-324:
        # Java 17 renders the smallest subnormal as 4.9E-324 while Python's
        # shortest repr is 5e-324; both round-trip to the same double.
        return ("-" if value < 0 else "") + "4.9E-324"

    sign = "-" if value < 0 else ""
    decimal = Decimal(repr(abs(value)))
    digits = list(decimal.as_tuple().digits)
    exponent = decimal.as_tuple().exponent

    # Leading zeros do not change the value; trailing zeros do.
    while len(digits) > 1 and digits[0] == 0:
        digits.pop(0)
    while len(digits) > 1 and digits[-1] == 0:
        digits.pop()
        exponent += 1

    digit_text = "".join(str(d) for d in digits)
    exp10 = exponent + len(digits) - 1

    if -3 <= exp10 < 7:
        if exponent == 0:
            return sign + digit_text + ".0"
        if exponent > 0:
            return sign + digit_text + ("0" * exponent) + ".0"
        fraction_len = -exponent
        if len(digit_text) > fraction_len:
            integer_part = digit_text[:-fraction_len]
            fraction_part = digit_text[-fraction_len:]
        else:
            integer_part = "0"
            fraction_part = ("0" * (fraction_len - len(digit_text))) + digit_text
        return sign + integer_part + "." + fraction_part

    if len(digit_text) == 1:
        mantissa = digit_text + ".0"
    else:
        mantissa = digit_text[0] + "." + digit_text[1:]
    return sign + mantissa + "E" + str(exp10)


def _split_options(options):
    """Split an option string exactly like CompareTwoSeqSet.appendOptions."""
    if options is None:
        return []
    options = str(options)
    if not options.strip():
        return []
    pattern = re.compile(r'"([^"]*)"|\'([^\']*)\'|(\S+)')
    result = []
    for match in pattern.finditer(options):
        if match.group(1) is not None:
            result.append(match.group(1))
        elif match.group(2) is not None:
            result.append(match.group(2))
        else:
            result.append(match.group(3))
    return result


def _open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _iter_fasta_records(path):
    """Yield (id, sequence_text) mirroring FastaReader/Fasta.

    ``id`` is the trimmed header with the leading '>' removed; the sequence
    text keeps one '\\n' after every sequence line, as FastaReader does.
    Comment and blank lines are skipped, as BioFileReader does.
    """
    header = None
    started = False
    chunks = []
    with _open_text(path) as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.endswith("\r"):
                line = line[:-1]
            if line == "" or re.fullmatch(r"\s*", line) or line.startswith("#"):
                continue
            if line.startswith(">"):
                if started:
                    yield header, "".join(chunks)
                header = _java_trim(line)[1:]
                started = True
                chunks = []
            elif not started:
                # FastaReader treats the first non-skipped line as the id
                # even when it lacks the '>' marker.
                header = _java_trim(line)
                started = True
                chunks = []
            else:
                chunks.append(line + "\n")
    if started:
        yield header, "".join(chunks)


def _format_id(header):
    """Fasta.getFormatId(): first whitespace-delimited token of the id."""
    if header.startswith(">"):
        header = header[1:]
    return re.split(r"\s+", header, maxsplit=1)[0] if header else ""


def _guess_is_nucl(path):
    """Port of GuessMolecularType.isNuclFile()/isNucl()."""
    first = None
    for _identifier, sequence in _iter_fasta_records(path):
        first = sequence
        break
    if first is None:
        return False
    sequence = first.replace("\n", "").replace("\r", "")
    if not sequence:
        return False
    limit = min(2000, len(sequence) - 1)
    if limit <= 0:
        limit = len(sequence)
    sample = sequence[:limit]
    total = 0
    nucleotide = 0
    for char in sample:
        if char == "-":
            continue
        total += 1
        if char in "ACGTUNacgtun":
            nucleotide += 1
    if total == 0:
        return False
    return (nucleotide / total) >= 0.8


def _normalise_out_fmt(out_fmt):
    """Map the plugin panel's labels ('BlastXML'/'Pairwise'/'Table') to BLAST."""
    if isinstance(out_fmt, bool):
        raise ValueError(f"Unsupported BLAST outfmt: {out_fmt!r}")
    if isinstance(out_fmt, int):
        return str(out_fmt)
    text = str(out_fmt).strip()
    if re.fullmatch(r"\d+", text):
        return text
    lowered = text.lower()
    if lowered in ("xml", "blastxml", "blast_xml") or lowered.startswith("xml"):
        return "5"
    if lowered in ("json",) or lowered.startswith("json"):
        return "15"
    if lowered.startswith("tabular") or lowered.startswith("table"):
        return "6"
    if lowered.startswith("pairwise"):
        return "0"
    raise ValueError(f"Unsupported BLAST outfmt: {out_fmt!r}")


def _resolve_blast_type(blast_type, query_fasta, subject_fasta):
    if blast_type is None or str(blast_type).strip() == "":
        query_nucl = _guess_is_nucl(query_fasta)
        subject_nucl = _guess_is_nucl(subject_fasta)
        if query_nucl and subject_nucl:
            return "blastn", subject_nucl
        if query_nucl and not subject_nucl:
            return "blastx", subject_nucl
        if not query_nucl and subject_nucl:
            return "tblastn", subject_nucl
        return "blastp", subject_nucl
    blast_type = str(blast_type).strip()
    if blast_type not in _BLAST_TYPES:
        raise ValueError(f"Unsupported BLAST type: {blast_type!r}")
    return blast_type, _guess_is_nucl(subject_fasta)


def _require_file(path, label):
    if path is None or str(path) == "":
        raise ValueError(f"{label} is required")
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise ValueError(f"{label} does not exist: {path}")
    return path


def _run_command(argv, cwd, log, label, allow_failure=False):
    _emit(log, "[BLAST] " + " ".join(argv))
    try:
        completed = run_process(
            argv,
            cwd=cwd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            timeout=_TIMEOUT_SECONDS,
        )
    except FileNotFoundError as error:
        raise RuntimeError(f"{label} executable not found: {argv[0]}") from error
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f"{label} timed out: {error}") from error
    output = completed.stdout or ""
    if output:
        for line in output.splitlines():
            _emit(log, f"[BLAST] {line}")
    if completed.returncode != 0 and not allow_failure:
        raise RuntimeError(
            f"{label} failed (exit={completed.returncode}): {_java_trim(output)}"
        )
    return output, completed.returncode


def _link_or_copy(source, destination):
    if os.path.exists(destination):
        return
    try:
        os.link(source, destination)
    except OSError:
        shutil.copyfile(source, destination)


def _count_xml(xml_path):
    """Return (query_count, hit_count) for a BLAST XML file, or (0, 0)."""
    try:
        tree = ET.parse(xml_path)
    except ET.ParseError:
        try:
            with open(xml_path, "r", encoding="utf-8", errors="replace") as handle:
                text = handle.read().replace("& ", "&amp; ")
            root = ET.fromstring(text)
        except (ET.ParseError, OSError):
            return 0, 0
    except OSError:
        return 0, 0
    else:
        root = tree.getroot()
    iterations = root.findall("./BlastOutput_iterations/Iteration")
    hits = 0
    for iteration in iterations:
        hits += len(iteration.findall("./Iteration_hits/Hit"))
    return len(iterations), hits


def _count_table(table_path):
    """Approximate record counts for tabular output."""
    queries = 0
    rows = 0
    seen = set()
    try:
        with open(table_path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\n")
                if not line or line.startswith("#"):
                    continue
                rows += 1
                first = line.split("\t", 1)[0]
                if first not in seen:
                    seen.add(first)
                    queries += 1
    except OSError:
        return 0, 0
    return queries, rows


def _count_json(path):
    import json
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            data = json.load(handle)
    except (OSError, ValueError):
        return 0, 0
    queries = 0
    hits = 0

    def walk(node):
        nonlocal queries, hits
        if isinstance(node, dict):
            if "query_title" in node:
                queries += 1
            hit_list = node.get("hits")
            if isinstance(hit_list, list):
                hits += len(hit_list)
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(data)
    return queries, hits


def _outfmt_counts(out_fmt, path):
    if out_fmt == "5":
        return _count_xml(path)
    if out_fmt == "15":
        return _count_json(path)
    return _count_table(path)


# ---------------------------------------------------------------------------
# makeblastdb / BLAST execution (CompareTwoSeqSet.compare)
# ---------------------------------------------------------------------------

def _complete_database(directory, database, nucleotide):
    """Port of CompareTwoSeqSet.hasCompleteDatabase()."""
    kind = "n" if nucleotide else "p"
    alias = os.path.join(directory, database + "." + kind + "al")
    prefixes = []
    if os.path.isfile(alias):
        try:
            with open(alias, "r", encoding="utf-8", errors="replace") as handle:
                for line in handle:
                    trimmed = line.strip()
                    if not re.match(r"DBLIST\s+.*", trimmed):
                        continue
                    for match in re.finditer(r'"([^"]+)"|(\S+)', trimmed[6:]):
                        prefix = match.group(1) if match.group(1) is not None else match.group(2)
                        if not re.fullmatch(re.escape(database) + r"\.[0-9]+", prefix):
                            return False
                        prefixes.append(prefix)
        except OSError:
            prefixes = []
    else:
        prefixes.append(database)
    if not prefixes:
        return False
    for prefix in prefixes:
        for extension in ("hr", "in", "sq"):
            index = os.path.join(directory, prefix + "." + kind + extension)
            if not (os.path.isfile(index) and os.path.getsize(index) != 0):
                return False
    return True


def _build_database(subject_fasta, work_dir, db_name, nucleotide,
                    makeblastdb_opts, log):
    subject_name = os.path.basename(subject_fasta)
    local_subject = os.path.join(work_dir, subject_name)
    if os.path.abspath(local_subject) != os.path.abspath(subject_fasta):
        _link_or_copy(subject_fasta, local_subject)

    argv = [
        "makeblastdb",
        "-blastdb_version", "4",
        "-in", subject_name,
        "-input_type", "fasta",
        "-dbtype", "nucl" if nucleotide else "prot",
        "-out", db_name,
    ]
    argv.extend(makeblastdb_opts)
    _run_command(argv, work_dir, log, "makeblastdb")
    if not _complete_database(work_dir, db_name, nucleotide):
        raise RuntimeError(
            f"makeblastdb did not create a complete database in {work_dir}"
        )
    return argv


def _run_blast(blast_type, query_fasta, work_dir, db_name, out_path,
               out_fmt, threads, evalue, num_hits, num_alignments,
               blast_opts, log):
    # CompareTwoSeqSet passes the query as a plain filename (-query) and the
    # temporary output as a plain filename (-out), both relative to the
    # database directory.  Neither name leaks into the BLAST output files.
    query_argument = os.path.abspath(query_fasta)
    handle, temporary_path = tempfile.mkstemp(
        prefix="TBtools", suffix=".blastOut", dir=work_dir
    )
    os.close(handle)
    try:
        temporary_name = os.path.basename(temporary_path)
        argv = [
            blast_type,
            "-query", query_argument,
            "-db", db_name,
            "-outfmt", out_fmt,
            "-out", temporary_name,
            "-num_threads", str(threads),
            "-evalue", str(evalue),
        ]
        if str(num_hits) != "":
            if int(out_fmt) <= 4:
                argv.extend(["-num_descriptions", str(num_hits)])
                alignment_count = str(num_alignments) if str(num_alignments) != "" else str(num_hits)
                argv.extend(["-num_alignments", alignment_count])
            else:
                argv.extend(["-max_target_seqs", str(num_hits)])
        argv.extend(blast_opts)
        # CompareTwoSeqSet ignores the BLAST exit code (it still copies the
        # temporary output file and reports SUCCESS), so mirror that here.
        _output, exit_code = _run_command(
            argv, work_dir, log, "BLAST", allow_failure=True
        )
        shutil.copyfile(temporary_path, out_path)
        return argv, exit_code
    finally:
        try:
            os.unlink(temporary_path)
        except OSError:
            pass


def _two_set_compare(query_fasta, subject_fasta, out_path, blast_type,
                     threads, evalue, num_hits, num_alignments,
                     makeblastdb_opts, blast_opts, out_fmt,
                     clean_database, persistent_database, log):
    """Shared CompareTwoSeqSet.compare() implementation."""
    query_fasta = _require_file(query_fasta, "query FASTA")
    subject_fasta = _require_file(subject_fasta, "subject FASTA")
    out_path = os.fspath(out_path)
    if out_path == "":
        raise ValueError("out_path is required")
    if os.path.isdir(out_path):
        raise ValueError(f"out_path is a directory: {out_path}")

    blast_type, subject_nucl = _resolve_blast_type(
        blast_type, query_fasta, subject_fasta
    )
    out_fmt = _normalise_out_fmt(out_fmt)
    threads = int(threads)
    evalue = str(evalue)
    num_hits = str(num_hits) if num_hits is not None else ""
    num_alignments = str(num_alignments) if num_alignments is not None else ""
    makeblastdb_opts = _split_options(makeblastdb_opts)
    blast_opts = _split_options(blast_opts)

    if shutil.which("makeblastdb") is None:
        return {
            "status": "NoMakeBlastDBInEnvironment",
            "out_path": out_path,
            "blast_type": blast_type,
            "out_fmt": out_fmt,
            "commands": [],
            "queries": 0,
            "hits": 0,
            "error": "makeblastdb is not in PATH",
        }
    if shutil.which(blast_type) is None:
        return {
            "status": "NoBlastProgInEnvironment",
            "out_path": out_path,
            "blast_type": blast_type,
            "out_fmt": out_fmt,
            "commands": [],
            "queries": 0,
            "hits": 0,
            "error": f"{blast_type} is not in PATH",
        }

    subject_dir = os.path.dirname(os.path.abspath(subject_fasta))
    database_name = os.path.basename(subject_fasta) + ".TBtoolsDB"

    commands = []
    work_dir = None
    temporary_workspace = False
    try:
        if persistent_database and os.path.isdir(subject_dir):
            work_dir = subject_dir
            marker = os.path.join(subject_dir, database_name + (".nhr" if subject_nucl else ".phr"))
            volume_marker = os.path.join(
                subject_dir,
                database_name + ".00" + (".nhr" if subject_nucl else ".phr"),
            )
            if not (os.path.exists(marker) or os.path.exists(volume_marker)):
                commands.append(
                    _build_database(
                        subject_fasta, work_dir, database_name, subject_nucl,
                        makeblastdb_opts, log,
                    )
                )
        else:
            work_dir = tempfile.mkdtemp(prefix="gntools-blast-")
            temporary_workspace = True
            commands.append(
                _build_database(
                    subject_fasta, work_dir, database_name, subject_nucl,
                    makeblastdb_opts, log,
                )
            )

        blast_command, blast_exit_code = _run_blast(
            blast_type, query_fasta, work_dir, database_name, out_path,
            out_fmt, threads, evalue, num_hits, num_alignments,
            blast_opts, log,
        )
        commands.append(blast_command)
    except RuntimeError as error:
        return {
            "status": "FAILED",
            "out_path": out_path,
            "blast_type": blast_type,
            "out_fmt": out_fmt,
            "commands": commands,
            "queries": 0,
            "hits": 0,
            "error": str(error),
        }
    finally:
        if temporary_workspace and work_dir is not None:
            shutil.rmtree(work_dir, ignore_errors=True)
        elif clean_database and os.path.isdir(subject_dir):
            # CompareTwoSeqSet deletes every <db>.* file in the database
            # directory when the cleanup flag is set, even if the database
            # pre-existed.
            try:
                for name in os.listdir(subject_dir):
                    if name.startswith(database_name + "."):
                        try:
                            os.unlink(os.path.join(subject_dir, name))
                        except OSError:
                            pass
            except OSError:
                pass

    queries, hits = _outfmt_counts(out_fmt, out_path)
    return {
        "status": "SUCCESS",
        "out_path": out_path,
        "blast_type": blast_type,
        "out_fmt": out_fmt,
        "commands": commands,
        "queries": queries,
        "hits": hits,
        "blast_exit_code": blast_exit_code,
        "error": "",
    }


def blast_two_sets(query_fasta, subject_fasta, out_path, blast_type="blastn",
                   threads=2, evalue=DEFAULT_EVALUE,
                   num_hits=DEFAULT_HITS_TEXT,
                   num_alignments=DEFAULT_ALIGNMENTS_TEXT,
                   makeblastdb_opts="", blast_opts="", out_fmt="6",
                   log=None):
    """Port of CompareTwoSeqSet.compare() for the 'Two Sequence Files' and
    'Several Sequences to a Big File' pages.

    The database is built in a private temporary directory, so no
    ``*.TBtoolsDB`` files are left next to the subject FASTA.  BLAST is always
    invoked with an argument list (no shell), with the same parameter values
    and output names as TBtools.
    """
    return _two_set_compare(
        query_fasta, subject_fasta, out_path, blast_type,
        threads, evalue, num_hits, num_alignments,
        makeblastdb_opts, blast_opts, out_fmt,
        clean_database=False,
        persistent_database=False,
        log=log,
    )


# ---------------------------------------------------------------------------
# Reciprocal BLAST: BLAST XML -> TBtools self-defined table
# ---------------------------------------------------------------------------

_BLAST_PROGRAM_TO_TYPE = {
    "blastn": "BlastN",
    "blastp": "BlastP",
    "blastx": "BlastX",
    "tblastn": "tBlastN",
    "tblastx": "tBlastX",
}


def _element_text(element):
    return element.text if element.text is not None else ""


def _parse_blast_xml(xml_path):
    """Parse the parts of a BLAST XML used by BlastXmlToSelfDefinedTable."""
    try:
        tree = ET.parse(xml_path)
        root = tree.getroot()
    except ET.ParseError:
        with open(xml_path, "r", encoding="utf-8", errors="replace") as handle:
            text = handle.read().replace("& ", "&amp; ")
        root = ET.fromstring(text)

    program = _element_text(root.find("./BlastOutput_program"))
    blast_type = _BLAST_PROGRAM_TO_TYPE.get(program.lower(), program)

    iterations = []
    for iteration in root.findall("./BlastOutput_iterations/Iteration"):
        hits = []
        for hit in iteration.findall("./Iteration_hits/Hit"):
            accession = _element_text(hit.find("./Hit_accession"))
            if accession == "":
                accession = "No_Accession"
            hsps = []
            for hsp in hit.findall("./Hit_hsps/Hsp"):
                hsps.append({
                    "bit_score": _element_text(hsp.find("./Hsp_bit-score")),
                    "score": _element_text(hsp.find("./Hsp_score")),
                    "evalue": _element_text(hsp.find("./Hsp_evalue")),
                    "query_from": _element_text(hsp.find("./Hsp_query-from")),
                    "query_to": _element_text(hsp.find("./Hsp_query-to")),
                    "hit_from": _element_text(hsp.find("./Hsp_hit-from")),
                    "hit_to": _element_text(hsp.find("./Hsp_hit-to")),
                    "identity": _element_text(hsp.find("./Hsp_identity")),
                    "positive": _element_text(hsp.find("./Hsp_positive")),
                    "align_len": _element_text(hsp.find("./Hsp_align-len")),
                })
            hits.append({
                "hit_id": _element_text(hit.find("./Hit_id")),
                "hit_def": _element_text(hit.find("./Hit_def")),
                "hit_accession": accession,
                "hit_len": _element_text(hit.find("./Hit_len")),
                "hsps": hsps,
            })
        iterations.append({
            "query_def": _element_text(iteration.find("./Iteration_query-def")),
            "query_len": _element_text(iteration.find("./Iteration_query-len")),
            "hits": hits,
        })
    return program, blast_type, iterations


class _PosInfo:
    __slots__ = ("start", "end")

    def __init__(self, start, end):
        self.start = start
        self.end = end


def _overlaps_previous(position, seen):
    for other in seen:
        minimum = position.start if position.start < other.start else other.start
        maximum = position.end if position.end > other.end else other.end
        if maximum - minimum > (position.end - position.start) + (other.end - other.start):
            continue
        return True
    return False


def _hit_statistics(hit, query_len, blast_type):
    """Port of Hit.getHitStatisticsInfo(queryLen, blastType)."""
    hsps = hit["hsps"]
    if not hsps:
        raise ValueError("hit has no HSPs")

    min_evalue = float("inf")
    max_evalue = -float("inf")
    min_bits = float("inf")
    max_bits = -float("inf")
    min_identity = float("inf")
    max_identity = -float("inf")

    query_positions = []
    subject_positions = []
    for hsp in hsps:
        evalue = float(hsp["evalue"])
        bit_score = float(hsp["bit_score"])
        identity = float(hsp["positive"]) / float(hsp["align_len"])
        min_identity = min(min_identity, identity)
        max_identity = max(max_identity, identity)
        min_evalue = min(min_evalue, evalue)
        max_evalue = max(max_evalue, evalue)
        min_bits = min(min_bits, bit_score)
        max_bits = max(max_bits, bit_score)

        query_start = int(hsp["query_from"])
        query_end = int(hsp["query_to"])
        subject_start = int(hsp["hit_from"])
        subject_end = int(hsp["hit_to"])
        if query_start > query_end:
            query_start, query_end = query_end, query_start
        if subject_start > subject_end:
            subject_start, subject_end = subject_end, subject_start
        query_positions.append(_PosInfo(query_start, query_end))
        subject_positions.append(_PosInfo(subject_start, subject_end))

    # PosInfo.compareTo: longer intervals first, then smaller start first.
    query_positions.sort(key=lambda p: (-(p.end - p.start), p.start))
    subject_positions.sort(key=lambda p: (-(p.end - p.start), p.start))

    min_query_start = 2 ** 31 - 1
    max_query_end = -(2 ** 31)
    min_subject_start = 2 ** 31 - 1
    max_subject_end = -(2 ** 31)

    first_query = query_positions[0]
    first_subject = subject_positions[0]
    cumulative_query = first_query.end - first_query.start + 1
    cumulative_subject = first_subject.end - first_subject.start + 1
    min_query_start = min(min_query_start, first_query.start)
    max_query_end = max(max_query_end, first_query.end)
    min_subject_start = min(min_subject_start, first_subject.start)
    max_subject_end = max(max_subject_end, first_subject.end)
    query_non_overlap = 1
    subject_non_overlap = 1
    seen_query = [first_query]
    seen_subject = [first_subject]

    for index in range(1, len(hsps)):
        current_subject = subject_positions[index]
        if not _overlaps_previous(current_subject, seen_subject):
            cumulative_subject += current_subject.end - current_subject.start + 1
            seen_subject.append(current_subject)
            min_subject_start = min(min_subject_start, current_subject.start)
            max_subject_end = max(max_subject_end, current_subject.end)
            subject_non_overlap += 1
        current_query = query_positions[index]
        if _overlaps_previous(current_query, seen_query):
            continue
        cumulative_query += current_query.end - current_query.start + 1
        seen_query.append(current_query)
        min_query_start = min(min_query_start, current_query.start)
        max_query_end = max(max_query_end, current_query.end)
        query_non_overlap += 1

    if blast_type not in _BLAST_PROGRAM_TO_TYPE.values() or float(query_len) <= 0.0:
        query_coverage = -10.0
        subject_coverage = -10.0
    else:
        query_coverage = cumulative_query / float(query_len)
        subject_coverage = cumulative_subject / float(hit["hit_len"])

    return {
        "query_coverage": query_coverage,
        "subject_coverage": subject_coverage,
        "min_evalue": min_evalue,
        "max_evalue": max_evalue,
        "min_identity": min_identity,
        "max_identity": max_identity,
        "min_bits": min_bits,
        "max_bits": max_bits,
        "min_query_start": min_query_start,
        "max_query_end": max_query_end,
        "min_subject_start": min_subject_start,
        "max_subject_end": max_subject_end,
        "query_non_overlap": query_non_overlap,
        "subject_non_overlap": subject_non_overlap,
        "cumulative_query": cumulative_query,
        "cumulative_subject": cumulative_subject,
    }


def _blast_xml_to_table(xml_path, table_path):
    """Port of BlastXmlToSelfDefinedTable.xml2table()."""
    _program, blast_type, iterations = _parse_blast_xml(xml_path)
    header = (
        "Query_def\tQuery_len\tSubject_id\tSubject_def\tSubject_accession\t"
        "Subject_Len\tWeightCoverage\tSubject_Min_evalue\tSubject_Mean_evalue\t"
        "Subject_Max_evalue\tQuery_Start\tQuery_End\tSubject_Start\tSubject_End\t"
        "Min_Identity\tMax_Identity\tMin_BitScore\tMax_BitScore\t"
        "Query_NonOverlapped_Hsp_Num\tSubject_NonOverlapped_Hsp_Num\t"
        "Query_Confident_AlignLen\tSubject_Confident_AlignLen"
    )
    rows_written = 0
    with open(table_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(_java_trim(header) + "\n")
        for iteration in iterations:
            prefix = iteration["query_def"] + "\t" + iteration["query_len"] + "\t"
            for hit in iteration["hits"]:
                try:
                    stats = _hit_statistics(
                        hit, iteration["query_len"], blast_type
                    )
                except Exception:
                    continue
                weight = max(stats["query_coverage"], stats["subject_coverage"])
                values = [
                    prefix + hit["hit_id"],
                    hit["hit_def"],
                    hit["hit_accession"],
                    hit["hit_len"],
                    _java_double_str(weight),
                    _java_double_str(stats["min_evalue"]),
                    _java_double_str((stats["min_evalue"] + stats["max_evalue"]) / 2.0),
                    _java_double_str(stats["max_evalue"]),
                    str(stats["min_query_start"]),
                    str(stats["max_query_end"]),
                    str(stats["min_subject_start"]),
                    str(stats["max_subject_end"]),
                    _java_double_str(stats["min_identity"]),
                    _java_double_str(stats["max_identity"]),
                    _java_double_str(stats["min_bits"]),
                    _java_double_str(stats["max_bits"]),
                    str(stats["query_non_overlap"]),
                    str(stats["subject_non_overlap"]),
                    str(stats["cumulative_query"]),
                    str(stats["cumulative_subject"]),
                ]
                handle.write(_java_trim("\t".join(values)) + "\n")
                rows_written += 1
    return rows_written


# ---------------------------------------------------------------------------
# Reciprocal BLAST: SelfDefinedTableReader + Java HashMap ordering
# ---------------------------------------------------------------------------

def _java_string_hash(text):
    h = 0
    encoded = text.encode("utf-16-le", errors="surrogatepass")
    for index in range(0, len(encoded), 2):
        unit = encoded[index] | (encoded[index + 1] << 8)
        h = (31 * h + unit) & 0xFFFFFFFF
    return h


def _java_hashmap_order(keys):
    """Iteration order of a default java.util.HashMap<String, ...>.

    Buckets are numbered by the spread hash; within a bucket entries keep
    insertion order (HashMap's resize() splits preserves it).  Treeification
    is not modelled; it needs a bucket with 8+ entries at capacity >= 64.
    """
    capacity = 16
    threshold = 12
    buckets = [[] for _ in range(capacity)]
    hashes = {}

    def spread(key):
        value = hashes.get(key)
        if value is None:
            raw = _java_string_hash(key)
            value = (raw ^ (raw >> 16)) & 0xFFFFFFFF
            hashes[key] = value
        return value

    size = 0
    for key in keys:
        bucket = buckets[spread(key) & (capacity - 1)]
        bucket.append(key)
        size += 1
        if size > threshold:
            capacity *= 2
            threshold = capacity * 3 // 4
            new_buckets = [[] for _ in range(capacity)]
            for old_bucket in buckets:
                for entry in old_bucket:
                    new_buckets[spread(entry) & (capacity - 1)].append(entry)
            buckets = new_buckets

    ordered = []
    for bucket in buckets:
        ordered.extend(bucket)
    return ordered


def _read_self_table(table_path):
    """Port of SelfDefinedTableReader.read() returning HashMap iteration order."""
    iterations = []
    by_query = {}
    order = []
    with open(table_path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line == "":
                continue
            info = _java_split_tab(line)
            if len(info) < 18:
                continue
            query_def = info[0]
            if query_def == "Query_def":
                continue
            try:
                weight_cov = float(info[6])
                max_evalue = float(info[9])
            except ValueError:
                continue
            if weight_cov < _TABLE_MIN_QCOV or max_evalue > _TABLE_MAX_EVALUE:
                continue
            hit = {
                "hit_id": info[2],
                "hit_def": info[3],
                "hit_accession": info[4],
                "hit_len": info[5],
                "query_cov": info[6],
                "min_evalue": info[7],
                "max_evalue": info[9],
                "max_identity": info[14],
                "max_bits": info[17],
            }
            if query_def in by_query:
                by_query[query_def]["hits"].append(hit)
            else:
                iteration = {
                    "query_def": query_def,
                    "query_len": info[1],
                    "hits": [hit],
                }
                by_query[query_def] = iteration
                order.append(query_def)
    return [by_query[key] for key in _java_hashmap_order(order)]


# ---------------------------------------------------------------------------
# Reciprocal BLAST: DiamondWrapper
# ---------------------------------------------------------------------------

def _diamond_executable():
    executable = shutil.which("diamond")
    return executable or "diamond"


def _link_name(directory, fasta_path):
    sanitized = re.sub(r"\W+", "_", os.path.basename(fasta_path), flags=re.ASCII)
    return os.path.join(directory, sanitized + ".link")


def _diamond_compare(query_fasta, subject_fasta, out_xml, evalue, log):
    """Port of DiamondWrapper.compare() as used by ReciprocalBlast."""
    parent = os.path.dirname(os.path.abspath(out_xml))
    if not os.path.isdir(parent):
        raise RuntimeError(f"Diamond working directory invalid: {parent}")
    executable = _diamond_executable()
    if shutil.which(executable) is None and not os.path.isfile(executable):
        raise RuntimeError("Diamond executable not found in PATH")

    index_name = _link_name(parent, subject_fasta)
    _link_or_copy(subject_fasta, index_name)
    if not os.path.exists(index_name + ".dmnd"):
        _run_command(
            [
                executable, "makedb",
                "--threads", "8",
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
                "--outfmt", "5",
                "--threads", "8",
                "--max-target-seqs", "500",
                "-e", _java_double_str(float(evalue)),
                "--db", os.path.basename(index_name),
                "--query", os.path.basename(query_link),
                "--out", os.path.basename(out_xml),
            ],
            parent,
            log,
            "diamond blastp",
        )
    finally:
        try:
            os.unlink(query_link)
        except OSError:
            pass


def _extract_fasta(ids, source_path, destination_path):
    """Port of the ExtractFastaDecrepeted(ArrayList, fasta, out) constructor."""
    id_set = set(ids)
    with open(destination_path, "w", encoding="utf-8", newline="\n") as handle:
        for identifier, sequence in _iter_fasta_records(source_path):
            if _format_id(identifier) not in id_set:
                continue
            handle.write(">" + identifier + "\n" + sequence)
    return destination_path


# ---------------------------------------------------------------------------
# Reciprocal BLAST entry point
# ---------------------------------------------------------------------------

def reciprocal_blast(query_fasta, subject_fasta, out_prefix, threads=2,
                     evalue="10", min_identity="", min_weighted_coverage="",
                     retain_best_hit="", use_diamond=False, clean_tmp=True,
                     log=None):
    """Port of ReciprocalBlast.conductBlast().

    Writes the same five result files as TBtools under ``out_prefix``:
    ``_<query>_vs_<subject>.xml``, ``_<query>_vs_<subject>.TBtools.table.xls``,
    ``_<subject>_vs_<query>.xml``, ``_<subject>_vs_<query>.TBtools.table.xls``
    and ``_<query>_and_<subject>.ID.Mapping.Result.xls``.
    """
    query_fasta = _require_file(query_fasta, "query FASTA")
    subject_fasta = _require_file(subject_fasta, "subject FASTA")
    prefix = os.fspath(out_prefix)
    if prefix == "":
        raise ValueError("out_prefix is required")
    if os.path.isdir(prefix):
        raise ValueError("out_prefix must be a file prefix, not a directory")

    threads = int(threads)
    evalue = str(evalue)
    min_identity = "0.0" if str(min_identity).strip() == "" else str(min_identity)
    if str(min_weighted_coverage).strip() == "":
        min_weighted_coverage = "0.33"
    else:
        min_weighted_coverage = str(min_weighted_coverage)
    if str(retain_best_hit).strip() == "":
        retain_best_hit_count = 1
    else:
        retain_best_hit_count = int(retain_best_hit)
    specified_min_identity = float(min_identity)
    specified_min_weighted_cov = float(min_weighted_coverage)

    # Validate all numeric inputs before running anything.
    _java_double_str(float(evalue))

    query_name = os.path.basename(query_fasta)
    subject_name = os.path.basename(subject_fasta)
    parent = os.path.dirname(os.path.abspath(prefix))
    if not os.path.isdir(parent):
        raise ValueError(f"Output directory does not exist: {parent}")

    query_to_subject_xml = f"{prefix}_{query_name}_vs_{subject_name}.xml"
    query_to_subject_table = f"{prefix}_{query_name}_vs_{subject_name}.TBtools.table.xls"
    subject_to_query_xml = f"{prefix}_{subject_name}_vs_{query_name}.xml"
    subject_to_query_table = f"{prefix}_{subject_name}_vs_{query_name}.TBtools.table.xls"
    mapping_table = f"{prefix}_{query_name}_and_{subject_name}.ID.Mapping.Result.xls"

    result = {
        "status": "FAILED",
        "out_prefix": prefix,
        "query_vs_subject_xml": query_to_subject_xml,
        "query_vs_subject_table": query_to_subject_table,
        "subject_vs_query_xml": subject_to_query_xml,
        "subject_vs_query_table": subject_to_query_table,
        "mapping_table": mapping_table,
        "use_diamond": bool(use_diamond),
        "query_count": 0,
        "hit_count": 0,
        "mapping_rows": 0,
        "hit_ids": [],
        "error": "",
    }

    limited_query_set = []
    for identifier, _sequence in _iter_fasta_records(query_fasta):
        limited_query_set.append(_format_id(identifier))

    try:
        if use_diamond:
            _diamond_compare(
                query_fasta, subject_fasta, query_to_subject_xml, evalue, log
            )
        else:
            compare_result = _two_set_compare(
                query_fasta, subject_fasta, query_to_subject_xml, "",
                threads, evalue, "", "",
                "-parse_seqids", "-max_target_seqs 500", "5",
                clean_database=bool(clean_tmp),
                persistent_database=not bool(clean_tmp),
                log=log,
            )
            if compare_result["status"] != "SUCCESS":
                result["error"] = compare_result.get("error", "BLAST failed")
                return result

        rows = _blast_xml_to_table(query_to_subject_xml, query_to_subject_table)
        if rows < 0:
            result["error"] = "Could not write forward BLAST table"
            return result

        query_to_multi_subject = {}
        subject_hit_ids = []
        for iteration in _read_self_table(query_to_subject_table):
            query_id = re.split(r"\s+", iteration["query_def"], maxsplit=1)[0]
            for cur_hit in iteration["hits"][:retain_best_hit_count]:
                cur_identity = float(cur_hit["max_identity"])
                weight_cov = float(cur_hit["query_cov"])
                if cur_identity < specified_min_identity:
                    continue
                if weight_cov < specified_min_weighted_cov:
                    continue
                if use_diamond:
                    subject_hit_ids.append(cur_hit["hit_id"])
                elif cur_hit["hit_id"].startswith(
                        "ref|" + cur_hit["hit_accession"] + "."):
                    subject_hit_ids.append(
                        re.sub(r"ref\|(\S+)\|.*$", r"\1", cur_hit["hit_id"])
                    )
                else:
                    subject_hit_ids.append(cur_hit["hit_accession"])
                query_to_multi_subject.setdefault(query_id, []).append(cur_hit)

        result["hit_ids"] = list(subject_hit_ids)
        result["query_count"] = len(limited_query_set)
        result["hit_count"] = len(subject_hit_ids)

        if not subject_hit_ids:
            result["error"] = (
                "==========\n"
                "================= See Following Info ======================\n"
                f"1. No hits with high quality with minIdentity>={specified_min_identity} "
                f"weightedCov>={specified_min_weighted_cov}\n"
                f"2. Please check it in file [{query_to_subject_table}]\n"
                "3. Possible solution : Set minIdentify,minWeightCov to smaller values."
            )
            return result

        handle, subject_hit_file = tempfile.mkstemp(
            prefix="TBtools", suffix=".subjectSubset"
        )
        os.close(handle)
        try:
            _extract_fasta(subject_hit_ids, subject_fasta, subject_hit_file)

            if use_diamond:
                _diamond_compare(
                    subject_hit_file, query_fasta, subject_to_query_xml,
                    evalue, log,
                )
            else:
                compare_result = _two_set_compare(
                    subject_hit_file, query_fasta, subject_to_query_xml, "",
                    threads, evalue, "", "",
                    "-parse_seqids", "-max_target_seqs 500", "5",
                    clean_database=bool(clean_tmp),
                    persistent_database=not bool(clean_tmp),
                    log=log,
                )
                if compare_result["status"] != "SUCCESS":
                    result["error"] = compare_result.get("error", "BLAST failed")
                    return result

            _blast_xml_to_table(subject_to_query_xml, subject_to_query_table)

            subject_to_multi_query = {}
            for iteration in _read_self_table(subject_to_query_table):
                query_id = re.split(r"\s+", iteration["query_def"], maxsplit=1)[0]
                for cur_hit in iteration["hits"][:retain_best_hit_count]:
                    if float(cur_hit["max_identity"]) < specified_min_identity:
                        continue
                    subject_to_multi_query.setdefault(query_id, []).append(cur_hit)
        finally:
            try:
                os.unlink(subject_hit_file)
            except OSError:
                pass

        header = (
            "Query_ID\tSubject_Rank\tSubject_ID\tBackward_Rank\t"
            "Backward_Query_ID\tStatus\tSubject_Evalue\t"
            "Subject_IdentityPercent\tSubject_BitScore\tSubject_WeightedCov\t"
            "Backward_Query_Evalue\tBackward_Query_IdentityPercent\t"
            "Query_BitScore\tBackward_Query_WeightedCov\n"
        )
        mapping_rows = 0
        with open(mapping_table, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(header)
            for query_id in limited_query_set:
                if query_id not in query_to_multi_subject:
                    handle.write(
                        query_id + "\t0\tNo_Hit\t0\tNo_Hit\tMiss\t\t"
                        "null\tnull\tnull\tnull\tnull\tnull\tnull\tnull\n"
                    )
                    mapping_rows += 1
                    continue
                query_count = 1
                for cur_subject in query_to_multi_subject[query_id]:
                    subject_hit_accession = (
                        cur_subject["hit_id"] if use_diamond
                        else cur_subject["hit_accession"]
                    )
                    if subject_hit_accession in subject_to_multi_query:
                        subject_count = 1
                        for cur_return_query in subject_to_multi_query[subject_hit_accession]:
                            query_hit_accession = (
                                cur_return_query["hit_id"] if use_diamond
                                else cur_return_query["hit_accession"]
                            )
                            status = (
                                "Hit" if query_id == query_hit_accession else "Miss"
                            )
                            handle.write(
                                f"{query_id}\t{query_count}\t{subject_hit_accession}\t"
                                f"{subject_count}\t{query_hit_accession}\t{status}\t"
                                f"{cur_subject['min_evalue']}\t{cur_subject['max_identity']}\t"
                                f"{cur_subject['max_bits']}\t{cur_subject['query_cov']}\t"
                                f"{cur_return_query['min_evalue']}\t{cur_return_query['max_identity']}\t"
                                f"{cur_return_query['max_bits']}\t{cur_return_query['query_cov']}\n"
                            )
                            mapping_rows += 1
                            subject_count += 1
                    else:
                        handle.write(
                            f"{query_id}\t{query_count}\t{subject_hit_accession}\t"
                            "0\tNo_Hit\tMiss\t"
                            f"{cur_subject['min_evalue']}\t{cur_subject['max_identity']}\t"
                            f"{cur_subject['max_bits']}\t{cur_subject['query_cov']}\t"
                            "null\tnull\tnull\tnull\n"
                        )
                        mapping_rows += 1
                    query_count += 1
        result["mapping_rows"] = mapping_rows
        result["status"] = "SUCCESS"
        return result
    except (RuntimeError, OSError, ValueError, ET.ParseError) as error:
        result["error"] = str(error)
        return result


# ==================== GTK page controllers ====================


_OUTFMT_MAP = {
    "Tabular": "6",
    "XML": "5",
    "JSON": "15",
}


def _output_extension(out_fmt):
    if out_fmt == "5":
        return ".xml"
    if out_fmt == "15":
        return ".json"
    return ".txt"


class _BlastTwoSetsBase(GxfPageController):
    tool_label = "BlastTwoSets"

    def setup(self):
        self.query_entry = self.builder.get_object("query_fasta_entry")
        self.query_btn = self.builder.get_object("query_fasta_btn")
        self.subject_entry = self.builder.get_object("subject_fasta_entry")
        self.subject_btn = self.builder.get_object("subject_fasta_btn")
        self.output_entry = self.builder.get_object("output_blast_entry")
        self.output_btn = self.builder.get_object("output_blast_btn")
        self.blast_combo = self.builder.get_object("blast_type_combo")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.hits_entry = self.builder.get_object("num_hits_entry")
        self.alignments_entry = self.builder.get_object("num_alignments_entry")
        self.outfmt_combo = self.builder.get_object("outfmt_combo")
        self.blast_program_label = self.builder.get_object(
            "blast_program_label"
        )
        self._detected_program = None
        self.query_type_label = self.builder.get_object("query_type_label")
        self.subject_type_label = self.builder.get_object(
            "subject_type_label"
        )
        self.mode_hint_label = self.builder.get_object("mode_hint_label")
        self.mode_warning_label = self.builder.get_object(
            "mode_warning_label"
        )
        apply_blast_defaults(self.evalue_entry, self.hits_entry,
                             self.alignments_entry)

        bind_file_chooser(
            self.query_btn, self.query_entry, self.window,
            mode="open", title="Select Query FASTA File",
        )
        bind_file_chooser(
            self.subject_btn, self.subject_entry, self.window,
            mode="open", title="Select Subject FASTA File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BLAST Result",
        )
        for entry, is_output in (
            (self.query_entry, False),
            (self.subject_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)
        self._detect_timeout = None
        self.query_entry.connect("changed", self._on_file_changed)
        self.subject_entry.connect("changed", self._on_file_changed)
        self._refresh_detection()

    def _on_file_changed(self, _entry):
        if self._detect_timeout is not None:
            GLib.source_remove(self._detect_timeout)
        self._detect_timeout = GLib.timeout_add(300, self._detect_after_delay)

    def _detect_after_delay(self):
        self._detect_timeout = None
        self._refresh_detection()
        return False

    @staticmethod
    def _type_text(path, sequence_type):
        if not path or not os.path.isfile(path):
            return "—"
        return sequence_type

    def _refresh_detection(self):
        query = self.query_entry.get_text().strip()
        subject = self.subject_entry.get_text().strip()
        query_type = (detect_fasta_type(query)
                      if query and os.path.isfile(query) else "Unknown")
        subject_type = (detect_fasta_type(subject)
                        if subject and os.path.isfile(subject) else "Unknown")
        if self.query_type_label is not None:
            self.query_type_label.set_text(
                "Detected type: " + self._type_text(query, query_type)
            )
        if self.subject_type_label is not None:
            self.subject_type_label.set_text(
                "Detected type: " + self._type_text(subject, subject_type)
            )
        if not query or not subject:
            if self.mode_hint_label is not None:
                self.mode_hint_label.set_text(
                    "Select the query and subject FASTA files to auto-detect "
                    "their types and choose the BLAST program."
                )
            if self.mode_warning_label is not None:
                self.mode_warning_label.set_visible(False)
            self._detected_program = None
            if self.blast_program_label is not None:
                self.blast_program_label.set_text("Auto")
            if self.blast_combo is not None:
                self.blast_combo.set_sensitive(True)
            self.run_btn.set_sensitive(True)
            return
        if not os.path.isfile(query) or not os.path.isfile(subject):
            if self.mode_hint_label is not None:
                self.mode_hint_label.set_text(
                    "Waiting for both FASTA files before choosing a program."
                )
            if self.mode_warning_label is not None:
                self.mode_warning_label.set_visible(False)
            self._detected_program = None
            if self.blast_program_label is not None:
                self.blast_program_label.set_text("Auto")
            if self.blast_combo is not None:
                self.blast_combo.set_sensitive(True)
            self.run_btn.set_sensitive(True)
            return
        warning = ""
        if "Mixed" in (query_type, subject_type):
            warning = ("Mixed protein/nucleotide sequences detected; split "
                       "them into separate FASTA files.")
        elif "Unknown" in (query_type, subject_type):
            warning = ("Sequence type could not be detected; check the FASTA "
                       "files.")
        program = blast_program_for_types(query_type, subject_type)
        if warning:
            if self.mode_hint_label is not None:
                self.mode_hint_label.set_text(
                    f"Query: {query_type} · Subject: {subject_type}"
                )
            if self.mode_warning_label is not None:
                self.mode_warning_label.set_text(warning)
                self.mode_warning_label.set_visible(True)
            self._detected_program = None
            if self.blast_program_label is not None:
                self.blast_program_label.set_text("Auto")
            if self.blast_combo is not None:
                self.blast_combo.set_sensitive(True)
            self.run_btn.set_sensitive(False)
            return
        if program:
            explanation = {
                "blastp": "Direct protein–protein comparison",
                "blastn": "Direct nucleotide–nucleotide comparison",
                "tblastn": "Protein query vs translated DNA database",
                "blastx": "Translated DNA query vs protein database",
            }.get(program, program)
            if self.mode_hint_label is not None:
                self.mode_hint_label.set_text(
                    f"Query: {query_type} · Subject: {subject_type} → "
                    f"{program} ({explanation})"
                )
            self._detected_program = program
            if self.blast_program_label is not None:
                self.blast_program_label.set_text(f"Auto ({program})")
            if (self.blast_combo is not None
                    and self.blast_combo.get_active_id() != program):
                self.blast_combo.set_active_id(program)
            if self.blast_combo is not None:
                self.blast_combo.set_sensitive(False)
            if self.mode_warning_label is not None:
                self.mode_warning_label.set_visible(False)
            self.run_btn.set_sensitive(True)
            return
        if self.mode_hint_label is not None:
            self.mode_hint_label.set_text(
                f"Query: {query_type} · Subject: {subject_type}"
            )
        if self.mode_warning_label is not None:
            self.mode_warning_label.set_text(
                "No supported program matches these sequence types."
            )
            self.mode_warning_label.set_visible(True)
        self._detected_program = None
        if self.blast_program_label is not None:
            self.blast_program_label.set_text("Auto")
        if self.blast_combo is not None:
            self.blast_combo.set_sensitive(True)
        self.run_btn.set_sensitive(False)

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

    @staticmethod
    def _entry_text(entry):
        return entry.get_text().strip() if entry is not None else ""

    def _on_run_clicked(self, btn):
        if self._detect_timeout is not None:
            GLib.source_remove(self._detect_timeout)
            self._detect_timeout = None
        self._refresh_detection()
        if (self.mode_warning_label is not None
                and self.mode_warning_label.get_visible()):
            self._append_log(
                f"[{self.tool_label}] Error: "
                f"{self.mode_warning_label.get_text()}"
            )
            return
        query = self.query_entry.get_text().strip()
        subject = self.subject_entry.get_text().strip()
        if not query or not os.path.isfile(query):
            self._append_log(
                f"[{self.tool_label}] Error: query FASTA not found: "
                f"{query or '(not set)'}"
            )
            return
        if not subject or not os.path.isfile(subject):
            self._append_log(
                f"[{self.tool_label}] Error: subject FASTA not found: "
                f"{subject or '(not set)'}"
            )
            return
        blast_type = self._detected_program or "blastn"
        out_fmt = blast_outfmt(
            self.outfmt_combo.get_active_id() or DEFAULT_OUTFMT
        )
        out_path = self.output_entry.get_text().strip()
        if not out_path:
            stem = os.path.splitext(os.path.basename(query))[0]
            subject_stem = os.path.splitext(os.path.basename(subject))[0]
            out_path = os.path.join(
                os.path.dirname(query) or ".",
                f"{stem}.vs.{subject_stem}.blast{_output_extension(out_fmt)}",
            )
        elif os.path.isdir(out_path):
            stem = os.path.splitext(os.path.basename(query))[0]
            subject_stem = os.path.splitext(os.path.basename(subject))[0]
            out_path = os.path.join(
                out_path,
                f"{stem}.vs.{subject_stem}.blast{_output_extension(out_fmt)}",
            )

        threads = max_threads()
        self._append_log(
            f"[{self.tool_label}] Starting: {blast_type} {query} vs {subject} "
            f"-> {out_path}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[{self.tool_label}] Error: {error}")
                self._set_result(f"# BLAST\n\nError:\n{error}\n")
                return
            status = stats["status"]
            self._append_log(
                f"[{self.tool_label}] {status}: {stats['queries']} query "
                f"sequence(s), {stats['hits']} hit(s), exit "
                f"{stats['blast_exit_code']}."
            )
            self._append_log(f"[{self.tool_label}] Output: {stats['out_path']}")
            lines = [
                "# BLAST",
                f"Status: {status}",
                f"Program: {stats['blast_type']}",
                f"Output format: {stats['out_fmt']}",
                f"Query: {query}",
                f"Subject: {subject}",
                f"Output: {stats['out_path']}",
                f"Query sequences: {stats['queries']}",
                f"Hits: {stats['hits']}",
                f"BLAST exit code: {stats['blast_exit_code']}",
            ]
            if stats.get("error"):
                lines.append(f"Error: {stats['error']}")
            if stats.get("commands"):
                lines.append("")
                lines.append("Commands:")
                lines.extend(f"  {cmd}" for cmd in stats["commands"])
            lines.append("")
            lines.append("Result preview (first 500 lines):")
            lines.append(head_lines(stats["out_path"]))
            self._set_result("\n".join(lines) + "\n")

        run_cancellable(self, 
            lambda: blast_two_sets(
                query, subject, out_path, blast_type=blast_type,
                threads=threads,
                evalue=evalue_text(self.evalue_entry),
                num_hits=self.hits_entry.get_text().strip(),
                num_alignments=self.alignments_entry.get_text().strip(),
                out_fmt=out_fmt, log=self._append_log,
            ),
            done,
        )


class BlastTwoSequenceFilesController(_BlastTwoSetsBase):
    tool_label = "BlastTwoSeqFiles"


class BlastSeveralSeq2BigFileController(_BlastTwoSetsBase):
    tool_label = "BlastSeveralSeq2Big"


class ReciprocalBlastController(GxfPageController):
    def setup(self):
        self.query_entry = self.builder.get_object("query_fasta_entry")
        self.query_btn = self.builder.get_object("query_fasta_btn")
        self.subject_entry = self.builder.get_object("subject_fasta_entry")
        self.subject_btn = self.builder.get_object("subject_fasta_btn")
        self.prefix_entry = self.builder.get_object("output_prefix_entry")
        self.prefix_btn = self.builder.get_object("output_prefix_btn")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.identity_entry = self.builder.get_object("min_identity_entry")
        self.coverage_entry = self.builder.get_object("min_coverage_entry")
        self.retain_entry = self.builder.get_object("retain_hits_entry")
        self.diamond_check = self.builder.get_object("use_diamond_check")
        apply_blast_defaults(self.evalue_entry)

        bind_file_chooser(
            self.query_btn, self.query_entry, self.window,
            mode="open", title="Select Query FASTA File",
        )
        bind_file_chooser(
            self.subject_btn, self.subject_entry, self.window,
            mode="open", title="Select Subject FASTA File",
        )
        bind_file_chooser(
            self.prefix_btn, self.prefix_entry, self.window,
            mode="save", title="Set Output Directory and Prefix",
        )
        for entry, is_output in (
            (self.query_entry, False),
            (self.subject_entry, False),
            (self.prefix_entry, True),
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
        query = self.query_entry.get_text().strip()
        subject = self.subject_entry.get_text().strip()
        prefix = self.prefix_entry.get_text().strip()
        if not query or not os.path.isfile(query):
            self._append_log(
                f"[ReciprocalBlast] Error: query FASTA not found: "
                f"{query or '(not set)'}"
            )
            return
        if not subject or not os.path.isfile(subject):
            self._append_log(
                f"[ReciprocalBlast] Error: subject FASTA not found: "
                f"{subject or '(not set)'}"
            )
            return
        if not prefix:
            prefix = os.path.join(
                os.path.dirname(query) or ".",
                os.path.splitext(os.path.basename(query))[0] + ".reciprocal",
            )
        use_diamond = self.diamond_check.get_active()
        self._append_log(
            f"[ReciprocalBlast] Starting: {query} vs {subject} -> {prefix} "
            f"({'DIAMOND' if use_diamond else 'BLAST'})"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[ReciprocalBlast] Error: {error}")
                self._set_result(f"# Reciprocal BLAST\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[ReciprocalBlast] {stats['status']}: {stats['query_count']} "
                f"query(s), {stats['hit_count']} hit(s), "
                f"{stats['mapping_rows']} mapping row(s)."
            )
            for key in (
                "query_vs_subject_table", "subject_vs_query_table",
                "mapping_table",
            ):
                self._append_log(f"[ReciprocalBlast] Output: {stats[key]}")
            lines = [
                "# Reciprocal BLAST",
                f"Status: {stats['status']}",
                f"Mode: {'DIAMOND' if stats['use_diamond'] else 'BLAST'}",
                f"Query: {query}",
                f"Subject: {subject}",
                f"Output prefix: {stats['out_prefix']}",
                f"Query sequences: {stats['query_count']}",
                f"Reciprocal hits: {stats['hit_count']}",
                f"Mapping rows: {stats['mapping_rows']}",
            ]
            if stats.get("error"):
                lines.append(f"Error: {stats['error']}")
            lines.append("")
            lines.append("Output files:")
            for key in (
                "query_vs_subject_xml", "query_vs_subject_table",
                "subject_vs_query_xml", "subject_vs_query_table",
                "mapping_table",
            ):
                lines.append(f"  {stats[key]}")
            lines.append("")
            lines.append("Result preview (first 500 lines of the mapping table):")
            lines.append(head_lines(stats["mapping_table"]))
            self._set_result("\n".join(lines) + "\n")

        run_cancellable(self, 
            lambda: reciprocal_blast(
                query, subject, prefix,
                threads=max_threads(),
                evalue=evalue_text(self.evalue_entry),
                min_identity=self.identity_entry.get_text().strip(),
                min_weighted_coverage=self.coverage_entry.get_text().strip(),
                retain_best_hit=self.retain_entry.get_text().strip(),
                use_diamond=use_diamond, clean_tmp=True,
                log=self._append_log,
            ),
            done,
        )


class BlastTwoSequenceSetsController(GxfPageController):
    tool_label = "BlastTwoSeqSets"

    def setup(self):
        self.query_view = self.builder.get_object("query_set_textview")
        self.subject_view = self.builder.get_object("subject_set_textview")
        self.output_entry = self.builder.get_object("output_blast_entry")
        self.output_btn = self.builder.get_object("output_blast_btn")
        self.blast_combo = self.builder.get_object("blast_type_combo")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.hits_entry = self.builder.get_object("num_hits_entry")
        self.alignments_entry = self.builder.get_object("num_alignments_entry")
        self.outfmt_combo = self.builder.get_object("outfmt_combo")
        apply_blast_defaults(self.evalue_entry, self.hits_entry,
                             self.alignments_entry)

        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BLAST Result",
        )
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_output_drop)
        self.output_entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_output_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        self.output_entry.set_text(path)
        return True

    @staticmethod
    def _view_text(view):
        buffer = view.get_buffer()
        return buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )

    def _on_run_clicked(self, btn):
        query_text = self._view_text(self.query_view).lstrip()
        subject_text = self._view_text(self.subject_view).lstrip()
        if not query_text.strip():
            self._append_log(
                f"[{self.tool_label}] Error: the query sequence set is empty."
            )
            return
        if not subject_text.strip():
            self._append_log(
                f"[{self.tool_label}] Error: the subject sequence set is empty."
            )
            return
        blast_type = self._detected_program or "blastn"
        out_fmt = blast_outfmt(
            self.outfmt_combo.get_active_id() or DEFAULT_OUTFMT
        )
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            handle, out_path = tempfile.mkstemp(
                prefix="gntools_blast_", suffix=_output_extension(out_fmt)
            )
            os.close(handle)
        work_dir = tempfile.mkdtemp(prefix="gntools_blast_sets_")
        query_path = os.path.join(work_dir, "query.fa")
        subject_path = os.path.join(work_dir, "subject.fa")
        with open(query_path, "w", encoding="utf-8") as writer:
            writer.write(
                query_text if query_text.startswith(">")
                else ">Query\n" + query_text
            )
            if not query_text.endswith("\n"):
                writer.write("\n")
        with open(subject_path, "w", encoding="utf-8") as writer:
            writer.write(
                subject_text if subject_text.startswith(">")
                else ">Subject\n" + subject_text
            )
            if not subject_text.endswith("\n"):
                writer.write("\n")

        threads = max_threads()
        self._append_log(
            f"[{self.tool_label}] Starting: {blast_type} sequence sets -> "
            f"{out_path}"
        )

        def work():
            try:
                return blast_two_sets(
                    query_path, subject_path, out_path,
                    blast_type=blast_type, threads=threads,
                    evalue=evalue_text(self.evalue_entry),
                    num_hits=self.hits_entry.get_text().strip(),
                    num_alignments=self.alignments_entry.get_text().strip(),
                    out_fmt=out_fmt, log=self._append_log,
                )
            finally:
                shutil.rmtree(work_dir, ignore_errors=True)

        def done(stats, error):
            if error is not None:
                self._append_log(f"[{self.tool_label}] Error: {error}")
                self._set_result(f"# BLAST\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[{self.tool_label}] {stats['status']}: "
                f"{stats['queries']} query sequence(s), "
                f"{stats['hits']} hit(s), exit {stats['blast_exit_code']}."
            )
            self._append_log(f"[{self.tool_label}] Output: {stats['out_path']}")
            self._set_result(
                "# BLAST (Two Sequence Sets)\n"
                f"Status: {stats['status']}\n"
                f"Program: {stats['blast_type']}\n"
                f"Output format: {stats['out_fmt']}\n"
                f"Output: {stats['out_path']}\n"
                f"Query sequences: {stats['queries']}\n"
                f"Hits: {stats['hits']}\n"
                f"BLAST exit code: {stats['blast_exit_code']}\n"
                "\nResult preview (first 500 lines):\n"
                + head_lines(stats["out_path"]) + "\n"
            )

        run_cancellable(self, work, done)


def best_id_converter(query_fasta, subject_fasta, out_prefix, threads=2,
                      use_diamond=False, log=None):
    """Port of BestIDConverter.process().

    Runs ReciprocalBlast with 5 retained best hits and min identity 0, then
    writes ``<prefix>.IDconverted.Result.xls`` with a Query_ID/Subject_ID/
    Quality table, classifying every first-seen query as
    Excellent/Good/Average/Fair/Poor from the reciprocal mapping table.
    """
    query_fasta = _require_file(query_fasta, "query protein FASTA")
    subject_fasta = _require_file(subject_fasta, "subject protein FASTA")
    prefix = os.fspath(out_prefix)
    if prefix == "":
        raise ValueError("out_prefix is required")
    result = reciprocal_blast(
        query_fasta, subject_fasta, prefix,
        threads=threads, evalue="1e-5", min_identity="0",
        min_weighted_coverage="0.33", retain_best_hit="5",
        use_diamond=use_diamond, clean_tmp=True, log=log,
    )
    if result["status"] != "SUCCESS":
        return result
    mapping_path = result["mapping_table"]
    out_path = prefix + ".IDconverted.Result.xls"
    quality_order = ("Excellent", "Good", "Average", "Fair", "Poor")
    seen = set()
    rows = 0
    with open(mapping_path, "r", encoding="utf-8") as reader:
        lines = reader.read().splitlines()
    with open(out_path, "w", encoding="utf-8") as writer:
        writer.write("Query_ID\tSubject_ID\tQuality\n")
        for level in quality_order:
            for line in lines:
                columns = line.split("\t")
                if not columns or columns[0] == "Query_ID":
                    continue
                if len(columns) < 6:
                    continue
                if columns[5] == "Hit":
                    if columns[1] == "1" and columns[3] == "1":
                        flag = "Excellent"
                    elif columns[1] == "1":
                        flag = "Good"
                    elif columns[3] == "1":
                        flag = "Average"
                    else:
                        flag = "Fair"
                else:
                    flag = "Poor"
                if flag != level or columns[0] in seen:
                    continue
                seen.add(columns[0])
                writer.write(f"{columns[0]}\t{columns[2]}\t{flag}\n")
                rows += 1
    result["id_converted_path"] = out_path
    result["id_converted_rows"] = rows
    return result


class BestIDConverterController(GxfPageController):
    def setup(self):
        self.query_entry = self.builder.get_object("query_fasta_entry")
        self.query_btn = self.builder.get_object("query_fasta_btn")
        self.subject_entry = self.builder.get_object("subject_fasta_entry")
        self.subject_btn = self.builder.get_object("subject_fasta_btn")
        self.prefix_entry = self.builder.get_object("output_prefix_entry")
        self.prefix_btn = self.builder.get_object("output_prefix_btn")
        self.diamond_check = self.builder.get_object("use_diamond_check")

        for btn, entry, title in (
            (self.query_btn, self.query_entry, "Select Query Protein FASTA"),
            (self.subject_btn, self.subject_entry, "Select Subject Protein FASTA"),
        ):
            bind_file_chooser(btn, entry, self.window, mode="open", title=title)
        bind_file_chooser(
            self.prefix_btn, self.prefix_entry, self.window,
            mode="save", title="Set Output File Prefix",
        )
        for entry, is_output in (
            (self.query_entry, False),
            (self.subject_entry, False),
            (self.prefix_entry, True),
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
        query = self.query_entry.get_text().strip()
        subject = self.subject_entry.get_text().strip()
        prefix = self.prefix_entry.get_text().strip()
        for label, path in (("query", query), ("subject", subject)):
            if not path or not os.path.isfile(path):
                self._append_log(
                    f"[BestIDConverter] Error: {label} protein FASTA not "
                    f"found: {path or '(not set)'}"
                )
                return
        if not prefix:
            prefix = os.path.join(
                os.path.dirname(query) or ".",
                os.path.splitext(os.path.basename(query))[0] + ".bestID",
            )
        use_diamond = self.diamond_check.get_active()
        self._append_log(
            f"[BestIDConverter] Starting: {query} vs {subject} -> {prefix}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BestIDConverter] Error: {error}")
                self._set_result(f"# The Best ID Converter\n\nError:\n{error}\n")
                return
            if stats["status"] != "SUCCESS":
                message = stats.get("error", "") or stats["status"]
                self._append_log(f"[BestIDConverter] Failed: {message}")
                self._set_result(
                    "# The Best ID Converter\n"
                    f"Status: {stats['status']}\nError: {message}\n"
                )
                return
            self._append_log(
                f"[BestIDConverter] Finished: {stats['id_converted_rows']} "
                f"mapping row(s)."
            )
            self._append_log(
                f"[BestIDConverter] Output: {stats['id_converted_path']}"
            )
            self._set_result(
                "# The Best ID Converter\n"
                f"Query: {query}\n"
                f"Subject: {subject}\n"
                f"Mode: {'DIAMOND' if use_diamond else 'BLAST'}\n"
                f"Output prefix: {stats['out_prefix']}\n"
                f"Reciprocal hits: {stats['hit_count']}\n"
                "\nOutput files:\n"
                f"  {stats['id_converted_path']}\n"
                "\nResult preview (first 500 lines):\n"
                + head_lines(stats["id_converted_path"]) + "\n"
                f"  {stats['mapping_table']}\n"
            )

        run_cancellable(self, 
            lambda: best_id_converter(
                query, subject, prefix,
                threads=max_threads(),
                use_diamond=use_diamond, log=self._append_log,
            ),
            done,
        )
