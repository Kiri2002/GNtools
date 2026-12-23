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

from gntools.tools.blast_xml_tables import xml_to_json, xml_to_table  # noqa: E402
from gntools.tools.blast_defaults import (  # noqa: E402
    DEFAULT_ALIGNMENTS_TEXT, DEFAULT_EVALUE, DEFAULT_HITS_TEXT,
    DEFAULT_OUTFMT, apply_blast_defaults, blast_outfmt,
    blast_program_for_types, detect_fasta_type, detect_sequence_file_type,
    detect_sequence_text_type, evalue_text, fasta_from_text,
    fastq_to_fasta, head_lines, max_threads, run_process,
    run_cancellable, sequence_file_format,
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
    """Port of CompareTwoSeqSet.compare() for the unified query/subject page.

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


def _output_extension(out_fmt):
    if out_fmt == "5":
        return ".xml"
    if out_fmt == "15":
        return ".json"
    return ".txt"


_BLAST_OUTPUT_SUFFIXES = {
    "tabular": ".tsv",
    "xml": ".xml",
    "json": ".json",
    "fasta": ".fasta",
}
_BLAST_FASTA_SUFFIXES = (".fasta", ".fa", ".faa", ".fna", ".ffn", ".frn")


def _blast_supported_suffix(ext):
    low = (ext or "").lower()
    if low == ".tsv":
        return "tabular"
    if low == ".xml":
        return "xml"
    if low == ".json":
        return "json"
    if low in _BLAST_FASTA_SUFFIXES:
        return "fasta"
    return None


class BlastQueryVsSubjectController(GxfPageController):
    """Unified query-vs-subject BLAST page (files, paste, FASTA or FastQ)."""

    tool_label = "BlastQueryVsSubject"

    def setup(self):
        self.query_notebook = self.builder.get_object("query_notebook")
        self.subject_notebook = self.builder.get_object("subject_notebook")
        self.query_entry = self.builder.get_object("query_fasta_entry")
        self.query_btn = self.builder.get_object("query_fasta_btn")
        self.query_view = self.builder.get_object("query_set_textview")
        self.subject_entry = self.builder.get_object("subject_fasta_entry")
        self.subject_btn = self.builder.get_object("subject_fasta_btn")
        self.subject_view = self.builder.get_object("subject_set_textview")
        self.output_entry = self.builder.get_object("output_blast_entry")
        self.output_btn = self.builder.get_object("output_blast_btn")
        self.query_type_label = self.builder.get_object("query_type_label")
        self.subject_type_label = self.builder.get_object(
            "subject_type_label"
        )
        self.program_label = self.builder.get_object("blast_program_label")
        self.mode_hint_label = self.builder.get_object("mode_hint_label")
        self.mode_warning_label = self.builder.get_object(
            "mode_warning_label"
        )
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.hits_entry = self.builder.get_object("num_hits_entry")
        self.alignments_entry = self.builder.get_object(
            "num_alignments_entry"
        )
        self.outfmt_tabular_check = self.builder.get_object(
            "outfmt_tabular_check"
        )
        self.outfmt_xml_check = self.builder.get_object("outfmt_xml_check")
        self.outfmt_json_check = self.builder.get_object("outfmt_json_check")
        self.fasta_extract_check = self.builder.get_object(
            "fasta_extract_check"
        )
        self.output_suffix_label = self.builder.get_object(
            "output_suffix_label"
        )
        self._auto_output_base = ""
        self._updating_output = False

        bind_file_chooser(
            self.query_btn, self.query_entry, self.window,
            mode="open", title="Select Query FASTA/FastQ File",
        )
        bind_file_chooser(
            self.subject_btn, self.subject_entry, self.window,
            mode="open", title="Select Subject FASTA/FastQ File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save BLAST Result",
        )
        for entry in (self.query_entry, self.subject_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_entry_drop, entry)
            entry.add_controller(target)
        drop = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        drop.connect("drop", self._on_entry_drop, self.output_entry)
        self.output_entry.add_controller(drop)

        self.run_btn.connect("clicked", self._on_run_clicked)
        self._detect_timeout = None
        self._detected_program = None
        self.query_entry.connect("changed", self._on_input_changed)
        self.subject_entry.connect("changed", self._on_input_changed)
        self.query_view.get_buffer().connect("changed", self._on_input_changed)
        self.subject_view.get_buffer().connect(
            "changed", self._on_input_changed
        )
        self.query_notebook.connect("switch-page",
                                    self._on_notebook_switched)
        self.subject_notebook.connect("switch-page",
                                      self._on_notebook_switched)
        self.output_entry.connect("changed", self._on_output_changed)
        for check in (
            self.outfmt_tabular_check, self.outfmt_xml_check,
            self.outfmt_json_check, self.fasta_extract_check,
        ):
            check.connect("toggled", self._on_output_format_toggled)
        apply_blast_defaults(self.evalue_entry, self.hits_entry,
                             self.alignments_entry)
        self._refresh_detection()
        self._update_output_default()
        self._update_suffix_preview()

    def _on_entry_drop(self, _target, value, _x, _y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files or not files[0].get_path():
            return False
        entry.set_text(files[0].get_path())
        return True

    def _on_input_changed(self, _widget):
        if self._detect_timeout is not None:
            GLib.source_remove(self._detect_timeout)
        self._detect_timeout = GLib.timeout_add(
            250, self._detect_after_delay
        )

    def _detect_after_delay(self):
        self._detect_timeout = None
        self._refresh_detection()
        self._update_output_default()
        self._update_suffix_preview()
        return False

    def _on_notebook_switched(self, _notebook, _page, _page_num):
        self._refresh_detection()
        self._update_output_default()
        self._update_suffix_preview()

    def _selected_output_formats(self):
        formats = []
        if self.outfmt_tabular_check.get_active():
            formats.append("tabular")
        if self.outfmt_xml_check.get_active():
            formats.append("xml")
        if self.outfmt_json_check.get_active():
            formats.append("json")
        if self.fasta_extract_check.get_active():
            formats.append("fasta")
        return formats

    def _output_query_info(self):
        query_paste = (self.query_notebook is not None
                       and self.query_notebook.get_current_page() == 1)
        query_file = self.query_entry.get_text().strip()
        if query_paste:
            if not self._view_text(self.query_view).strip():
                return None, "query"
            return os.getcwd(), "query"
        if not query_file:
            return None, "query"
        return (os.path.dirname(os.path.abspath(query_file))
                or os.getcwd(),
                os.path.splitext(os.path.basename(query_file))[0]
                or "query")

    def _subject_stem(self):
        subject_paste = (self.subject_notebook is not None
                         and self.subject_notebook.get_current_page() == 1)
        subject_file = self.subject_entry.get_text().strip()
        if subject_paste:
            return "subject"
        return (os.path.splitext(os.path.basename(subject_file))[0]
                or "subject")

    def _default_output_base(self):
        directory, query_stem = self._output_query_info()
        if directory is None:
            return ""
        return os.path.join(
            directory, f"{query_stem}_blast_{self._subject_stem()}"
        )

    def _split_output_text(self, text):
        text = (text or "").strip()
        if not text:
            return "", "", "empty"
        if text == self._auto_output_base:
            return text, "", "none"
        expanded = os.path.expanduser(text)
        if os.path.isdir(expanded):
            return expanded, "", "directory"
        base, ext = os.path.splitext(text)
        if ext:
            kind = _blast_supported_suffix(ext)
            if kind:
                return base, ext, kind
            return text, ext, "unsupported"
        return text, "", "none"

    def _output_suffixes(self, typed_suffix="", typed_kind=None):
        formats = set(self._selected_output_formats())
        suffixes = {}
        if "tabular" in formats:
            suffixes["tabular"] = ".tsv"
        if "xml" in formats:
            suffixes["xml"] = ".xml"
        if "json" in formats:
            suffixes["json"] = ".json"
        if "fasta" in formats:
            if (typed_kind == "fasta"
                    and typed_suffix.lower() in _BLAST_FASTA_SUFFIXES):
                suffixes["fasta"] = typed_suffix
            else:
                suffixes["fasta"] = ".fasta"
        return suffixes

    def _update_output_default(self):
        if self._updating_output:
            return
        default_base = self._default_output_base()
        if not default_base:
            self._update_suffix_preview()
            return
        current = self.output_entry.get_text().strip()
        if not current or current == self._auto_output_base:
            self._updating_output = True
            try:
                self.output_entry.set_text(default_base)
            finally:
                self._updating_output = False
            self._auto_output_base = default_base
        self._update_suffix_preview()

    def _update_suffix_preview(self):
        if self.output_suffix_label is None:
            return
        _base, typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        suffixes = self._output_suffixes(
            typed_suffix, typed_state if typed_state in
            ("tabular", "xml", "json", "fasta") else None
        )
        text = " ".join(suffixes[k] for k in
                        ("tabular", "xml", "json", "fasta") if k in suffixes)
        if not text:
            text = "(no output selected)"
        if typed_suffix and typed_state in ("tabular", "xml", "json", "fasta"):
            color = "#26a269"
        elif typed_suffix and typed_state == "unsupported":
            color = "#c01c28"
        else:
            color = "#3584e4"
        self.output_suffix_label.set_markup(
            f'<span foreground="{color}">'
            f'{GLib.markup_escape_text(text)}</span>'
        )

    def _on_output_changed(self, _entry):
        if self._updating_output:
            return
        self._auto_output_base = ""
        self._update_suffix_preview()

    def _on_output_format_toggled(self, _check):
        self._update_suffix_preview()

    @staticmethod
    def _view_text(view):
        buffer = view.get_buffer()
        return buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(),
                               True)

    def _source_info(self, notebook, entry, view):
        if notebook is not None and notebook.get_current_page() == 1:
            text = self._view_text(view)
            if not text.strip():
                return "Unknown", "—", "Paste"
            sequence_type = detect_sequence_text_type(text)
            label = sequence_type
            if text.lstrip().startswith("@"):
                label = f"{sequence_type} (FastQ)"
            return sequence_type, label, "Paste"
        path = entry.get_text().strip()
        if not path or not os.path.isfile(path):
            return "Unknown", "—", "File"
        file_type = detect_sequence_file_type(path)
        file_format = sequence_file_format(path)
        label = file_type
        if file_format == "FastQ":
            label = f"{file_type} (FastQ)"
        return file_type, label, "File"

    def _refresh_detection(self):
        query_type, query_label, query_mode = self._source_info(
            self.query_notebook, self.query_entry, self.query_view
        )
        subject_type, subject_label, subject_mode = self._source_info(
            self.subject_notebook, self.subject_entry, self.subject_view
        )
        if self.query_type_label is not None:
            self.query_type_label.set_text(
                "Detected type: " + (query_label or "—")
            )
        if self.subject_type_label is not None:
            self.subject_type_label.set_text(
                "Detected type: " + (subject_label or "—")
            )
        if query_type == "Unknown" or subject_type == "Unknown":
            if self.mode_hint_label is not None:
                self.mode_hint_label.set_text(
                    "Select a query and a subject (file or paste) to "
                    "auto-detect their types and choose the BLAST program."
                )
            if self.mode_warning_label is not None:
                self.mode_warning_label.set_visible(False)
            if self.program_label is not None:
                self.program_label.set_text("Auto")
            self._detected_program = None
            self.run_btn.set_sensitive(True)
            return
        warning = ""
        if "Mixed" in (query_type, subject_type):
            warning = ("Mixed protein/nucleotide sequences detected; split "
                       "them into separate inputs.")
        program = blast_program_for_types(query_type, subject_type)
        if warning or program is None:
            if self.mode_hint_label is not None:
                self.mode_hint_label.set_text(
                    f"Query: {query_type} · Subject: {subject_type}"
                )
            if self.mode_warning_label is not None:
                self.mode_warning_label.set_text(
                    warning or "No supported program matches these types."
                )
                self.mode_warning_label.set_visible(True)
            if self.program_label is not None:
                self.program_label.set_text("Auto")
            self._detected_program = None
            self.run_btn.set_sensitive(False)
            return
        explanation = {
            "blastp": "Direct protein–protein comparison",
            "blastn": "Direct nucleotide–nucleotide comparison",
            "tblastn": "Protein query vs translated DNA database",
            "blastx": "Translated DNA query vs protein database",
        }.get(program, program)
        if self.mode_hint_label is not None:
            self.mode_hint_label.set_text(
                f"Query: {query_type} ({query_mode}) · Subject: "
                f"{subject_type} ({subject_mode}) → {program} "
                f"({explanation})"
            )
        if self.program_label is not None:
            self.program_label.set_text(f"Auto ({program})")
        if self.mode_warning_label is not None:
            self.mode_warning_label.set_visible(False)
        self._detected_program = program
        self.run_btn.set_sensitive(True)

    def _materialize_source(self, notebook, entry, view, default_id, temps):
        if notebook is not None and notebook.get_current_page() == 1:
            text = self._view_text(view).strip()
            if not text:
                raise ValueError(f"{default_id} input is empty")
            handle, fasta_path = tempfile.mkstemp(
                prefix=f"gntools_{default_id.lower()}_", suffix=".fasta"
            )
            os.close(handle)
            temps.append(fasta_path)
            if text.startswith("@"):
                handle, fastq_path = tempfile.mkstemp(
                    prefix=f"gntools_{default_id.lower()}_", suffix=".fq"
                )
                os.close(handle)
                with open(fastq_path, "w", encoding="utf-8") as writer:
                    writer.write(text + "\n")
                try:
                    fastq_to_fasta(fastq_path, fasta_path)
                finally:
                    try:
                        os.unlink(fastq_path)
                    except OSError:
                        pass
            else:
                with open(fasta_path, "w", encoding="utf-8") as writer:
                    writer.write(fasta_from_text(text, default_id))
            return fasta_path, "Paste"
        path = entry.get_text().strip()
        if not path or not os.path.isfile(path):
            raise ValueError(f"{default_id} file not found: "
                             f"{path or '(not set)'}")
        if sequence_file_format(path) == "FastQ":
            handle, fasta_path = tempfile.mkstemp(
                prefix=f"gntools_{default_id.lower()}_", suffix=".fasta"
            )
            os.close(handle)
            temps.append(fasta_path)
            fastq_to_fasta(path, fasta_path)
            return fasta_path, f"FastQ: {path}"
        return path, path

    def _on_run_clicked(self, _button):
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
        temps = []
        try:
            query_path, query_source = self._materialize_source(
                self.query_notebook, self.query_entry, self.query_view,
                "Query", temps,
            )
            subject_path, subject_source = self._materialize_source(
                self.subject_notebook, self.subject_entry, self.subject_view,
                "Subject", temps,
            )
            query_type = detect_fasta_type(query_path)
            subject_type = detect_fasta_type(subject_path)
            blast_type = blast_program_for_types(query_type, subject_type)
            if blast_type is None:
                raise ValueError("unsupported sequence type combination")
        except (ValueError, OSError) as error:
            for path in temps:
                try:
                    os.unlink(path)
                except OSError:
                    pass
            self._append_log(f"[{self.tool_label}] Error: {error}")
            return

        selected_formats = self._selected_output_formats()
        if not selected_formats:
            for path in temps:
                try:
                    os.unlink(path)
                except OSError:
                    pass
            self._append_log(
                "[BlastQueryVsSubject] Error: select at least one output "
                "format (Tabular, XML, JSON or Fasta extract)."
            )
            return
        typed_base, typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        default_base = self._default_output_base()
        if not typed_base:
            base_path = default_base
        elif typed_state == "directory":
            base_path = os.path.join(
                typed_base, os.path.basename(default_base)
            )
        else:
            base_path = typed_base
        base_path = os.path.abspath(os.path.expanduser(base_path))
        output_suffixes = self._output_suffixes(
            typed_suffix,
            typed_state if typed_state in ("tabular", "xml", "json", "fasta")
            else None,
        )
        xml_selected = "xml" in selected_formats
        if xml_selected:
            xml_path = base_path + output_suffixes["xml"]
            xml_temporary = False
        else:
            handle, xml_path = tempfile.mkstemp(
                prefix="gntools_blast_", suffix=".xml"
            )
            os.close(handle)
            xml_temporary = True
        output_paths = {
            kind: base_path + output_suffixes[kind]
            for kind in selected_formats if kind in output_suffixes
        }
        self._append_log(
            f"[{self.tool_label}] Starting: {blast_type} "
            f"query={query_source} subject={subject_source} -> "
            + ", ".join(output_paths.values())
        )

        def work():
            xml_stats = None
            try:
                xml_stats = blast_two_sets(
                    query_path, subject_path, xml_path,
                    blast_type=blast_type, threads=max_threads(),
                    evalue=evalue_text(self.evalue_entry),
                    num_hits=self.hits_entry.get_text().strip(),
                    num_alignments=self.alignments_entry.get_text().strip(),
                    out_fmt="5", log=self._append_log,
                )
                if xml_stats.get("status") != "SUCCESS":
                    return xml_stats
                if "tabular" in selected_formats:
                    xml_to_table(
                        xml_path, output_paths["tabular"], mode="blast",
                        log=self._append_log,
                    )
                if "json" in selected_formats:
                    xml_to_json(
                        xml_path, output_paths["json"],
                        log=self._append_log,
                    )
                if "fasta" in selected_formats:
                    shutil.copyfile(
                        subject_path, output_paths["fasta"]
                    )
                    self._append_log(
                        f"[{self.tool_label}] Subject FASTA written: "
                        f"{output_paths['fasta']}"
                    )
                xml_stats["output_paths"] = dict(output_paths)
                xml_stats["selected_formats"] = list(selected_formats)
                xml_stats["primary_output"] = (
                    output_paths.get("tabular")
                    or output_paths.get("xml")
                    or output_paths.get("json")
                    or output_paths.get("fasta")
                )
                return xml_stats
            finally:
                if xml_temporary:
                    try:
                        os.unlink(xml_path)
                    except OSError:
                        pass
                for path in temps:
                    try:
                        os.unlink(path)
                    except OSError:
                        pass

        def done(stats, error):
            if error is not None:
                self._append_log(f"[{self.tool_label}] Error: {error}")
                self._set_result(
                    f"# BLAST Query vs Subject\n\nError:\n{error}\n"
                )
                return
            self._append_log(
                f"[{self.tool_label}] {stats['status']}: "
                f"{stats['queries']} query sequence(s), "
                f"{stats['hits']} hit(s), exit "
                f"{stats['blast_exit_code']}."
            )
            output_paths = stats.get("output_paths", {})
            for kind in ("tabular", "xml", "json", "fasta"):
                if kind in output_paths:
                    self._append_log(
                        f"[{self.tool_label}] {kind.upper()} output: "
                        f"{output_paths[kind]}"
                    )
            primary = stats.get("primary_output") or stats["out_path"]
            self._append_log(f"[{self.tool_label}] Output: {primary}")
            lines = [
                "# BLAST Query vs Subject",
                f"Status: {stats['status']}",
                f"Program: {stats['blast_type']}",
                "Output formats: " + ", ".join(
                    stats.get("selected_formats", [])
                ),
                f"Query: {query_source}",
                f"Subject: {subject_source}",
            ]
            for kind in ("tabular", "xml", "json", "fasta"):
                if kind in output_paths:
                    lines.append(f"Output {kind}: {output_paths[kind]}")
            lines.extend([
                f"Query sequences: {stats['queries']}",
                f"Hits: {stats['hits']}",
                f"BLAST exit code: {stats['blast_exit_code']}",
            ])
            if stats.get("error"):
                lines.append(f"Error: {stats['error']}")
            if stats.get("commands"):
                lines.append("")
                lines.append("Commands:")
                lines.extend(f"  {cmd}" for cmd in stats["commands"])
            lines.append("")
            lines.append("Result preview (first 500 lines):")
            lines.append(head_lines(primary))
            self._set_result("\n".join(lines) + "\n")

        run_cancellable(self, work, done)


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
