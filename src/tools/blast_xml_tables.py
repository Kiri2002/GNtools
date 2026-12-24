"""TBtools-compatible BLAST XML to table converters.

Core-only port of the three TBtools converters exposed by
``biocjava.GUIexcutors.Blast.BlastXML2TableGUIPanel``:

``blast``
    ``biocjava.bioIO.BlastXml.BlastXmlToBlastFoolTable#xml2ShowerTable``
    -- BLAST+ / ``-outfmt 6`` style table (14 columns, header line).
``tb``
    ``biocjava.bioIO.BlastXml.BlastXmlToSelfDefinedTable#xml2table``
    -- TBtools self-defined table (22 columns, header line, per-hit
    non-overlapping HSP statistics).
``summary``
    ``biocjava.bioIO.BlastXml.BlastXMLSummaryTable#summary``
    -- word-frequency summary table (no header, top-2 words + up to six
    hit definitions).

The XML is read with :mod:`xml.parsers.expat` in streaming mode, mirroring
``BlastXmlReaderBigFile``: iterations are consumed one at a time and released,
so large result files do not need to be held in memory.

Byte-for-byte parity with TBtools 2.570 requires emulating a few Java
behaviours that plain Python code would not produce:

* ``Double.toString`` for every ``double`` column (``tb`` mode),
* ``DecimalFormat("#")`` / ``DecimalFormat("##.###")`` (``blast`` mode,
  half-even rounding of the shortest decimal digits, no grouping) using the
  ``.`` decimal separator,
* ``String.split`` whitespace semantics (ASCII ``\\s``),
* ``HashMap`` iteration order for the word counter of the ``summary`` mode
  (tie breaking after the stable count sort depends on bucket order).
"""

from __future__ import annotations

import json
import math
import os
import re
import sys
import tempfile
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_FLOOR, ROUND_HALF_EVEN, localcontext
import xml.parsers.expat as expat

__all__ = ["xml_to_table", "xml_to_json"]

MODES = ("blast", "tb", "summary")

# Java's regex ``\s`` is ASCII-only.
_WS_CLASS = r"[ \t\n\x0B\f\r]"
_WS_SPLIT = _WS_CLASS + "+"
_BRACKET_RE = re.compile(r"\[[^ \t\n\x0B\f\r]+ [^ \t\n\x0B\f\r]+\]")

_BLAST_HEADER = (
    "QueryID\tSubjectID\tIdentity\tAlignmentLen\tMismatch\tGapOpen\t"
    "QueryStart\tQueryEnd\tSubjectStart\tSubjectEnd\tE-value\tBitScore\t"
    "SubjectDefID\tSubjectDef"
)
_TB_HEADER = (
    "Query_def\tQuery_len\tSubject_id\tSubject_def\tSubject_accession\t"
    "Subject_Len\tWeightCoverage\tSubject_Min_evalue\tSubject_Mean_evalue\t"
    "Subject_Max_evalue\tQuery_Start\tQuery_End\tSubject_Start\tSubject_End\t"
    "Min_Identity\tMax_Identity\tMin_BitScore\tMax_BitScore\t"
    "Query_NonOverlapped_Hsp_Num\tSubject_NonOverlapped_Hsp_Num\t"
    "Query_Confident_AlignLen\tSubject_Confident_AlignLen"
)

_DOUBLE_MAX = sys.float_info.max
_INT_MAX = 2 ** 31 - 1
_INT_MIN = -(2 ** 31)

_BLAST_TYPES = ("blastn", "blastp", "blastx", "tblastn", "tblastx")

_FILTERED_WORDS = frozenset(
    (
        "protein",
        "proteins",
        "predicted",
        "putative",
        "like",
        "of",
        "probable",
        "from",
        "isoform",
        "the",
        "to",
        "member",
        "recname:",
        "altname:",
        "flags:",
        "precursor",
    )
)


# ---------------------------------------------------------------------------
# Java compatibility helpers
# ---------------------------------------------------------------------------

def _java_trim(text):
    """``String.trim``: strips code points <= U+0020 only."""
    start = 0
    end = len(text)
    while start < end and text[start] <= " ":
        start += 1
    while end > start and text[end - 1] <= " ":
        end -= 1
    return text[start:end]


def _java_split(text, pattern, limit=0):
    """``String.split`` with Java semantics (ASCII ``\\s`` handled by caller)."""
    if text == "":
        # Java returns [""] because the pattern never matches.
        return [""]
    if limit and limit > 0:
        return re.split(pattern, text, maxsplit=limit - 1)
    parts = re.split(pattern, text)
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def _java_shortest_digits(value):
    """Return ``(digits, exponent)`` matching JDK 17's digit generation.

    The value is ``digits[0].digits[1:] * 10 ** exponent``.  JDK 17's
    ``Double.toString`` uses the pre-Schubfach ``FloatingDecimal`` algorithm.
    Its integer fast path keeps the exact ``long`` value, rounded by an
    "insignificant digits" count instead of always returning the shortest
    representation; that only changes the output for integral doubles in
    ``[2**53, 2**63)`` (never produced by BLAST statistics, but reproduced
    here).  Non-integral values use the shortest round-trip representation,
    which agrees with the JDK 17 output.
    """
    magnitude = abs(value)
    if magnitude == 0.0:
        return "0", 0
    if magnitude.is_integer() and magnitude < 9223372036854775808.0:
        exact = int(magnitude)
        binary_exponent = exact.bit_length() - 1
        # insignificantDigitsForPow2(binExp - nSignificantBits - 1) with the
        # normal-double nSignificantBits constant (53) used by FloatingDecimal.
        extra = binary_exponent - 53 - 1
        insignificant = (len(str(1 << extra)) - 1) if extra > 1 else 0
        if insignificant:
            power = 10 ** insignificant
            scaled = (exact + power // 2) // power
        else:
            scaled = exact
        text = str(scaled)
        exponent = len(text) - 1 + insignificant
        digits = text.rstrip("0") or "0"
        return digits, exponent

    text = repr(magnitude)
    if "e" in text or "E" in text:
        mantissa, exponent_text = re.split("[eE]", text)
        exp10 = int(exponent_text)
    else:
        mantissa, exp10 = text, 0
    if "." in mantissa:
        int_part, frac_part = mantissa.split(".")
    else:
        int_part, frac_part = mantissa, ""
    digits = int_part + frac_part
    point = len(int_part)
    lead = 0
    while lead < len(digits) - 1 and digits[lead] == "0":
        lead += 1
    point -= lead
    digits = digits[lead:].rstrip("0") or "0"
    return digits, point - 1 + exp10


def _java_double_to_string(value):
    """``Double.toString`` for a finite/infinite/NaN ``float``."""
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    if value == 0.0:
        return "-0.0" if math.copysign(1.0, value) < 0 else "0.0"

    sign = "-" if value < 0 else ""
    digits, exponent = _java_shortest_digits(value)
    if -3 <= exponent < 7:
        if exponent >= 0:
            if len(digits) <= exponent + 1:
                int_digits = digits + "0" * (exponent + 1 - len(digits))
                frac_digits = "0"
            else:
                int_digits = digits[: exponent + 1]
                frac_digits = digits[exponent + 1:] or "0"
        else:
            int_digits = "0"
            frac_digits = "0" * (-exponent - 1) + digits
        return sign + int_digits + "." + frac_digits

    return sign + digits[0] + "." + (digits[1:] or "0") + "E" + str(exponent)


def _java_decimal_format(value, max_fraction_digits):
    """``DecimalFormat`` with pattern ``#`` (0) or ``##.###`` (3).

    ``DecimalFormat`` rounds the shortest decimal digits produced by
    ``FloatingDecimal``; only an exact half-way tail is resolved against the
    true binary value (``digitsRoundedUp``), not against the rounded digits.
    """
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "\u221e" if value > 0 else "-\u221e"
    sign = "-" if math.copysign(1.0, value) < 0 else ""
    digits, exponent = _java_shortest_digits(abs(value))
    scale = exponent - (len(digits) - 1)
    with localcontext() as ctx:
        ctx.prec = 400
        rounded_quantum = Decimal(1).scaleb(-max_fraction_digits)
        decimal = Decimal(digits).scaleb(scale)
        lower = decimal.quantize(rounded_quantum, rounding=ROUND_FLOOR)
        upper = lower + rounded_quantum
        middle = (lower + upper) / 2
        if decimal == middle:
            exact = Decimal(abs(value))
            if exact > middle:
                result = upper
            elif exact < middle:
                result = lower
            else:
                result = decimal.quantize(rounded_quantum, rounding=ROUND_HALF_EVEN)
        else:
            result = decimal.quantize(rounded_quantum, rounding=ROUND_HALF_EVEN)
        text = format(result, "f")
    if max_fraction_digits > 0 and "." in text:
        text = text.rstrip("0").rstrip(".")
    return sign + text


def _java_string_hash(text):
    """``String.hashCode`` (32-bit signed overflow)."""
    h = 0
    for char in text:
        h = (31 * h + ord(char)) & 0xFFFFFFFF
    return h


class _JavaHashMapOrder:
    """Insertion/iteration order of a ``java.util.HashMap`` for String keys."""

    __slots__ = ("_buckets", "_hashes", "_size", "_capacity", "_threshold")

    def __init__(self):
        self._capacity = 16
        self._threshold = 12  # capacity * 0.75
        self._size = 0
        self._buckets = [[] for _ in range(self._capacity)]
        self._hashes = {}

    @staticmethod
    def _spread(hash_code):
        return (hash_code ^ (hash_code >> 16)) & 0xFFFFFFFF

    def add(self, key):
        """Add a previously unseen key (existing keys keep their position)."""
        hash_code = _java_string_hash(key)
        self._hashes[key] = hash_code
        index = self._spread(hash_code) & (self._capacity - 1)
        self._buckets[index].append(key)
        self._size += 1
        if self._size > self._threshold:
            self._resize()

    def _resize(self):
        old_capacity = self._capacity
        self._capacity = old_capacity * 2
        self._threshold = self._capacity * 3 // 4
        new_buckets = [[] for _ in range(self._capacity)]
        for chain in self._buckets:
            for key in chain:
                index = self._spread(self._hashes[key]) & (self._capacity - 1)
                new_buckets[index].append(key)
        self._buckets = new_buckets

    def keys(self):
        for chain in self._buckets:
            for key in chain:
                yield key


# ---------------------------------------------------------------------------
# BLAST XML streaming reader (port of BlastXmlReaderBigFile)
# ---------------------------------------------------------------------------

class _Hsp:
    __slots__ = (
        "hsp_num",
        "hsp_bit_score",
        "hsp_score",
        "hsp_evalue",
        "hsp_query_from",
        "hsp_query_to",
        "hsp_hit_from",
        "hsp_hit_to",
        "hsp_query_frame",
        "hsp_hit_frame",
        "hsp_identity",
        "hsp_positive",
        "hsp_gaps",
        "hsp_align_len",
        "hsp_qseq",
        "hsp_hseq",
        "hsp_midline",
    )

    def __init__(self):
        for name in self.__slots__:
            setattr(self, name, None)

    def identity_percent(self):
        return float(self.hsp_positive) / float(self.hsp_align_len)


class _Hit:
    __slots__ = ("hit_num", "hit_id", "hit_def", "hit_accession", "hit_len", "hsps")

    def __init__(self):
        self.hit_num = None
        self.hit_id = None
        self.hit_def = None
        self.hit_accession = None
        self.hit_len = None
        self.hsps = []


class _Iteration:
    __slots__ = ("iter_num", "query_id", "query_def", "query_len", "hits")

    def __init__(self):
        self.iter_num = None
        self.query_id = None
        self.query_def = None
        self.query_len = None
        self.hits = []


_HSP_FIELDS = {
    "Hsp_num": "hsp_num",
    "Hsp_bit-score": "hsp_bit_score",
    "Hsp_score": "hsp_score",
    "Hsp_evalue": "hsp_evalue",
    "Hsp_query-from": "hsp_query_from",
    "Hsp_query-to": "hsp_query_to",
    "Hsp_hit-from": "hsp_hit_from",
    "Hsp_hit-to": "hsp_hit_to",
    "Hsp_query-frame": "hsp_query_frame",
    "Hsp_hit-frame": "hsp_hit_frame",
    "Hsp_identity": "hsp_identity",
    "Hsp_positive": "hsp_positive",
    "Hsp_gaps": "hsp_gaps",
    "Hsp_align-len": "hsp_align_len",
    "Hsp_qseq": "hsp_qseq",
    "Hsp_hseq": "hsp_hseq",
    "Hsp_midline": "hsp_midline",
}

_HIT_FIELDS = {
    "Hit_num": "hit_num",
    "Hit_id": "hit_id",
    "Hit_accession": "hit_accession",
    "Hit_len": "hit_len",
}

_ITERATION_FIELDS = {
    "Iteration_iter-num": "iter_num",
    "Iteration_query-ID": "query_id",
    "Iteration_query-def": "query_def",
    "Iteration_query-len": "query_len",
}

_BLAST_FIELDS = {
    "BlastOutput_program": "program",
    "BlastOutput_version": "version",
}

_VERSION_RE = re.compile(r"<BlastOutput_version>\s*([^<]*)</BlastOutput_version>")

_CAPTURED_TAGS = frozenset(
    set(_HSP_FIELDS)
    | set(_HIT_FIELDS)
    | {"Hit_def"}
    | set(_ITERATION_FIELDS)
    | set(_BLAST_FIELDS)
)


def _replace_line_endings(text):
    return re.split(r"\r\n|\r|\n", text)


def _prepare_xml(path):
    """Return ``(xml_source, is_temporary)``, applying TBtools' DIAMOND fix.

    ``BlastXmlReaderBigFile`` rewrites the file (``& `` -> ``&amp;``, one line
    per ``newLine()``) whenever ``BlastOutput_version`` mentions ``diamond``.
    """
    with open(path, "rb") as handle:
        head = handle.read(65536)
    match = _VERSION_RE.search(head.decode("utf-8", "replace"))
    if not match or "diamond" not in match.group(1):
        return path, False

    with open(path, "r", encoding="utf-8", errors="replace", newline="") as handle:
        text = handle.read()
    fixed = [line.replace("& ", "&amp;") for line in _replace_line_endings(text)]
    tmp = tempfile.NamedTemporaryFile(
        "w", suffix=".diamond.xml", encoding="utf-8", newline="\n", delete=False
    )
    try:
        tmp.write("\n".join(fixed) + "\n")
    finally:
        tmp.close()
    return tmp.name, True


class _BlastXmlReader:
    """Event reader matching ``BlastXmlReaderBigFile`` semantics.

    The reader is intentionally based on expat rather than ElementTree: the
    Java code consumes a *single* StAX characters event per field (only
    ``Hit_def`` accumulates events), so a field value containing an entity
    reference (``&amp;``) is truncated at that reference in TBtools.  expat
    reports character data in the same pieces (one call per contiguous run,
    one call per entity), which lets the port reproduce that quirk.
    """

    _CHUNK = 65536

    def __init__(self, path):
        self._source, self._temporary = _prepare_xml(path)
        self.program = None
        self.version = None
        self._saw_blastoutput = False
        self._ready = []
        self._eof = False
        self._iteration = None
        self._hit = None
        self._hsp = None
        self._capture_tag = None
        self._capture_parts = None
        try:
            self._file = open(self._source, "rb")
        except OSError as error:
            self.close()
            raise ValueError("Cannot open BLAST XML file '%s': %s" % (path, error)) from error
        self._parser = expat.ParserCreate()
        self._parser.StartElementHandler = self._start_element
        self._parser.EndElementHandler = self._end_element
        self._parser.CharacterDataHandler = self._characters
        try:
            self._next_iteration = self._read_next_iteration()
        except Exception:
            self.close()
            raise
        if not self._saw_blastoutput:
            self.close()
            raise ValueError(
                "'%s' is not a BLAST XML file: no <BlastOutput> element found"
                % path
            )

    def close(self):
        handle = getattr(self, "_file", None)
        if handle is not None:
            try:
                handle.close()
            except OSError:
                pass
            self._file = None
        if self._temporary:
            try:
                os.unlink(self._source)
            except OSError:
                pass
            self._temporary = False

    # -- expat handlers ----------------------------------------------------

    def _start_element(self, tag, attributes):
        if tag == "BlastOutput":
            self._saw_blastoutput = True
        elif tag == "Iteration":
            self._iteration = _Iteration()
        elif tag == "Hit":
            self._hit = _Hit()
        elif tag == "Hsp":
            self._hsp = _Hsp()
        if tag in _CAPTURED_TAGS:
            self._capture_tag = tag
            self._capture_parts = []

    def _characters(self, data):
        if self._capture_parts is not None:
            self._capture_parts.append(data)

    def _end_element(self, tag):
        if tag == self._capture_tag:
            parts = self._capture_parts or []
            if tag == "Hit_def":
                value = "".join(parts)
                if self._hit is not None:
                    self._hit.hit_def = value
            else:
                value = parts[0] if parts else None
                if tag == "Hit_accession" and not value:
                    value = "No_Accession"
                self._assign_field(tag, value)
            self._capture_tag = None
            self._capture_parts = None
        if tag == "Hsp":
            if self._hit is not None and self._hsp is not None:
                self._hit.hsps.append(self._hsp)
            self._hsp = None
        elif tag == "Hit":
            if self._hit is not None:
                if self._iteration is not None:
                    self._iteration.hits.append(self._hit)
            self._hit = None
        elif tag == "Iteration":
            if self._iteration is not None:
                self._ready.append(self._iteration)
            self._iteration = None

    def _assign_field(self, tag, value):
        if tag in _ITERATION_FIELDS:
            if self._iteration is not None:
                setattr(self._iteration, _ITERATION_FIELDS[tag], value)
        elif tag in _HIT_FIELDS:
            if self._hit is not None:
                setattr(self._hit, _HIT_FIELDS[tag], value)
        elif tag in _HSP_FIELDS:
            if self._hsp is not None:
                setattr(self._hsp, _HSP_FIELDS[tag], value)
        elif tag in _BLAST_FIELDS:
            setattr(self, _BLAST_FIELDS[tag], value)

    # -- iteration access --------------------------------------------------

    def _read_next_iteration(self):
        while not self._ready:
            if self._eof:
                return None
            chunk = self._file.read(self._CHUNK)
            if not chunk:
                self._eof = True
                try:
                    self._parser.Parse(b"", True)
                except expat.ExpatError as error:
                    raise ValueError(
                        "Invalid BLAST XML file: %s" % _expat_error(error)
                    ) from error
                if not self._ready:
                    return None
                continue
            try:
                self._parser.Parse(chunk, False)
            except expat.ExpatError as error:
                raise ValueError(
                    "Invalid BLAST XML file: %s" % _expat_error(error)
                ) from error
        return self._ready.pop(0)

    def has_next(self):
        return self._next_iteration is not None

    def next_iteration(self):
        current = self._next_iteration
        self._next_iteration = self._read_next_iteration()
        return current

    def blast_type(self):
        program = self.program
        if program is None:
            raise ValueError(
                "Input BLAST XML file contains no header info before <Iteration> "
                "(missing <BlastOutput_program>)"
            )
        lowered = program.lower()
        for name in _BLAST_TYPES:
            if lowered == name:
                return name
        raise ValueError(
            "Unsupported BLAST program '%s' in BlastOutput_program; expected one "
            "of %s" % (program, ", ".join(_BLAST_TYPES))
        )


def _expat_error(error):
    message = expat.ErrorString(error.code) or "XML error"
    return "%s: line %d, column %d" % (message, error.lineno, error.offset)


# ---------------------------------------------------------------------------
# Hit statistics (port of Hit#getHitStatisticsInfo / HitStatisticsInfo)
# ---------------------------------------------------------------------------

class _Position:
    __slots__ = ("start", "end")

    def __init__(self, start, end):
        self.start = start
        self.end = end


def _overlaps(position, seen_positions):
    for seen in seen_positions:
        min_start = min(position.start, seen.start)
        max_end = max(position.end, seen.end)
        if max_end - min_start > (
            position.end - position.start + (seen.end - seen.start)
        ):
            continue
        return True
    return False


class _HitStatistics:
    __slots__ = (
        "confidence_query_coverage",
        "confidence_subject_coverage",
        "min_evalue",
        "max_evalue",
        "min_bit_score",
        "max_bit_score",
        "min_identity_percent",
        "max_identity_percent",
        "min_query_start",
        "max_query_end",
        "min_subject_start",
        "max_subject_end",
        "query_non_overlapped_hsp_num",
        "subject_non_overlapped_hsp_num",
        "cumulate_query_confidence_alignment_len",
        "cumulate_subject_confidence_alignment_len",
    )


def _hit_statistics(hit, query_len, blast_type):
    """Port of ``Hit.getHitStatisticsInfo(queryLen, blastType)``."""
    hsps = hit.hsps
    total = len(hsps)
    subject_positions = [None] * total
    query_positions = [None] * total
    count = 0
    min_evalue = _DOUBLE_MAX
    max_evalue = -_DOUBLE_MAX
    min_bit_score = _DOUBLE_MAX
    max_bit_score = -_DOUBLE_MAX
    min_identity = _DOUBLE_MAX
    max_identity = -_DOUBLE_MAX

    for hsp in hsps:
        evalue = float(hsp.hsp_evalue)
        bit_score = float(hsp.hsp_bit_score)
        identity = hsp.identity_percent()
        if min_identity > identity:
            min_identity = identity
        if max_identity < identity:
            max_identity = identity
        if min_evalue > evalue:
            min_evalue = evalue
        if max_evalue < evalue:
            max_evalue = evalue
        if min_bit_score > bit_score:
            min_bit_score = bit_score
        if max_bit_score < bit_score:
            max_bit_score = bit_score
        query_start = int(hsp.hsp_query_from)
        query_end = int(hsp.hsp_query_to)
        subject_start = int(hsp.hsp_hit_from)
        subject_end = int(hsp.hsp_hit_to)
        if query_start > query_end:
            query_start, query_end = query_end, query_start
        if subject_start > subject_end:
            subject_start, subject_end = subject_end, subject_start
        query_positions[count] = _Position(query_start, query_end)
        subject_positions[count] = _Position(subject_start, subject_end)
        count += 1

    # Positions for arrays are never None past ``total``; the sort is stable and
    # orders longer intervals first, then by ascending start (PosInfo.compareTo).
    subject_positions.sort(key=lambda p: (-(p.end - p.start), p.start))
    query_positions.sort(key=lambda p: (-(p.end - p.start), p.start))

    min_query_start = _INT_MAX
    max_query_end = _INT_MIN
    min_subject_start = _INT_MAX
    max_subject_end = _INT_MIN
    query_non_overlap = 0
    subject_non_overlap = 0

    previous_subject = subject_positions[0]
    previous_query = query_positions[0]
    cumulate_query_len = previous_query.end - previous_query.start + 1
    cumulate_subject_len = previous_subject.end - previous_subject.start + 1
    if min_subject_start > previous_subject.start:
        min_subject_start = previous_subject.start
    if max_subject_end < previous_subject.end:
        max_subject_end = previous_subject.end
    if min_query_start > previous_query.start:
        min_query_start = previous_query.start
    if max_query_end < previous_query.end:
        max_query_end = previous_query.end
    query_non_overlap += 1
    subject_non_overlap += 1

    seen_subject = [previous_subject]
    seen_query = [previous_query]
    for index in range(1, total):
        current_subject = subject_positions[index]
        if not _overlaps(current_subject, seen_subject):
            cumulate_subject_len += current_subject.end - current_subject.start + 1
            seen_subject.append(current_subject)
            if min_subject_start > current_subject.start:
                min_subject_start = current_subject.start
            if max_subject_end < current_subject.end:
                max_subject_end = current_subject.end
            subject_non_overlap += 1
        current_query = query_positions[index]
        if _overlaps(current_query, seen_query):
            continue
        cumulate_query_len += current_query.end - current_query.start + 1
        seen_query.append(current_query)
        if min_query_start > current_query.start:
            min_query_start = current_query.start
        if max_query_end < current_query.end:
            max_query_end = current_query.end
        query_non_overlap += 1

    statistics = _HitStatistics()
    parsed_query_len = float(query_len)
    if blast_type is None or parsed_query_len <= 0.0:
        confidence_query_coverage = -10.0
        confidence_subject_coverage = -10.0
    else:
        confidence_query_coverage = cumulate_query_len / parsed_query_len
        confidence_subject_coverage = cumulate_subject_len / float(hit.hit_len)
    statistics.confidence_query_coverage = confidence_query_coverage
    statistics.confidence_subject_coverage = confidence_subject_coverage
    statistics.min_evalue = min_evalue
    statistics.max_evalue = max_evalue
    statistics.min_bit_score = min_bit_score
    statistics.max_bit_score = max_bit_score
    statistics.min_identity_percent = min_identity
    statistics.max_identity_percent = max_identity
    statistics.min_query_start = min_query_start
    statistics.max_query_end = max_query_end
    statistics.min_subject_start = min_subject_start
    statistics.max_subject_end = max_subject_end
    statistics.query_non_overlapped_hsp_num = query_non_overlap
    statistics.subject_non_overlapped_hsp_num = subject_non_overlap
    statistics.cumulate_query_confidence_alignment_len = cumulate_query_len
    statistics.cumulate_subject_confidence_alignment_len = cumulate_subject_len
    return statistics


# ---------------------------------------------------------------------------
# Output modes
# ---------------------------------------------------------------------------

def _log(log, message):
    if log is not None:
        log(message)


def _java_str(value):
    """``StringBuilder.append((String) null)`` semantics."""
    return "null" if value is None else value


def _require(value, field, mode):
    if value is None:
        raise ValueError(
            "BLAST XML is missing <%s> required by the '%s' output mode"
            % (field, mode)
        )
    return value


def _write_blast_table(reader, handle, log):
    handle.write(_BLAST_HEADER + "\n")
    rows = 0
    while reader.has_next():
        iteration = reader.next_iteration()
        query_def = _java_split(
            _require(iteration.query_def, "Iteration_query-def", "blast"), _WS_SPLIT
        )[0]
        for hit in iteration.hits:
            subject_id = hit.hit_id
            hit_def = _require(hit.hit_def, "Hit_def", "blast")
            hit_def_info = _java_split(hit_def, _WS_SPLIT, 2)
            hit_def_id = hit_def_info[0]
            hit_def_text = hit_def_info[1] if len(hit_def_info) == 2 else "-"
            for hsp in hit.hsps:
                align_len = int(
                    _require(hsp.hsp_align_len, "Hsp_align-len", "blast")
                )
                identity = int(
                    _require(hsp.hsp_identity, "Hsp_identity", "blast")
                )
                bit_score = _java_decimal_format(
                    float(
                        _require(hsp.hsp_bit_score, "Hsp_bit-score", "blast")
                    )
                    - 1.0,
                    0,
                )
                pident = _java_decimal_format(
                    identity / align_len * 100.0, 3
                )
                columns = [
                    query_def,
                    _java_str(subject_id),
                    pident,
                    str(align_len),
                    str(align_len - identity),
                    _java_str(hsp.hsp_gaps),
                    _java_str(hsp.hsp_query_from),
                    _java_str(hsp.hsp_query_to),
                    _java_str(hsp.hsp_hit_from),
                    _java_str(hsp.hsp_hit_to),
                    _java_str(hsp.hsp_evalue),
                    bit_score,
                    hit_def_id,
                    hit_def_text,
                ]
                handle.write("\t".join(columns) + "\n")
                rows += 1
        handle.flush()
    return rows


def _write_tb_table(reader, handle, log):
    blast_type = reader.blast_type()
    handle.write(_TB_HEADER + "\n")
    rows = 0
    while reader.has_next():
        iteration = reader.next_iteration()
        query_len = iteration.query_len
        prefix = "%s\t%s\t" % (_java_str(iteration.query_def), _java_str(query_len))
        for hit in iteration.hits:
            try:
                statistics = _hit_statistics(hit, query_len, blast_type)
                columns = [
                    prefix + _java_str(hit.hit_id),
                    _java_str(hit.hit_def),
                    _java_str(hit.hit_accession),
                    _java_str(hit.hit_len),
                    _java_double_to_string(
                        max(
                            statistics.confidence_query_coverage,
                            statistics.confidence_subject_coverage,
                        )
                    ),
                    _java_double_to_string(statistics.min_evalue),
                    _java_double_to_string(
                        (statistics.min_evalue + statistics.max_evalue) / 2.0
                    ),
                    _java_double_to_string(statistics.max_evalue),
                    str(statistics.min_query_start),
                    str(statistics.max_query_end),
                    str(statistics.min_subject_start),
                    str(statistics.max_subject_end),
                    _java_double_to_string(statistics.min_identity_percent),
                    _java_double_to_string(statistics.max_identity_percent),
                    _java_double_to_string(statistics.min_bit_score),
                    _java_double_to_string(statistics.max_bit_score),
                    str(statistics.query_non_overlapped_hsp_num),
                    str(statistics.subject_non_overlapped_hsp_num),
                    str(statistics.cumulate_query_confidence_alignment_len),
                    str(statistics.cumulate_subject_confidence_alignment_len),
                ]
                handle.write(_java_trim("\t".join(columns)) + "\n")
                rows += 1
            except Exception:
                # TBtools catches every exception per hit and skips the record.
                _log(
                    log,
                    "[BlastXML] Can not process Hit:==> "
                    "Hit{hitNum=%s, hitId=%s, hitDef=%s, hitAccession=%s, "
                    "hitLen=%s}"
                    % (
                        hit.hit_num,
                        hit.hit_id,
                        hit.hit_def,
                        hit.hit_accession,
                        hit.hit_len,
                    ),
                )
        handle.flush()
    return rows


def _write_summary_table(reader, handle, log, hit_num):
    rows = 0
    while reader.has_next():
        iteration = reader.next_iteration()
        query_def = _java_split(
            _require(iteration.query_def, "Iteration_query-def", "summary"),
            _WS_SPLIT,
        )[0]
        lines = []
        hit_count = 0
        for hit in iteration.hits:
            hit_count += 1
            if hit_count > hit_num:
                break
            lines.append(hit.hit_def)

        if not lines:
            handle.write(query_def + "\tNo Hit Found")
            handle.write("\tNA")
            for _ in range(6):
                handle.write("\tNA")
            handle.write("\n")
            rows += 1
            continue

        word_counts = _JavaHashMapOrder()
        counts = {}
        for line in lines:
            if line is None:
                raise ValueError(
                    "BLAST XML is missing <Hit_def> required by the 'summary' "
                    "output mode"
                )
            swissprot_index = line.find("OS=")
            if swissprot_index != -1:
                line = line[:swissprot_index]
            line = _BRACKET_RE.sub("", line).replace("Full=", "")
            for word in _java_split(line, _WS_SPLIT):
                if len(word) < 2 or word.lower() in _FILTERED_WORDS:
                    continue
                if word in counts:
                    counts[word] += 1
                    continue
                counts[word] = 1
                word_counts.add(word)

        ordered = sorted(word_counts.keys(), key=lambda word: -counts[word])
        if not ordered:
            # TBtools throws IndexOutOfBoundsException here.
            raise ValueError(
                "Cannot build the 'summary' table: query '%s' has hit "
                "definitions without any usable word" % query_def
            )
        if len(ordered) < 2:
            handle.write(
                query_def
                + "\t"
                + ordered[0]
                + "("
                + str(counts[ordered[0]])
                + ")\t"
            )
        else:
            handle.write(
                query_def
                + "\t"
                + ordered[0]
                + "("
                + str(counts[ordered[0]])
                + ")\t"
                + ordered[1]
                + "("
                + str(counts[ordered[1]])
                + ")"
            )

        index = 5
        for line in lines:
            if index < 0:
                break
            index -= 1
            handle.write("\t" + line)
        while index > 0:
            index -= 1
            handle.write("\tNA")
        handle.write("\n")
        rows += 1
    return rows


# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

def xml_to_table(xml_path, out_path, mode="blast", log=None, hit_num=20):
    """Convert a BLAST XML result file to a table, TBtools style.

    Parameters
    ----------
    xml_path : str | os.PathLike
        Input BLAST XML (``blastn/blastp/blastx/tblastn/tblastx -outfmt 5``).
    out_path : str | os.PathLike
        Output table path; the file is created/overwritten.
    mode : str
        ``"blast"`` (BLAST+ / outfmt 6 style), ``"tb"`` (TBtools self-defined
        table) or ``"summary"`` (top-word summary).  These are the three modes
        of ``BlastXML2TableGUIPanel`` (its fourth, "Pairwise", is a separate
        tool and not ported here).
    log : callable | None
        Optional ``log(message)`` callback for progress/invalid-record messages.
    hit_num : int
        Summary mode only: how many hit definitions are considered.  TBtools'
        panel uses the ``BlastXMLSummaryTable`` default of 20.

    Returns
    -------
    dict
        ``{"out_path": str, "mode": str, "rows": int, "status": "ok"}``.

    Raises
    ------
    ValueError
        For a missing/unsupported input file, an unrecognised mode, a
        non-BLAST XML document, or an XML document that lacks a field the
        selected mode requires.
    """
    if mode not in MODES:
        raise ValueError(
            "Unsupported mode '%s'; expected one of %s" % (mode, ", ".join(MODES))
        )
    xml_path = os.fspath(xml_path)
    out_path = os.fspath(out_path)

    if not os.path.exists(xml_path):
        raise ValueError("Input BLAST XML file does not exist: %s" % xml_path)
    if not os.path.isfile(xml_path):
        raise ValueError("Input BLAST XML path is not a file: %s" % xml_path)

    try:
        hit_num = int(hit_num)
    except (TypeError, ValueError):
        raise ValueError("hit_num must be an integer, got %r" % (hit_num,)) from None
    if hit_num < 0:
        raise ValueError("hit_num must not be negative, got %d" % hit_num)

    reader = _BlastXmlReader(xml_path)
    try:
        try:
            handle = open(out_path, "w", encoding="utf-8", newline="\n")
        except OSError as error:
            raise ValueError(
                "Cannot write output table '%s': %s" % (out_path, error)
            ) from error
        try:
            if mode == "blast":
                rows = _write_blast_table(reader, handle, log)
            elif mode == "tb":
                rows = _write_tb_table(reader, handle, log)
            else:
                rows = _write_summary_table(reader, handle, log, hit_num)
        finally:
            handle.close()
    finally:
        reader.close()

    _log(
        log,
        "[BlastXML] %s table written to %s (%d row%s)"
        % (mode, out_path, rows, "" if rows == 1 else "s"),
    )
    return {"out_path": out_path, "mode": mode, "rows": rows, "status": "ok"}

def _json_int(value, default=0):
    try:
        return int(str(value or "").strip())
    except (TypeError, ValueError):
        return default


def _json_float(value, default=0.0):
    try:
        return float(str(value or "").strip())
    except (TypeError, ValueError):
        return default


def xml_to_json(xml_path, out_path, log=None):
    """Convert a BLAST XML result to an NCBI-style JSON document.

    The XML is parsed locally; no additional BLAST run is needed.  The output
    follows the ``BlastOutput2``/``report`` structure used by ``outfmt 15``.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    try:
        root = ET.parse(xml_path).getroot()
    except ET.ParseError:
        with open(xml_path, "r", encoding="utf-8", errors="replace") as handle:
            text = handle.read().replace("& ", "&amp; ")
        root = ET.fromstring(text)

    report = {
        "program": root.findtext("BlastOutput_program") or "",
        "version": root.findtext("BlastOutput_version") or "",
        "reference": root.findtext("BlastOutput_reference") or "",
        "search_target": {
            "db": root.findtext("BlastOutput_db") or "",
        },
        "iterations": [],
    }
    for iteration in root.findall("./BlastOutput_iterations/Iteration"):
        hits = []
        for hit in iteration.findall("./Iteration_hits/Hit"):
            hsps = []
            for hsp in hit.findall("./Hit_hsps/Hsp"):
                qframe = _json_int(hsp.findtext("Hsp_query-frame"), 1)
                sframe = _json_int(hsp.findtext("Hsp_hit-frame"), 1)
                hsps.append({
                    "num": _json_int(hsp.findtext("Hsp_num")),
                    "bit_score": _json_float(hsp.findtext("Hsp_bit-score")),
                    "score": _json_int(hsp.findtext("Hsp_score")),
                    "evalue": _json_float(hsp.findtext("Hsp_evalue")),
                    "identity": _json_int(hsp.findtext("Hsp_identity")),
                    "positive": _json_int(hsp.findtext("Hsp_positive")),
                    "query_from": _json_int(hsp.findtext("Hsp_query-from")),
                    "query_to": _json_int(hsp.findtext("Hsp_query-to")),
                    "hit_from": _json_int(hsp.findtext("Hsp_hit-from")),
                    "hit_to": _json_int(hsp.findtext("Hsp_hit-to")),
                    "query_strand": "plus" if qframe >= 0 else "minus",
                    "hit_strand": "plus" if sframe >= 0 else "minus",
                    "align_len": _json_int(hsp.findtext("Hsp_align-len")),
                    "gaps": _json_int(hsp.findtext("Hsp_gaps")),
                    "query_seq": hsp.findtext("Hsp_qseq") or "",
                    "hit_seq": hsp.findtext("Hsp_hseq") or "",
                    "midline": hsp.findtext("Hsp_midline") or "",
                })
            hits.append({
                "num": _json_int(hit.findtext("Hit_num")),
                "id": hit.findtext("Hit_id") or "",
                "def": hit.findtext("Hit_def") or "",
                "accession": hit.findtext("Hit_accession") or "",
                "len": _json_int(hit.findtext("Hit_len")),
                "hsps": hsps,
            })
        report["iterations"].append({
            "num": _json_int(iteration.findtext("Iteration_iter-num")),
            "query_id": iteration.findtext("Iteration_query-ID") or "",
            "query_title": iteration.findtext("Iteration_query-def") or "",
            "query_len": _json_int(iteration.findtext("Iteration_query-len")),
            "hits": hits,
        })

    payload = {"BlastOutput2": [{"report": report}]}
    with open(out_path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    _log(log, "[BlastXML] JSON result written to %s" % out_path)
    return {"out_path": out_path, "mode": "json", "rows": len(report["iterations"]),
            "status": "ok"}


# ==================== GTK page controller ====================

import os  # noqa: E402

import gi  # noqa: E402

gi.require_version("Gtk", "4.0")  # noqa: E402
gi.require_version("Gdk", "4.0")  # noqa: E402
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import head_lines  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_MODE_SUFFIX = {"blast": "_blast.tsv", "tb": "_tb.tsv", "summary": "_summary.tsv"}


class BlastXmlToTableController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_xml_entry")
        self.input_btn = self.builder.get_object("input_xml_btn")
        self.output_entry = self.builder.get_object("output_table_entry")
        self.output_btn = self.builder.get_object("output_table_btn")
        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select BLAST XML File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Table",
        )
        self._auto_output = ""
        self.input_entry.connect("changed", self._on_input_changed)
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _default_output_path(self, in_path):
        return os.path.join(
            os.path.dirname(in_path) or ".",
            os.path.splitext(os.path.basename(in_path))[0]
            + _MODE_SUFFIX["blast"],
        )

    def _on_input_changed(self, _entry):
        in_path = self.input_entry.get_text().strip()
        if not in_path or not os.path.isfile(in_path):
            return
        default_output = self._default_output_path(in_path)
        current = self.output_entry.get_text().strip()
        if not current or current == self._auto_output:
            self.output_entry.set_text(default_output)
            self._auto_output = default_output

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
        if not in_path or not os.path.isfile(in_path):
            self._append_log(
                f"[BlastXmlTable] Error: BLAST XML file not found: "
                f"{in_path or '(not set)'}"
            )
            return
        out_path = self.output_entry.get_text().strip()
        if not out_path or os.path.isdir(out_path):
            out_path = self._default_output_path(in_path)

        self._append_log(
            f"[BlastXmlTable] Starting: {in_path} (Blast+ tabular) -> {out_path}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[BlastXmlTable] Error: {error}")
                self._set_result(f"# BLASTXML to Table\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[BlastXmlTable] Finished: {stats['rows']} row(s)."
            )
            self._append_log(f"[BlastXmlTable] Output: {stats['out_path']}")
            preview = ""
            preview = head_lines(stats["out_path"])
            self._set_result(
                "# BLASTXML to Table\n"
                f"Input: {in_path}\n"
                f"Format: BLAST tabular (outfmt 6)\n"
                f"Output: {stats['out_path']}\n"
                f"Rows: {stats['rows']}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: xml_to_table(
                in_path, out_path, mode="blast", log=self._append_log,
            ),
            done,
        )
