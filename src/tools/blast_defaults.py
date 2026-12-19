# blast_defaults.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Shared defaults and small helpers for the BLAST tool pages. Keeping the
# defaults here avoids drift between the individual tools and the widgets.

import math
import os
from decimal import Decimal, InvalidOperation

import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk  # noqa: E402

from gntools.tools.fasta_stats import detect_seq_type

DEFAULT_EVALUE = "1e-5"
DEFAULT_MAX_TARGET_SEQS = 500
DEFAULT_MAX_ALIGNMENTS = 250
DEFAULT_HITS_TEXT = str(DEFAULT_MAX_TARGET_SEQS)
DEFAULT_ALIGNMENTS_TEXT = str(DEFAULT_MAX_ALIGNMENTS)

def max_threads():
    """Return the BLAST thread count: all CPUs, capped at 16.

    BLAST+ scaling saturates around 8-16 threads, after which I/O and memory
    bandwidth become the bottleneck; more threads can even hurt performance.
    """
    try:
        available = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        available = os.cpu_count() or 1
    return max(1, min(16, available))


DEFAULT_RESULT_PREVIEW_LINES = 500


def head_lines(path, limit=DEFAULT_RESULT_PREVIEW_LINES):
    """Return the first ``limit`` lines of a result file for the Result tab."""
    try:
        shown = []
        truncated = False
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for index, line in enumerate(handle):
                if index >= limit:
                    truncated = True
                    break
                shown.append(line.rstrip("\n"))
    except OSError as error:
        return f"(could not read result file: {error})"
    if not shown:
        return "(output file is empty)"
    text = "\n".join(shown)
    if truncated:
        text += (f"\n… (first {limit} lines shown; open {path} "
                 "for the full result)")
    return text


BLAST_OUTPUT_FORMATS = ("Tabular", "XML", "JSON")
DEFAULT_OUTFMT = "Tabular"
_BLAST_OUTFMT_CODES = {"tabular": "6", "xml": "5", "json": "15",
                       "6": "6", "5": "5", "15": "15"}


def blast_outfmt(display):
    """Map a format label/id to BLAST+ ``-outfmt`` (Tabular, XML or JSON)."""
    key = str(display or DEFAULT_OUTFMT).strip().lower()
    if key in _BLAST_OUTFMT_CODES:
        return _BLAST_OUTFMT_CODES[key]
    if key.startswith("xml"):
        return "5"
    if key.startswith("json"):
        return "15"
    if key.startswith(("tab", "table")):
        return "6"
    return "6"

_SUPERSCRIPT = {
    "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴",
    "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹",
    "-": "⁻", "+": "⁺",
}
_SUPERSCRIPT_REVERSE = {pictogram: digit
                        for digit, pictogram in _SUPERSCRIPT.items()}

_EVALUE_PATTERN = None


def _supers_to_number(text):
    digits = "".join(_SUPERSCRIPT_REVERSE.get(char, char) for char in text)
    return int(digits)


def parse_evalue(text):
    """Parse a plain (``0.00001``, ``1e-5``) or pretty e-value.

    The pretty form written by :func:`format_evalue` is for example
    ``1 × 10⁻⁵``. Raises ``ValueError`` for unparsable or non-positive
    values.
    """
    import re
    global _EVALUE_PATTERN
    raw = (text or "").strip()
    if not raw:
        raise ValueError("empty e-value")
    if _EVALUE_PATTERN is None:
        _EVALUE_PATTERN = re.compile(
            r"^([+-]?\d+(?:\.\d+)?)\s*[x×]\s*10\s*"
            r"([⁺⁻]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+)$",
            re.IGNORECASE,
        )
    match = _EVALUE_PATTERN.match(raw)
    if match:
        mantissa = float(match.group(1))
        exponent = _supers_to_number(match.group(2))
        value = mantissa * (10.0 ** exponent)
    else:
        try:
            value = float(raw)
        except ValueError as error:
            raise ValueError(f"invalid e-value: {raw!r}") from error
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"invalid e-value: {raw!r}")
    return value


def format_plain_evalue(value):
    """Format a value as a plain decimal for editing (0.00001, not 1e-5)."""
    try:
        number = Decimal(str(value))
    except (InvalidOperation, ValueError):
        return str(value)
    if number == 0:
        return "0"
    text = format(number, "f")
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return text


def _superscript_int(value):
    return "".join(_SUPERSCRIPT.get(char, char) for char in str(value))


def format_evalue(value):
    """Format a positive e-value as scientific notation with superscripts."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not math.isfinite(number) or number <= 0:
        return "0"
    if number == 0:
        return "0"
    exponent = int(math.floor(math.log10(number)))
    mantissa = number / (10.0 ** exponent)
    # Floating point round-off can make 9.999999e-6 look like 10 × 10⁻⁶.
    if abs(mantissa) >= 10:
        mantissa /= 10.0
        exponent += 1
    mantissa_text = f"{mantissa:.6g}"
    if "." in mantissa_text:
        mantissa_text = mantissa_text.rstrip("0").rstrip(".")
    # Rounding for display can turn 9.999999 into "10"; normalise that.
    if mantissa_text.startswith("10"):
        exponent += 1
        mantissa_text = "1"
    if exponent == 0:
        return mantissa_text
    return f"{mantissa_text} × 10{_superscript_int(exponent)}"


def evalue_text(entry):
    """Return the numeric e-value from an attached entry as plain text."""
    text = entry.get_text().strip()
    try:
        value = parse_evalue(text)
    except ValueError:
        return text
    return format(value, ".10g")


def evalue_float(entry):
    return parse_evalue(entry.get_text())


def attach_evalue_entry(entry, default=DEFAULT_EVALUE):
    """Make an e-value entry show science notation unless it is being edited.

    While the entry has focus it shows a plain decimal so it is easy to type;
    leaving the field parses the value and shows e.g. ``1 × 10⁻⁵`` again.
    """
    if entry is None or getattr(entry, "_blast_evalue_attached", False):
        return entry
    entry._blast_evalue_attached = True
    try:
        entry._blast_evalue_value = parse_evalue(entry.get_text())
    except ValueError:
        entry._blast_evalue_value = parse_evalue(default)
    entry.set_text(format_evalue(entry._blast_evalue_value))

    def on_enter(_controller):
        try:
            value = parse_evalue(entry.get_text())
        except ValueError:
            value = entry._blast_evalue_value
        entry._blast_evalue_value = value
        entry.set_text(format_plain_evalue(value))
        entry.select_region(0, -1)
        entry.remove_css_class("error")

    def on_leave(_controller):
        try:
            value = parse_evalue(entry.get_text())
        except ValueError:
            entry.add_css_class("error")
            entry.set_text(format_evalue(entry._blast_evalue_value))
            return
        entry._blast_evalue_value = value
        entry.remove_css_class("error")
        entry.set_text(format_evalue(value))

    focus = Gtk.EventControllerFocus()
    focus.connect("enter", on_enter)
    focus.connect("leave", on_leave)
    entry.add_controller(focus)
    return entry


def set_evalue(entry, value=DEFAULT_EVALUE):
    attach_evalue_entry(entry)
    try:
        parsed = parse_evalue(str(value))
    except ValueError:
        parsed = parse_evalue(DEFAULT_EVALUE)
    entry._blast_evalue_value = parsed
    entry.set_text(format_evalue(parsed))
    return entry


def apply_blast_defaults(evalue_entry=None, hits_entry=None,
                         alignments_entry=None):
    """Apply the shared BLAST defaults to a page's option widgets."""
    if evalue_entry is not None:
        set_evalue(evalue_entry)
    if hits_entry is not None:
        hits_entry.set_text(DEFAULT_HITS_TEXT)
    if alignments_entry is not None:
        alignments_entry.set_text(DEFAULT_ALIGNMENTS_TEXT)


def detect_fasta_type(path, sample_limit=200_000):
    """Detect Protein/DNA/RNA/Mixed/Unknown from the first sequences in a FASTA."""
    if not path or not os.path.isfile(path):
        return "Unknown"
    types = set()
    seen = 0
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith(">"):
                    continue
                sequence = line.strip()
                if not sequence:
                    continue
                found = detect_seq_type(sequence)
                if found != "Unknown":
                    types.add(found)
                seen += len(sequence)
                if seen >= sample_limit:
                    break
    except OSError:
        return "Unknown"
    if not types:
        return "Unknown"
    if types <= {"DNA", "RNA"}:
        return types.pop() if len(types) == 1 else "Nucleic"
    if len(types) == 1:
        return types.pop()
    return "Mixed"


def blast_program_for_types(query_type, subject_type):
    """Return the TBtools-compatible BLAST program for two sequence types."""
    nucleic = {"DNA", "RNA", "Nucleic"}
    if query_type == "Protein" and subject_type == "Protein":
        return "blastp"
    if query_type in nucleic and subject_type in nucleic:
        return "blastn"
    if query_type == "Protein" and subject_type in nucleic:
        return "tblastn"
    if query_type in nucleic and subject_type == "Protein":
        return "blastx"
    return None
