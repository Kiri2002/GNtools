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
import signal
import subprocess
import threading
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


class BlastCancelled(RuntimeError):
    """Raised when the user presses Stop on a local BLAST page."""


class BlastCancelToken:
    def __init__(self):
        self._event = threading.Event()
        self._processes = []
        self._lock = threading.Lock()

    @property
    def cancelled(self):
        return self._event.is_set()

    def cancel(self):
        self._event.set()
        with self._lock:
            processes = list(self._processes)
        for process in processes:
            try:
                if os.name == "posix":
                    os.killpg(os.getpgid(process.pid), signal.SIGTERM)
                else:
                    process.terminate()
            except (ProcessLookupError, OSError):
                try:
                    process.terminate()
                except OSError:
                    pass

    def check(self):
        if self.cancelled:
            raise BlastCancelled("Stopped by user.")

    def register(self, process):
        with self._lock:
            self._processes.append(process)
        if self.cancelled:
            self.cancel()

    def unregister(self, process):
        with self._lock:
            if process in self._processes:
                self._processes.remove(process)


_thread_state = threading.local()


def current_cancel_token():
    return getattr(_thread_state, "token", None)


def _set_thread_token(token):
    _thread_state.token = token


def _clear_thread_token():
    _thread_state.token = None


def run_process(argv, **kwargs):
    """subprocess.run-compatible runner that can be stopped from the UI."""
    token = current_cancel_token()
    if token is not None:
        token.check()
    timeout = kwargs.pop("timeout", None)
    check = kwargs.pop("check", False)
    if kwargs.pop("capture_output", False):
        kwargs.setdefault("stdout", subprocess.PIPE)
        kwargs.setdefault("stderr", subprocess.PIPE)
    if os.name == "posix":
        kwargs.setdefault("start_new_session", True)
    process = subprocess.Popen(argv, **kwargs)
    if token is not None:
        token.register(process)
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        if os.name == "posix":
            try:
                os.killpg(os.getpgid(process.pid), signal.SIGTERM)
            except OSError:
                pass
        process.communicate()
        raise
    finally:
        if token is not None:
            token.unregister(process)
    if token is not None and token.cancelled:
        raise BlastCancelled("Stopped by user.")
    completed = subprocess.CompletedProcess(argv, process.returncode,
                                            stdout, stderr)
    if check and completed.returncode:
        raise subprocess.CalledProcessError(
            completed.returncode, argv, completed.stdout, completed.stderr
        )
    return completed


def run_cancellable(controller, work, on_done):
    """Run `work` with Stop-button support on a GxfPageController page."""
    token = BlastCancelToken()
    stop_btn = getattr(controller, "blast_stop_button", None)
    if stop_btn is None:
        try:
            stop_btn = controller.builder.get_object("stop_button")
        except (AttributeError, TypeError):
            stop_btn = None
        controller.blast_stop_button = stop_btn
        if stop_btn is not None:
            stop_btn.connect(
                "clicked",
                lambda _button: (
                    controller._blast_cancel_token.cancel()
                    if getattr(controller, "_blast_cancel_token", None)
                    is not None else None
                ),
            )
    controller._blast_cancel_token = token
    if stop_btn is not None:
        stop_btn.set_sensitive(True)

    def worker():
        _set_thread_token(token)
        try:
            return work()
        finally:
            _clear_thread_token()

    def finished(result, error):
        controller._blast_cancel_token = None
        if stop_btn is not None:
            stop_btn.set_sensitive(False)
        if token.cancelled:
            on_done(None, "Stopped by user.")
        else:
            on_done(result, error)

    controller.run_in_background(worker, finished)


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


def _combine_types(types):
    types = {found for found in types if found != "Unknown"}
    if not types:
        return "Unknown"
    if types <= {"DNA", "RNA"}:
        return types.pop() if len(types) == 1 else "Nucleic"
    if len(types) == 1:
        return types.pop()
    return "Mixed"


def detect_fasta_type(path, sample_limit=200_000):
    """Detect Protein/DNA/RNA/Mixed/Unknown from the first FASTA records.

    Each record is classified as a whole.  Classifying individual wrapped
    lines would misread short protein lines that happen to contain only
    IUPAC nucleotide letters (e.g. a final ``KN`` line) as DNA.
    """
    if not path or not os.path.isfile(path):
        return "Unknown"
    types = set()
    seen = 0
    chunks = []

    def classify():
        nonlocal seen
        sequence = "".join(chunks)
        if sequence:
            found = detect_seq_type(sequence)
            if found != "Unknown":
                types.add(found)
            seen += len(sequence)
        chunks.clear()

    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith(">"):
                    classify()
                    if seen >= sample_limit:
                        break
                    continue
                sequence = line.strip()
                if sequence:
                    chunks.append(sequence)
        if seen < sample_limit:
            classify()
    except OSError:
        return "Unknown"
    return _combine_types(types)


def _fastq_is_fastq(first_line):
    return first_line.startswith("@")


def detect_sequence_text_type(text, sample_limit=200_000):
    """Detect the type of FASTA, raw sequence or FastQ text."""
    stripped = (text or "").lstrip()
    if not stripped:
        return "Unknown"
    lines = stripped.splitlines()
    first = lines[0].strip()
    types = set()
    seen = 0
    if _fastq_is_fastq(first):
        index = 0
        while index + 1 < len(lines):
            header = lines[index].strip()
            if not header.startswith("@"):
                break
            sequence = lines[index + 1].strip()
            if sequence:
                found = detect_seq_type(sequence)
                if found != "Unknown":
                    types.add(found)
                seen += len(sequence)
            index += 4
            if seen >= sample_limit:
                break
        return _combine_types(types)
    chunks = []

    def classify():
        nonlocal seen
        sequence = "".join(chunks)
        if sequence:
            found = detect_seq_type(sequence)
            if found != "Unknown":
                types.add(found)
            seen += len(sequence)
        chunks.clear()

    for line in lines:
        if line.startswith(">"):
            classify()
            if seen >= sample_limit:
                break
            continue
        sequence = line.strip()
        if sequence:
            chunks.append(sequence)
    if seen < sample_limit:
        classify()
    return _combine_types(types)


def sequence_file_format(path):
    """Return ``"FastQ"``, ``"FASTA"`` or ``"Unknown"`` for a sequence file."""
    if not path or not os.path.isfile(path):
        return "Unknown"
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                stripped = line.strip()
                if not stripped:
                    continue
                if stripped.startswith("@"):
                    return "FastQ"
                if stripped.startswith(">"):
                    return "FASTA"
                return "FASTA"
    except OSError:
        return "Unknown"
    return "Unknown"


def detect_sequence_file_type(path, sample_limit=200_000):
    """Detect a sequence file as FASTA or FastQ and return its sequence type."""
    if not path or not os.path.isfile(path):
        return "Unknown"
    try:
        with open(path, "r", encoding="utf-8", errors="ignore") as handle:
            first = ""
            for line in handle:
                first = line.strip()
                if first:
                    break
        if first.startswith("@"):
            types = set()
            seen = 0
            with open(path, "r", encoding="utf-8", errors="ignore") as handle:
                while True:
                    header = handle.readline()
                    if not header:
                        break
                    if not header.startswith("@"):
                        # Not a simple four-line FastQ; fall back to text scan.
                        return detect_sequence_text_type(
                            header + handle.read(sample_limit)
                        )
                    sequence = handle.readline().strip()
                    handle.readline()
                    handle.readline()
                    if sequence:
                        found = detect_seq_type(sequence)
                        if found != "Unknown":
                            types.add(found)
                        seen += len(sequence)
                    if seen >= sample_limit:
                        break
            return _combine_types(types)
        return detect_fasta_type(path, sample_limit)
    except OSError:
        return "Unknown"


def fastq_to_fasta(fastq_path, fasta_path):
    """Convert a simple four-line FASTQ file to two-line FASTA."""
    with open(fastq_path, "r", encoding="utf-8", errors="ignore") as reader, \
            open(fasta_path, "w", encoding="utf-8", newline="") as writer:
        while True:
            header = reader.readline()
            if not header:
                break
            sequence = reader.readline()
            reader.readline()
            reader.readline()
            header = header.rstrip("\r\n")
            if header.startswith("@"):
                header = ">" + header[1:]
            elif not header.startswith(">"):
                header = ">" + header
            writer.write(header + "\n")
            writer.write(sequence.rstrip("\r\n") + "\n")


def fasta_from_text(text, default_id):
    """Return FASTA text, wrapping a bare sequence with a default header."""
    stripped = (text or "").strip()
    if not stripped:
        return ""
    if any(line.startswith(">") for line in stripped.splitlines()):
        return stripped + "\n"
    return f">{default_id}\n{stripped}\n"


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
