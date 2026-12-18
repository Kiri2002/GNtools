import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.fasta_id_utils import iter_fasta_headers, split_header
from gntools.tools.orf_utils import normalize_sequence, reverse_complement
from gntools.tools.widgets import bind_file_chooser

_IUPAC = set("ACGTNRYSWKMBDHV")
_COMPLEMENT_TABLE = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")


def _clean_primer_sequence(sequence):
    return re.sub(r"\s+", "", sequence or "").upper().replace("U", "T")


def complement_sequence(sequence):
    return normalize_sequence(sequence).translate(_COMPLEMENT_TABLE)


def parse_primer_pairs(text):
    """Parse primer info.

    Supports either:

    - two lines per primer pair: ``primer_ID<TAB>sequence``, or
    - FASTA records paired consecutively (first = forward, second = reverse).

    Returns ``(pairs, errors)``.
    """
    pairs = []
    errors = []
    raw_lines = (text or "").splitlines()
    lines = [line for line in raw_lines if not line.strip().startswith("#")]
    if not any(line.strip().startswith(">") for line in lines):
        entries = []
        for line_number, raw in enumerate(raw_lines, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if "\t" in line:
                parts = line.split("\t", 1)
            else:
                parts = line.split(None, 1)
            if len(parts) < 2:
                errors.append(
                    f"Line {line_number}: expected primer_ID<TAB>sequence, got {raw!r}."
                )
                continue
            primer_id = parts[0].strip()
            sequence = _clean_primer_sequence(parts[1])
            if not primer_id:
                errors.append(f"Line {line_number}: missing primer ID.")
                continue
            if not sequence:
                errors.append(f"Line {line_number}: missing primer sequence.")
                continue
            if any(base not in _IUPAC for base in sequence):
                errors.append(
                    f"Line {line_number}: primer sequence contains invalid characters: {parts[1]!r}."
                )
                continue
            entries.append((line_number, primer_id, sequence))
    else:
        records = list(iter_fasta_headers(text="\n".join(lines)))
        entries = []
        for index, (header, raw_sequence) in enumerate(records, start=1):
            sequence = _clean_primer_sequence(raw_sequence)
            primer_id = split_header(header)[0]
            if not sequence:
                errors.append(f"Primer record {index} ({primer_id}): missing sequence.")
                continue
            if any(base not in _IUPAC for base in sequence):
                errors.append(
                    f"Primer record {index} ({primer_id}): primer sequence contains invalid characters."
                )
                continue
            entries.append((index, primer_id, sequence))

    if errors:
        return pairs, errors
    if not entries:
        return pairs, ["No primer records found."]
    if len(entries) % 2:
        return pairs, [
            "Primer input must contain an even number of primers (two lines per pair)."
        ]
    for index in range(0, len(entries), 2):
        _, f_id, f_seq = entries[index]
        _, r_id, r_seq = entries[index + 1]
        pairs.append(
            {
                "index": index // 2 + 1,
                "f_id": f_id,
                "f_seq": f_seq,
                "r_id": r_id,
                "r_seq": r_seq,
            }
        )
    return pairs, errors


def _mismatch_count(subject, primer, start, limit):
    mismatches = 0
    for offset, base in enumerate(primer):
        if base != subject[start + offset]:
            mismatches += 1
            if mismatches > limit:
                break
    return mismatches


def find_sites(subject, primer, max_mismatch):
    """Find all primer binding positions on one strand.

    Returns a list of (start, mismatches) sorted by start. Matching is
    substitution-only (Hamming distance); overlapping sites are returned.
    """
    subject = normalize_sequence(subject)
    primer = normalize_sequence(primer)
    if not primer or len(primer) > len(subject):
        return []
    primer_length = len(primer)
    last_start = len(subject) - primer_length
    if max_mismatch <= 0:
        sites = []
        position = subject.find(primer)
        while position != -1:
            sites.append((position, 0))
            position = subject.find(primer, position + 1)
        return sites
    if max_mismatch >= primer_length:
        return [
            (position, _mismatch_count(subject, primer, position, primer_length))
            for position in range(last_start + 1)
        ]

    # Pigeonhole filter: split the primer into k+1 chunks; with at most k
    # mismatches at least one chunk must match exactly.
    chunk_count = max_mismatch + 1
    chunks = []
    for chunk_index in range(chunk_count):
        start = (chunk_index * primer_length) // chunk_count
        end = ((chunk_index + 1) * primer_length) // chunk_count
        if end > start:
            chunks.append((start, primer[start:end]))

    seen = set()
    sites = []
    for chunk_start, chunk in chunks:
        search_position = 0
        while True:
            occurrence = subject.find(chunk, search_position)
            if occurrence == -1:
                break
            candidate = occurrence - chunk_start
            if 0 <= candidate <= last_start and candidate not in seen:
                seen.add(candidate)
                mismatches = _mismatch_count(
                    subject, primer, candidate, max_mismatch
                )
                if mismatches <= max_mismatch:
                    sites.append((candidate, mismatches))
            search_position = occurrence + 1
    sites.sort()
    return sites


def find_amplicons(pair, subject_id, subject, max_mismatch):
    """Find plus-strand PCR products for one primer pair on one subject.

    Forward primer sites and reverse-complement reverse-primer sites are
    collected on the subject's given orientation. Every non-overlapping
    forward/reverse combination with the forward site upstream is reported.
    """
    subject = normalize_sequence(subject)
    f_sites = find_sites(subject, pair["f_seq"], max_mismatch)
    r_target = reverse_complement(pair["r_seq"])
    r_sites = find_sites(subject, r_target, max_mismatch)
    if not f_sites or not r_sites:
        return []
    f_length = len(pair["f_seq"])
    r_length = len(pair["r_seq"])
    products = []
    for f_start, f_mismatches in f_sites:
        f_end = f_start + f_length
        for r_start, r_mismatches in r_sites:
            if r_start < f_end:
                continue
            interior = r_start - f_end
            products.append(
                {
                    "subject_id": subject_id,
                    "start": f_start,
                    "end": r_start + r_length,
                    "interior": interior,
                    "left": subject[f_start:f_end],
                    "right": subject[r_start:r_start + r_length],
                    "f_mismatches": f_mismatches,
                    "r_mismatches": r_mismatches,
                }
            )
    products.sort(key=lambda product: (product["start"], product["end"]))
    return products


def format_product(pair, product):
    left = product["left"]
    right = product["right"]
    start = product["start"]
    end = product["end"]
    interior = product["interior"]
    subject_id = product["subject_id"]
    f_line = (
        f"{pair['f_id']}\t{subject_id}\t+\t{start}--{left}-->>>>>>>--"
        f"{interior}-->>>>>>>--{right}--{end}"
    )
    r_line = (
        f"{pair['r_id']}\t{subject_id}\t+\t{start}--{complement_sequence(left)}--"
        f"<<<<<<<--{interior}--<<<<<<<--{complement_sequence(right)}--{end}"
    )
    return f_line + "\n" + r_line + "\n" + "=" * 80 + "\n"


class PrimerCheckController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.primer_textview = builder.get_object("primer_textview")
        self.primer_load_btn = builder.get_object("primer_load_btn")
        self.subject_entry = builder.get_object("subject_entry")
        self.subject_browse_btn = builder.get_object("subject_browse_btn")
        self.max_mismatch_entry = builder.get_object("max_mismatch_entry")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._init_defaults()
        self._connect_signals()
        self._setup_dnd()

    def _init_defaults(self):
        default_text = """# Two lines per primer pair: primer_ID<TAB>sequence
# primer_1_F\tTCAAGCCGGGATTAGGAGCC
# primer_1_R\tATGGCATTGATGCTTTAGA
"""
        self.primer_textview.get_buffer().set_text(default_text)

    def _connect_signals(self):
        self.primer_load_btn.connect("clicked", self._on_load_primer_file_clicked)
        bind_file_chooser(
            self.subject_browse_btn,
            self.subject_entry,
            self.window,
            mode="open",
            title="Select Subject Sequences FASTA File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Primer file loading ----------
    def _on_load_primer_file_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select Primer Info File")
        dialog.open(self.window, None, self._on_primer_file_opened)

    def _on_primer_file_opened(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except GLib.Error:
            return
        if file and file.get_path():
            self._load_primer_file(file.get_path())

    def _load_primer_file(self, path):
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
        except Exception as exc:
            self._append_log(f"[PrimerCheck] Error reading primer file '{path}': {exc}")
            return
        self.primer_textview.get_buffer().set_text(content)
        self._append_log(f"[PrimerCheck] Loaded primer info from: {path}")

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_primer_drop)
        self.primer_textview.add_controller(target)
        self._attach_drop_target(self.subject_entry, is_output=False)

    def _attach_drop_target(self, entry, is_output: bool):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_entry_drop, entry, is_output)
        entry.add_controller(target)

    def _on_primer_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path or not os.path.isfile(path):
            return False
        self._load_primer_file(path)
        return True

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
            return False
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
        self._stop_pulse()
        self._pulse_id = GLib.timeout_add(100, self._pulse_progress)

    def _pulse_progress(self):
        self.progress_bar.pulse()
        return True

    def _stop_pulse(self):
        if self._pulse_id is not None:
            GLib.source_remove(self._pulse_id)
            self._pulse_id = None

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        primer_buffer = self.primer_textview.get_buffer()
        primer_text = primer_buffer.get_text(
            primer_buffer.get_start_iter(), primer_buffer.get_end_iter(), True
        )
        pairs, errors = parse_primer_pairs(primer_text)
        if errors:
            for error in errors:
                self._append_log(f"[PrimerCheck] Error: {error}")
            return
        if not pairs:
            self._append_log("[PrimerCheck] Error: No primer pairs found.")
            return

        subject_path = self.subject_entry.get_text().strip()
        if not subject_path or not os.path.isfile(subject_path):
            self._append_log(
                f"[PrimerCheck] Error: Subject FASTA file not found: {subject_path or '(not set)'}"
            )
            return

        raw_max = self.max_mismatch_entry.get_text().strip()
        try:
            max_mismatch = int(raw_max)
            if max_mismatch < 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"[PrimerCheck] Error: Max Mismatch in Each Primer must be a non-negative integer, got {raw_max!r}."
            )
            return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[PrimerCheck] Starting: {len(pairs)} primer pair(s), subject file={subject_path}, "
            f"max mismatch={max_mismatch}"
        )

        def run_task():
            try:
                subjects = []
                for header, raw_sequence in iter_fasta_headers(path=subject_path):
                    sequence = re.sub(
                        r"[^A-Za-z]", "", normalize_sequence(raw_sequence)
                    )
                    if sequence:
                        subjects.append((split_header(header)[0], sequence))
                if not subjects:
                    return False, "[PrimerCheck] Error: No subject sequences found in input.", None

                display_limit = 1_000_000
                result_parts = []
                shown = 0
                truncated = False
                total_products = 0
                hit_pairs = 0
                pair_summaries = []

                for pair in pairs:
                    pair_products = 0
                    for subject_id, sequence in subjects:
                        products = find_amplicons(
                            pair, subject_id, sequence, max_mismatch
                        )
                        pair_products += len(products)
                        total_products += len(products)
                        for product in products:
                            text = format_product(pair, product)
                            if shown < display_limit:
                                take = text[: display_limit - shown]
                                if len(take) < len(text):
                                    truncated = True
                                result_parts.append(take)
                                shown += len(take)
                            else:
                                truncated = True
                            if product["f_mismatches"] or product["r_mismatches"]:
                                self._append_log(
                                    f"[PrimerCheck] Mismatch hits: {pair['f_id']}/{pair['r_id']} "
                                    f"on {subject_id} [{product['start']},{product['end']}): "
                                    f"F={product['f_mismatches']}, R={product['r_mismatches']}"
                                )
                    if pair_products:
                        hit_pairs += 1
                    pair_summaries.append((pair, pair_products))
                    self._append_log(
                        f"[PrimerCheck] {pair['f_id']}/{pair['r_id']}: {pair_products} product(s)."
                    )

                if total_products == 0:
                    result_text = "Sorry, no result found for all primers."
                    message = "[PrimerCheck] No result found for all primers."
                else:
                    result_text = "".join(result_parts)
                    if truncated:
                        result_text += (
                            "\n# ... Result truncated at 1,000,000 characters. ...\n"
                        )
                    message = (
                        f"[PrimerCheck] Finished: {total_products} product(s) from "
                        f"{hit_pairs} of {len(pairs)} primer pair(s)."
                    )
                return True, message, result_text
            except Exception as exc:
                return False, f"[PrimerCheck] Error: {exc}", None

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            btn.set_sensitive(True)
            self.progress_bar.set_fraction(0.0)
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)

        def worker():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=worker, daemon=True).start()
