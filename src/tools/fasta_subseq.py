import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser

DEFAULT_REGION_TEXT = (
    "# Example Input\n"
    "# GeneID\tScaffoldId\tStartBp\tEndBp\n"
    "Gene1\tScaffold_1\t100000\t120000\n"
    "Gene2\tScaffold_1\t143251\t132412\n"
    "Gene3\tScaffold_5\t1254533\t1196524\n"
)

_COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "N": "N",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D",
}
_COMPLEMENT.update({k.lower(): v.lower() for k, v in list(_COMPLEMENT.items())})


def reverse_complement(seq: str) -> str:
    return "".join(_COMPLEMENT.get(base, base) for base in reversed(seq))


def parse_region_lines(text: str):
    """Parse 'GeneId<TAB>ScaffoldId<TAB>StartBp<TAB>EndBp' lines.

    Blank lines and lines starting with '#' are ignored. Whitespace-separated
    lines are accepted as a fallback for tab-separated lines.
    Returns (regions, errors), where regions are (gene_id, scaffold_id, start, end).
    """
    regions = []
    errors = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t") if "\t" in line else line.split()
        parts = [p.strip() for p in parts]
        if len(parts) < 4:
            errors.append(
                f"Line {lineno}: expected 4 tab-separated fields "
                f"(GeneId, ScaffoldId, StartBp, EndBp), got: {raw!r}"
            )
            continue
        gene_id, scaffold_id, start_s, end_s = parts[:4]
        if not gene_id or not scaffold_id:
            errors.append(f"Line {lineno}: GeneId and ScaffoldId must not be empty.")
            continue
        try:
            start = int(start_s)
            end = int(end_s)
        except ValueError:
            errors.append(
                f"Line {lineno}: StartBp and EndBp must be integers, "
                f"got {start_s!r}, {end_s!r}."
            )
            continue
        regions.append((gene_id, scaffold_id, start, end))
    return regions, errors


def read_fasta_records(fasta_path: str, wanted_ids):
    """Read FASTA records whose header ID (first token) is in wanted_ids.

    Only the requested sequences are kept in memory.
    """
    wanted = set(wanted_ids)
    records = {}
    current_id = None
    chunks = []
    with open(fasta_path, "r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if current_id is not None:
                    records[current_id] = "".join(chunks)
                header = line[1:].strip()
                tokens = header.split()
                record_id = tokens[0] if tokens else ""
                if record_id in wanted and record_id not in records:
                    current_id = record_id
                else:
                    current_id = None
                chunks = []
            elif current_id is not None and line:
                chunks.append(line)
        if current_id is not None:
            records[current_id] = "".join(chunks)
    return records


def extract_subsequence(sequence: str, start: int, end: int):
    """Extract a 1-based inclusive subsequence.

    Returns (subsequence, error). start > end means the region is taken on the
    reverse strand (reverse complement), matching TBtools Fasta Subseq.
    """
    if start < 1 or end < 1:
        return None, "StartBp and EndBp must be >= 1"
    lo, hi = (start, end) if start <= end else (end, start)
    if hi > len(sequence):
        return None, f"region {start}-{end} exceeds sequence length {len(sequence)}"
    sub = sequence[lo - 1:hi]
    if start > end:
        sub = reverse_complement(sub)
    return sub, None


def format_fasta_record(record_id: str, sequence: str, width: int = 60) -> str:
    lines = [f">{record_id}"]
    lines.extend(sequence[i:i + width] for i in range(0, len(sequence), width))
    return "\n".join(lines) + "\n"


class FastaSubseqController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_entry = builder.get_object("input_fasta_entry")
        self.output_entry = builder.get_object("output_fasta_entry")
        self.input_btn = builder.get_object("input_fasta_btn")
        self.output_btn = builder.get_object("output_fasta_btn")

        self.region_textview = builder.get_object("region_textview")

        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._init_defaults()
        self._connect_signals()
        self._setup_dnd()

    def _init_defaults(self):
        self.region_textview.get_buffer().set_text(DEFAULT_REGION_TEXT)

    def _connect_signals(self):
        bind_file_chooser(
            self.input_btn,
            self.input_entry,
            self.window,
            mode="open",
            title="Select Input Fasta File",
        )
        bind_file_chooser(
            self.output_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Output Fasta File",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.input_entry, is_output=False)
        self._attach_drop_target(self.output_entry, is_output=True)

    def _attach_drop_target(self, entry, is_output: bool):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_entry_drop, entry, is_output)
        entry.add_controller(target)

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
            if not is_output:
                return False
            # Dropping an output directory: derive the output file name.
            base = "subseq"
            input_fa = self.input_entry.get_text().strip()
            if input_fa:
                base = os.path.splitext(os.path.basename(input_fa))[0] + "_subseq"
            entry.set_text(os.path.join(path, base + ".fasta"))
        else:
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
            if self.result_textview is not None:
                self.result_textview.get_buffer().set_text(text)
        GLib.idle_add(update)

    def _set_progress(self, fraction):
        def update():
            self.progress_bar.set_fraction(fraction)
        GLib.idle_add(update)

    # ---------- Run ----------
    def _on_run_clicked(self, btn):
        input_fa = self.input_entry.get_text().strip()
        output_fa = self.output_entry.get_text().strip()
        buf = self.region_textview.get_buffer()
        raw = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)

        if not input_fa or not os.path.isfile(input_fa):
            self._append_log(
                f"Error: Input FASTA file not found: {input_fa or '(not set)'}"
            )
            return
        if not output_fa:
            self._append_log("Error: Output FASTA file is not set.")
            return
        if os.path.abspath(input_fa) == os.path.abspath(output_fa):
            self._append_log("Error: Output file must be different from the input file.")
            return
        out_dir = os.path.dirname(os.path.abspath(output_fa))
        if not os.path.isdir(out_dir):
            self._append_log(f"Error: Output directory does not exist: {out_dir}")
            return

        regions, parse_errors = parse_region_lines(raw)
        for err in parse_errors:
            self._append_log(f"[Subseq] {err}")
        if not regions:
            self._append_log(
                "Error: No valid region lines found. Expected: "
                "GeneId<TAB>ScaffoldId<TAB>StartBp<TAB>EndBp"
            )
            return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._append_log(
            f"[Subseq] Starting extraction: {len(regions)} region(s) "
            f"from {input_fa} -> {output_fa}"
        )

        def run_task():
            try:
                needed = {scaffold for _, scaffold, _, _ in regions}
                self._append_log(
                    f"[Subseq] Reading FASTA records for {len(needed)} scaffold(s)..."
                )
                records = read_fasta_records(input_fa, needed)
                for scaffold in sorted(needed - set(records)):
                    self._append_log(
                        f"[Subseq] Warning: Scaffold not found in input FASTA: {scaffold}"
                    )

                extracted = []
                error_count = 0
                total_bases = 0
                preview_parts = []
                preview_len = 0
                total = len(regions)

                for i, (gene_id, scaffold, start, end) in enumerate(regions, 1):
                    seq = records.get(scaffold)
                    if seq is None:
                        self._append_log(
                            f"[Subseq] Skip {gene_id}: scaffold '{scaffold}' not found."
                        )
                        error_count += 1
                    else:
                        sub, err = extract_subsequence(seq, start, end)
                        if err is not None:
                            self._append_log(
                                f"[Subseq] Skip {gene_id} ({scaffold}:{start}-{end}): {err}"
                            )
                            error_count += 1
                        else:
                            extracted.append((gene_id, sub))
                            total_bases += len(sub)
                            self._append_log(
                                f"[Subseq] {gene_id} <- {scaffold}:{start}-{end} ({len(sub)} bp)"
                            )
                            if preview_len < 20000:
                                text = format_fasta_record(gene_id, sub)
                                piece = text[: 20000 - preview_len]
                                preview_parts.append(piece)
                                preview_len += len(piece)
                    self._set_progress(i / total)

                with open(output_fa, "w", encoding="utf-8") as out_handle:
                    for gene_id, sub in extracted:
                        out_handle.write(format_fasta_record(gene_id, sub))

                summary = (
                    f"[Subseq] Finished: {len(extracted)} sequence(s) written, "
                    f"{error_count} skipped, {total_bases} bases total."
                )
                result = (
                    "Extraction finished.\n"
                    f"Regions in input: {total}\n"
                    f"Sequences written: {len(extracted)}\n"
                    f"Skipped/errors: {error_count + len(parse_errors)}\n"
                    f"Total bases: {total_bases}\n"
                    f"Output: {output_fa}\n"
                )
                if preview_parts:
                    result += "\n--- Preview of output FASTA (first 20000 characters) ---\n"
                    result += "".join(preview_parts)
                    if preview_len >= 20000:
                        result += "\n... (preview truncated)\n"
                return True, summary, result
            except Exception as exc:
                return False, f"[Subseq] Error: {exc}", None

        def on_task_done(success, message, result):
            btn.set_sensitive(True)
            self.progress_bar.set_fraction(0.0)
            self._append_log(message)
            if result is not None:
                self._set_result(result)

        def worker():
            success, message, result = run_task()
            GLib.idle_add(on_task_done, success, message, result)

        threading.Thread(target=worker, daemon=True).start()
