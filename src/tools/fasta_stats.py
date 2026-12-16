import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser

_NUCLEIC = set("ACGTUNRYSWKMBDHV")
_PROTEIN_LETTERS = set("EFILPQZXJO")


def detect_seq_type(seq: str) -> str:
    letters = {c.upper() for c in seq if c.isalpha()}
    if not letters:
        return "Unknown"
    if "*" in seq or not letters.issubset(_NUCLEIC) or (letters & _PROTEIN_LETTERS):
        return "Protein"
    if "U" in letters and "T" not in letters:
        return "RNA"
    return "DNA"


def record_features(seq: str) -> dict:
    upper = seq.upper()
    length = len(seq)
    gc = upper.count("G") + upper.count("C")
    atgc = gc + upper.count("A") + upper.count("T") + upper.count("U")
    return {
        "Length": length,
        "GC_Count": gc,
        "ATGC_Count": atgc,
        "GC_Content": (gc / atgc * 100.0) if atgc else 0.0,
        "N_Counts": upper.count("N"),
        "LowCase_Counts": sum(1 for c in seq if c.islower()),
        "Seq_Type": detect_seq_type(seq),
    }


def iter_fasta_records(path=None, text=None):
    """Yield (record_id, sequence) from a FASTA file or pasted text.

    The record id is the first whitespace-delimited token after '>'.
    A raw sequence without any header is yielded as 'Query'.
    """
    if path is not None:
        lines = open(path, "r", encoding="utf-8", errors="ignore")
        close_lines = True
    else:
        lines = (text or "").splitlines()
        close_lines = False
    current_id = None
    chunks = []
    try:
        for raw in lines:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    yield current_id, "".join(chunks)
                header = line[1:].strip()
                tokens = header.split()
                current_id = tokens[0] if tokens else "Unnamed"
                chunks = []
            else:
                if current_id is None:
                    current_id = "Query"
                chunks.append("".join(line.split()))
        if current_id is not None:
            yield current_id, "".join(chunks)
    finally:
        if close_lines:
            lines.close()


def n50(lengths):
    if not lengths:
        return 0
    total = sum(lengths)
    if total <= 0:
        return 0
    running = 0
    half = total / 2.0
    for length in sorted(lengths, reverse=True):
        running += length
        if running >= half:
            return length
    return 0


def median_length(lengths):
    if not lengths:
        return 0.0
    ordered = sorted(lengths)
    n = len(ordered)
    mid = n // 2
    if n % 2:
        return float(ordered[mid])
    return (ordered[mid - 1] + ordered[mid]) / 2.0


def _fmt_number(value):
    if abs(value - round(value)) < 1e-9:
        return str(int(round(value)))
    return f"{value:.2f}"


class FastaStatsController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_notebook = builder.get_object("input_notebook")
        self.input_entry = builder.get_object("input_fasta_entry")
        self.input_btn = builder.get_object("input_fasta_btn")
        self.seq_textview = builder.get_object("seq_textview")
        self.output_entry = builder.get_object("output_stat_entry")
        self.output_btn = builder.get_object("output_stat_btn")
        self.keep_only_check = builder.get_object("keep_only_length_check")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._connect_signals()
        self._setup_dnd()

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
            title="Save Output Stat File",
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
            base = "fasta_stats"
            input_fa = self.input_entry.get_text().strip()
            if input_fa:
                base = os.path.splitext(os.path.basename(input_fa))[0] + ".stat"
            entry.set_text(os.path.join(path, base + ".tsv"))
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
        tab_index = self.input_notebook.get_current_page()
        input_path = None
        seq_text = None

        if tab_index == 0:
            input_path = self.input_entry.get_text().strip()
            if not input_path or not os.path.isfile(input_path):
                self._append_log(
                    f"Error: Input FASTA file not found: {input_path or '(not set)'}"
                )
                return
        else:
            buf = self.seq_textview.get_buffer()
            seq_text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
            if not seq_text.strip():
                self._append_log("Error: Seq Input is empty.")
                return

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            if input_path:
                base = os.path.splitext(os.path.basename(input_path))[0] + ".stat"
            else:
                base = "pasted_sequences.stat"
            output_path = os.path.join(output_path, base + ".tsv")
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        keep_only = self.keep_only_check.get_active()
        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[Stats] Starting: {input_path if input_path else 'Seq Input'}"
            + (f" -> {output_path}" if output_path else " (no output file)")
        )

        def run_task():
            out_handle = None
            try:
                if output_path:
                    out_handle = open(output_path, "w", encoding="utf-8")
                    if keep_only:
                        out_handle.write("SeqID\tLength\n")
                    else:
                        out_handle.write(
                            "SeqID\tLength\tGC_Content\tN_Counts\tSeq_Type\n"
                        )

                lengths = []
                count = 0
                total_len = total_n = total_low = total_gc = total_atgc = 0
                min_len = max_len = None
                min_id = max_id = None

                if input_path is not None:
                    records = iter_fasta_records(path=input_path)
                else:
                    records = iter_fasta_records(text=seq_text)

                for record_id, seq in records:
                    feat = record_features(seq)
                    count += 1
                    lengths.append(feat["Length"])
                    total_len += feat["Length"]
                    total_n += feat["N_Counts"]
                    total_low += feat["LowCase_Counts"]
                    total_gc += feat["GC_Count"]
                    total_atgc += feat["ATGC_Count"]
                    if min_len is None or feat["Length"] < min_len:
                        min_len, min_id = feat["Length"], record_id
                    if max_len is None or feat["Length"] > max_len:
                        max_len, max_id = feat["Length"], record_id
                    if out_handle is not None:
                        if keep_only:
                            out_handle.write(f"{record_id}\t{feat['Length']}\n")
                        else:
                            out_handle.write(
                                f"{record_id}\t{feat['Length']}\t"
                                f"{feat['GC_Content']:.2f}\t"
                                f"{feat['N_Counts']}\t{feat['Seq_Type']}\n"
                            )

                if count == 0:
                    return False, "[Stats] Error: No FASTA records found in input.", None

                mean_len = total_len / count
                med_len = median_length(lengths)
                total_gc_content = (total_gc / total_atgc * 100.0) if total_atgc else 0.0
                summary = (
                    f"Total_Len: {total_len}\n"
                    f"Total_Seq_Num: {count}\n"
                    f"Total_N_Counts: {total_n}\n"
                    f"Total_LowCase_Counts: {total_low}\n"
                    f"Total_GC_content (%): {total_gc_content:.2f}\n"
                    f"Minimum Len: {min_len}\n"
                    f"Maximum Len: {max_len}\n"
                    f"Mean Len: {mean_len:.2f}\n"
                    f"Median Len: {_fmt_number(med_len)}\n"
                    f"N50: {n50(lengths)}\n"
                    f"Min Length ID: {min_id}\n"
                    f"Max Length ID: {max_id}\n"
                )
                message = f"[Stats] Finished: {count} sequence(s), total length {total_len}."
                if output_path:
                    message += f"\n[Stats] Per-sequence stats written to: {output_path}"
                return True, message, summary
            except Exception as exc:
                return False, f"[Stats] Error: {exc}", None
            finally:
                if out_handle is not None:
                    out_handle.close()

        def on_task_done(success, message, summary):
            self._stop_pulse()
            btn.set_sensitive(True)
            self.progress_bar.set_fraction(0.0)
            self._append_log(message)
            if summary is not None:
                self._set_result(summary)

        def worker():
            success, message, summary = run_task()
            GLib.idle_add(on_task_done, success, message, summary)

        threading.Thread(target=worker, daemon=True).start()
