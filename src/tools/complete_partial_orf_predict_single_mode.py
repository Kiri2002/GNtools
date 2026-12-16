import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.fasta_id_utils import iter_fasta_headers
from gntools.tools.orf_utils import find_orfs, normalize_sequence, wrap_sequence


def _orf_block(orf):
    info = orf.get("info", "")
    return (
        "#ORF info\n"
        f"ORF{{start={orf['start']}, end={orf['end']}, frame={orf['frame']}, "
        f"length={orf['length']}, info={info}, pep={orf['pep']}}}\n"
        ">nt\n"
        f"{wrap_sequence(orf['nt'])}\n"
        ">aa\n"
        f"{wrap_sequence(orf['pep'])}\n"
    )


class CompletePartialOrfPredictSingleModeController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_textview = builder.get_object("input_textview")
        self.start_codon_check = builder.get_object("start_codon_check")
        self.stop_codon_check = builder.get_object("stop_codon_check")
        self.min_pep_entry = builder.get_object("min_pep_entry")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._setup_dnd()
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_input_drop)
        self.input_textview.add_controller(target)

    def _on_input_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path or not os.path.isfile(path):
            return False
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
        except Exception as exc:
            self._append_log(f"[ORFSingle] Error reading dropped file '{path}': {exc}")
            return False
        self.input_textview.get_buffer().set_text(content)
        self._append_log(f"[ORFSingle] Loaded sequence from: {path}")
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
        buffer = self.input_textview.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), True)
        if not text.strip():
            self._append_log("[ORFSingle] Error: Input sequence is empty.")
            return
        records = list(iter_fasta_headers(text=text))
        if not records:
            self._append_log("[ORFSingle] Error: No sequence found.")
            return
        header, sequence = records[0]
        sequence = re.sub(r"[^A-Za-z]", "", normalize_sequence(sequence))
        if not sequence:
            self._append_log("[ORFSingle] Error: Input sequence contains no nucleotide letters.")
            return
        if len(records) > 1:
            self._append_log(
                f"[ORFSingle] Warning: {len(records)} FASTA records found; Single Mode uses only the first record."
            )

        raw_min = self.min_pep_entry.get_text().strip()
        try:
            min_pep = int(raw_min)
            if min_pep <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"[ORFSingle] Error: Min Pep Len must be a positive integer, got {raw_min!r}."
            )
            return
        require_start = self.start_codon_check.get_active()
        require_stop = self.stop_codon_check.get_active()

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[ORFSingle] Starting: {header} ({len(sequence)} nt), "
            f"startCodon={require_start}, stopCodon={require_stop}, min_pep_len={min_pep}"
        )

        def run_task():
            try:
                orfs = find_orfs(
                    sequence,
                    require_start=require_start,
                    require_stop=require_stop,
                    min_pep_len=min_pep,
                    include_reverse=True,
                )
                summary = (
                    f"# Sequence: {header} ({len(sequence)} bp); "
                    f"startCodon={require_start}; stopCodon={require_stop}; "
                    f"min_pep_len={min_pep}; ORFs={len(orfs)}\n"
                )
                if orfs:
                    body = "\n".join(_orf_block(orf) for orf in orfs)
                else:
                    body = "No ORF found with the selected parameters.\n"
                result_text = summary + ("\n" + body if orfs else body)
                if len(result_text) > 1_000_000:
                    result_text = (
                        result_text[:1_000_000]
                        + "\n# ... Text Output truncated at 1,000,000 characters. ...\n"
                    )
                message = (
                    f"[ORFSingle] Finished: {len(orfs)} ORF(s) found in {header}."
                )
                return True, message, result_text
            except Exception as exc:
                return False, f"[ORFSingle] Error: {exc}", None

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
