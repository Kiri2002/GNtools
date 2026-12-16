import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.fasta_id_utils import format_fasta_record, iter_fasta_headers
from gntools.tools.orf_utils import normalize_sequence, translate_sequence
from gntools.tools.widgets import bind_file_chooser


class BatchTranslateCdsToProteinController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.output_entry = builder.get_object("output_entry")
        self.output_browse_btn = builder.get_object("output_browse_btn")
        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._connect_signals()
        self._setup_dnd()

    def _connect_signals(self):
        bind_file_chooser(
            self.input_browse_btn,
            self.input_entry,
            self.window,
            mode="open",
            title="Select Input CDS Fasta File",
        )
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Protein Fasta File",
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
            base = "cds_protein.fasta"
            input_file = self.input_entry.get_text().strip()
            if input_file:
                base = os.path.splitext(os.path.basename(input_file))[0] + "_protein.fasta"
            entry.set_text(os.path.join(path, base))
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
        input_path = self.input_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            self._append_log(
                f"[TranslateCDS] Error: Input FASTA file not found: {input_path or '(not set)'}"
            )
            return

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            base = os.path.splitext(os.path.basename(input_path))[0] + "_protein.fasta"
            output_path = os.path.join(output_path, base)
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(
                    f"[TranslateCDS] Error: Output directory does not exist: {out_dir}"
                )
                return
            if os.path.realpath(output_path) == os.path.realpath(input_path):
                self._append_log(
                    "[TranslateCDS] Error: Output file must not overwrite the input file."
                )
                return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[TranslateCDS] Starting: {input_path}"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )

        def run_task():
            out_handle = None
            try:
                if output_path:
                    out_handle = open(output_path, "w", encoding="utf-8")
                display_limit = 1_000_000
                pieces = []
                shown = 0
                truncated = False
                seq_count = 0
                partial_sequences = 0

                for header, raw_sequence in iter_fasta_headers(path=input_path):
                    seq_count += 1
                    sequence = re.sub(
                        r"[^A-Za-z]", "", normalize_sequence(raw_sequence)
                    )
                    if len(sequence) % 3:
                        partial_sequences += 1
                    protein = translate_sequence(sequence)
                    text = format_fasta_record(header or "Query", protein)
                    if out_handle is not None:
                        out_handle.write(text)
                    if shown < display_limit:
                        take = text[: display_limit - shown]
                        if len(take) < len(text):
                            truncated = True
                        pieces.append(take)
                        shown += len(take)
                    else:
                        truncated = True

                if seq_count == 0:
                    return False, "[TranslateCDS] Error: No FASTA records found in input.", None
                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = (
                    f"[TranslateCDS] Finished: {seq_count} sequence(s) translated."
                )
                if partial_sequences:
                    message += (
                        f"\n[TranslateCDS] Warning: {partial_sequences} sequence(s) had "
                        "extra bases after the last complete codon; those bases were ignored."
                    )
                if output_path:
                    message += f"\n[TranslateCDS] Output written to: {output_path}"
                return True, message, result_text
            except Exception as exc:
                return False, f"[TranslateCDS] Error: {exc}", None
            finally:
                if out_handle is not None:
                    out_handle.close()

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
