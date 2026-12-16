import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.fasta_id_utils import (
    format_fasta_record,
    iter_fasta_headers,
    split_header,
)
from gntools.tools.orf_utils import (
    longest_orf_from_frames,
    normalize_sequence,
    six_frame_translations,
)
from gntools.tools.widgets import bind_file_chooser


class SixFrameTranslateController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_notebook = builder.get_object("input_notebook")
        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.input_textview = builder.get_object("input_textview")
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
            title="Select Input Nucleotide Fasta File",
        )
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Six Frame Translations",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.input_entry, is_output=False)
        self._attach_drop_target(self.output_entry, is_output=True)
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_paste_drop)
        self.input_textview.add_controller(target)

    def _attach_drop_target(self, entry, is_output: bool):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_entry_drop, entry, is_output)
        entry.add_controller(target)

    def _on_paste_drop(self, target, value, x, y):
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
            self._append_log(f"[SixFrame] Error reading dropped file '{path}': {exc}")
            return False
        self.input_textview.get_buffer().set_text(content)
        self._append_log(f"[SixFrame] Loaded FASTA from: {path}")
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
            if not is_output:
                return False
            base = "six_frame.fa"
            input_file = self.input_entry.get_text().strip()
            if input_file:
                base = os.path.splitext(os.path.basename(input_file))[0] + ".six_frame.fa"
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
        tab_index = self.input_notebook.get_current_page()
        input_path = None
        input_text = None
        if tab_index == 0:
            input_path = self.input_entry.get_text().strip()
            if not input_path or not os.path.isfile(input_path):
                self._append_log(
                    f"[SixFrame] Error: Input FASTA file not found: {input_path or '(not set)'}"
                )
                return
        else:
            buffer = self.input_textview.get_buffer()
            input_text = buffer.get_text(
                buffer.get_start_iter(), buffer.get_end_iter(), True
            )
            if not input_text.strip():
                self._append_log("[SixFrame] Error: Paste Input is empty.")
                return

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            if input_path:
                base = (
                    os.path.splitext(os.path.basename(input_path))[0]
                    + ".six_frame.fa"
                )
            else:
                base = "six_frame.fa"
            output_path = os.path.join(output_path, base)
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(
                    f"[SixFrame] Error: Output directory does not exist: {out_dir}"
                )
                return
            if input_path and any(
                os.path.realpath(path) == os.path.realpath(input_path)
                for path in (output_path, output_path + ".LongestORF")
            ):
                self._append_log(
                    "[SixFrame] Error: Output files must not overwrite the input file."
                )
                return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[SixFrame] Starting: {input_path if input_path else 'Paste Input'}"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )

        def run_task():
            all_handle = None
            longest_handle = None
            try:
                if output_path:
                    all_handle = open(output_path, "w", encoding="utf-8")
                    longest_handle = open(
                        output_path + ".LongestORF", "w", encoding="utf-8"
                    )

                display_limit = 1_000_000
                all_parts = []
                longest_parts = []
                all_shown = 0
                longest_shown = 0
                truncated = False
                seq_count = 0

                if input_path is not None:
                    records = iter_fasta_headers(path=input_path)
                else:
                    records = iter_fasta_headers(text=input_text)

                for header, raw_sequence in records:
                    seq_count += 1
                    seq_id = split_header(header)[0]
                    sequence = re.sub(
                        r"[^A-Za-z]", "", normalize_sequence(raw_sequence)
                    )
                    frames = six_frame_translations(sequence, include_reverse=True)
                    for frame in frames:
                        text = format_fasta_record(
                            f"{seq_id} - frame {frame['frame']}",
                            frame["protein"],
                        )
                        if all_handle is not None:
                            all_handle.write(text)
                        if all_shown < display_limit:
                            take = text[: display_limit - all_shown]
                            if len(take) < len(text):
                                truncated = True
                            all_parts.append(take)
                            all_shown += len(take)
                        else:
                            truncated = True

                    best_frame, best_peptide = longest_orf_from_frames(frames)
                    text = format_fasta_record(
                        f"{seq_id} - frame {best_frame}", best_peptide
                    )
                    if longest_handle is not None:
                        longest_handle.write(text)
                    if longest_shown < display_limit:
                        take = text[: display_limit - longest_shown]
                        if len(take) < len(text):
                            truncated = True
                        longest_parts.append(take)
                        longest_shown += len(take)
                    else:
                        truncated = True

                if seq_count == 0:
                    return False, "[SixFrame] Error: No FASTA records found in input.", None

                result_text = (
                    f"# Six-frame translations ({seq_count} sequence(s))\n"
                    + "".join(all_parts)
                    + "\n# Longest ORF per sequence\n"
                    + "".join(longest_parts)
                )
                if truncated or len(result_text) > display_limit:
                    result_text = result_text[:display_limit]
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save both complete files. ...\n"
                    )
                message = (
                    f"[SixFrame] Finished: {seq_count} sequence(s), "
                    f"{seq_count * 6} frame translation record(s) and "
                    f"{seq_count} longest-ORF record(s)."
                )
                if output_path:
                    message += (
                        f"\n[SixFrame] Output files:\n  {output_path}"
                        f"\n  {output_path}.LongestORF"
                    )
                return True, message, result_text
            except Exception as exc:
                return False, f"[SixFrame] Error: {exc}", None
            finally:
                for handle in (all_handle, longest_handle):
                    if handle is not None:
                        handle.close()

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
