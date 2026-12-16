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
from gntools.tools.orf_utils import find_orfs, normalize_sequence
from gntools.tools.widgets import bind_file_chooser

MIN_ORF_AA = 33


class CompleteOrfPredictBatchModeController:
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
            title="Select Input Nucleotide Fasta File",
        )
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save CDS Fasta File",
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
            base = "batch_orf"
            input_file = self.input_entry.get_text().strip()
            if input_file:
                base = os.path.splitext(os.path.basename(input_file))[0] + ".ORF.fa"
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
                f"[ORFBatch] Error: Input FASTA file not found: {input_path or '(not set)'}"
            )
            return

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            base = os.path.splitext(os.path.basename(input_path))[0] + ".ORF.fa"
            output_path = os.path.join(output_path, base)
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(
                    f"[ORFBatch] Error: Output directory does not exist: {out_dir}"
                )
                return
            input_real = os.path.realpath(input_path)
            output_files = (
                output_path,
                output_path + ".Pep.fa",
                output_path + ".NoORF",
            )
            if any(os.path.realpath(path) == input_real for path in output_files):
                self._append_log(
                    "[ORFBatch] Error: Output files must not overwrite the input file."
                )
                return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[ORFBatch] Starting: {input_path}, minimum ORF length={MIN_ORF_AA} aa"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )

        def run_task():
            cds_handle = None
            pep_handle = None
            noorf_handle = None
            try:
                if output_path:
                    cds_handle = open(output_path, "w", encoding="utf-8")
                    pep_handle = open(output_path + ".Pep.fa", "w", encoding="utf-8")
                    noorf_handle = open(output_path + ".NoORF", "w", encoding="utf-8")

                display_limit = 1_000_000
                cds_parts = []
                pep_parts = []
                noorf_parts = []
                cds_shown = 0
                pep_shown = 0
                noorf_shown = 0
                truncated = False
                predicted = 0
                no_orf = 0
                seq_count = 0

                for header, raw_sequence in iter_fasta_headers(path=input_path):
                    seq_count += 1
                    seq_id = split_header(header)[0]
                    sequence = re.sub(
                        r"[^A-Za-z]",
                        "",
                        normalize_sequence(raw_sequence),
                    )
                    orfs = find_orfs(
                        sequence,
                        require_start=True,
                        require_stop=True,
                        min_pep_len=MIN_ORF_AA,
                        include_reverse=True,
                    )
                    if not orfs:
                        no_orf += 1
                        line = seq_id + "\n"
                        if noorf_handle is not None:
                            noorf_handle.write(line)
                        if noorf_shown < display_limit:
                            take = line[: display_limit - noorf_shown]
                            if len(take) < len(line):
                                truncated = True
                            noorf_parts.append(take)
                            noorf_shown += len(take)
                        else:
                            truncated = True
                        continue

                    best = max(orfs, key=lambda orf: orf["length"])
                    predicted += 1
                    cds_text = format_fasta_record(
                        f"{seq_id} predicted ORF", best["nt"]
                    )
                    pep_text = format_fasta_record(
                        f"{seq_id} predicted ORF protein", best["pep"]
                    )
                    if cds_handle is not None:
                        cds_handle.write(cds_text)
                    if pep_handle is not None:
                        pep_handle.write(pep_text)
                    if cds_shown < display_limit:
                        take = cds_text[: display_limit - cds_shown]
                        if len(take) < len(cds_text):
                            truncated = True
                        cds_parts.append(take)
                        cds_shown += len(take)
                    else:
                        truncated = True
                    if pep_shown < display_limit:
                        take = pep_text[: display_limit - pep_shown]
                        if len(take) < len(pep_text):
                            truncated = True
                        pep_parts.append(take)
                        pep_shown += len(take)
                    else:
                        truncated = True

                if seq_count == 0:
                    return False, "[ORFBatch] Error: No FASTA records found in input.", None

                result_text = (
                    f"# CDS ({predicted} record(s))\n"
                    + "".join(cds_parts)
                    + f"\n# Protein ({predicted} record(s))\n"
                    + "".join(pep_parts)
                    + f"\n# NoORF IDs ({no_orf})\n"
                    + "".join(noorf_parts)
                )
                if truncated or len(result_text) > display_limit:
                    result_text = result_text[:display_limit]
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save complete files. ...\n"
                    )
                message = (
                    f"[ORFBatch] Finished: {seq_count} sequence(s); "
                    f"{predicted} predicted ORF(s) and {no_orf} sequence(s) without a valid ORF. "
                    f"Minimum ORF length: {MIN_ORF_AA} aa."
                )
                if output_path:
                    message += (
                        f"\n[ORFBatch] Output files:\n  {output_path}"
                        f"\n  {output_path}.Pep.fa\n  {output_path}.NoORF"
                    )
                return True, message, result_text
            except Exception as exc:
                return False, f"[ORFBatch] Error: {exc}", None
            finally:
                for handle in (cds_handle, pep_handle, noorf_handle):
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
