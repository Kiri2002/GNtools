import os
import re
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.fasta_id_utils import iter_fasta_headers, split_header


class SequencePatternLocateController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.pattern_entry = builder.get_object("pattern_entry")
        self.overlap_check = builder.get_object("overlap_check")
        self.ignore_case_check = builder.get_object("ignore_case_check")
        self.max_pattern_entry = builder.get_object("max_pattern_entry")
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
            title="Select Input Fasta File",
        )
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save Pattern Locate Result",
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
            base = "pattern_locate"
            input_fa = self.input_entry.get_text().strip()
            if input_fa:
                base = os.path.splitext(os.path.basename(input_fa))[0] + "_pattern_locate"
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
                f"Error: Input FASTA file not found: {input_path or '(not set)'}"
            )
            return

        pattern = self.pattern_entry.get_text().strip()
        if not pattern:
            self._append_log("Error: Regular Expression Pattern is required.")
            return
        flags = re.IGNORECASE if self.ignore_case_check.get_active() else 0
        try:
            regex = re.compile(pattern, flags)
        except re.error as exc:
            self._append_log(f"Error: Invalid regular expression {pattern!r}: {exc}")
            return

        raw_max = self.max_pattern_entry.get_text().strip()
        try:
            max_kb = float(raw_max)
            if max_kb <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"Error: Max Sequence Pattern(kb) must be a positive number, got {raw_max!r}."
            )
            return
        max_length = max(1, int(round(max_kb * 1024)))

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            base = os.path.splitext(os.path.basename(input_path))[0] + "_pattern_locate"
            output_path = os.path.join(output_path, base + ".tsv")
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        overlap = self.overlap_check.get_active()
        ignore_case = self.ignore_case_check.get_active()
        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[PatternLocate] Starting: {input_path} | pattern={pattern!r}, "
            f"overlap={overlap}, ignore_case={ignore_case}, max_pattern={max_kb} kb"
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
                total_matches = 0
                skipped_long = 0
                seq_count = 0

                for header, sequence in iter_fasta_headers(path=input_path):
                    seq_count += 1
                    seq_id = split_header(header)[0]
                    pos = 0
                    length = len(sequence)
                    while pos <= length:
                        match = regex.search(sequence, pos)
                        if match is None:
                            break
                        if match.end() == match.start():
                            pos = match.start() + 1
                            continue
                        match_length = match.end() - match.start()
                        if match_length > max_length:
                            skipped_long += 1
                        else:
                            total_matches += 1
                            line = (
                                f"{seq_id}\t{match.start() + 1}\t{match.end()}\t"
                                f"{match.group(0)}\n"
                            )
                            if out_handle is not None:
                                out_handle.write(line)
                            if shown < display_limit:
                                take = line[: display_limit - shown]
                                if len(take) < len(line):
                                    truncated = True
                                pieces.append(take)
                                shown += len(take)
                            else:
                                truncated = True
                        if overlap:
                            pos = match.start() + 1
                        else:
                            pos = match.end()

                if seq_count == 0:
                    return False, "[PatternLocate] Error: No FASTA records found in input.", None

                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = (
                    f"[PatternLocate] Finished: {total_matches} match(es) "
                    f"in {seq_count} sequence(s)."
                )
                if skipped_long:
                    message += f"\n[PatternLocate] Warning: {skipped_long} match(es) exceeded the Max Sequence Pattern limit and were skipped."
                if output_path:
                    message += f"\n[PatternLocate] Output written to: {output_path}"
                if truncated:
                    message += "\n[PatternLocate] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[PatternLocate] Error: {exc}", None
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
