import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.fasta_id_utils import (
    format_fasta_record,
    iter_fasta_headers,
    parse_rename_map,
    split_header,
)

DEFAULT_MAP_TEXT = (
    "# OldName\tNewName\n"
    "# Unigene_1\tNewGene_1\n"
)


class IDRenameController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.output_entry = builder.get_object("output_entry")
        self.output_browse_btn = builder.get_object("output_browse_btn")

        self.map_browse_btn = builder.get_object("map_browse_btn")
        self.map_textview = builder.get_object("map_textview")

        self.run_btn = builder.get_object("run_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self.map_textview.get_buffer().set_text(DEFAULT_MAP_TEXT)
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
            title="Save Output Fasta File",
        )
        self.map_browse_btn.connect("clicked", self._on_map_browse_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Rename map file loading ----------
    def _on_map_browse_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select Rename Map File")
        dialog.open(self.window, None, self._on_map_file_opened)

    def _on_map_file_opened(self, dialog, result):
        try:
            file = dialog.open_finish(result)
            if file:
                path = file.get_path()
                if path:
                    self._load_map_file(path)
        except GLib.Error:
            pass

    def _load_map_file(self, path):
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
        except Exception as exc:
            self._append_log(f"[Rename] Error reading rename map '{path}': {exc}")
            return
        self.map_textview.get_buffer().set_text(content)
        self._append_log(f"[Rename] Loaded rename map from: {path}")

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.input_entry, is_output=False)
        self._attach_drop_target(self.output_entry, is_output=True)
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_map_drop)
        self.map_textview.add_controller(target)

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
            base = "renamed"
            input_fa = self.input_entry.get_text().strip()
            if input_fa:
                base = os.path.splitext(os.path.basename(input_fa))[0] + "_renamed"
            entry.set_text(os.path.join(path, base + ".fasta"))
        else:
            entry.set_text(path)
        return True

    def _on_map_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path or not os.path.isfile(path):
            return False
        self._load_map_file(path)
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

        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            base = os.path.splitext(os.path.basename(input_path))[0] + "_renamed"
            output_path = os.path.join(output_path, base + ".fasta")
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        buf = self.map_textview.get_buffer()
        map_text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
        mapping, map_errors = parse_rename_map(map_text)
        for err in map_errors:
            self._append_log(f"[Rename] {err}")
        if not mapping:
            self._append_log(
                "Error: Rename map is empty. Expected lines: OldName<TAB>NewName"
            )
            return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[Rename] Starting: {input_path}"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
            + f" | {len(mapping)} map entries"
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
                count = 0
                renamed_count = 0
                unmatched_count = 0
                used = set()
                seen_ids = set()
                duplicate_count = 0

                for header, sequence in iter_fasta_headers(path=input_path):
                    record_id, rest = split_header(header)
                    if record_id in mapping:
                        new_id = mapping[record_id]
                        used.add(record_id)
                        out_header = new_id + rest
                        out_id = split_header(out_header)[0]
                        renamed_count += 1
                    else:
                        out_header = header
                        out_id = record_id
                        unmatched_count += 1
                    if out_id in seen_ids:
                        duplicate_count += 1
                    seen_ids.add(out_id)
                    count += 1
                    line = format_fasta_record(out_header, sequence)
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

                if count == 0:
                    return False, "[Rename] Error: No FASTA records found in input.", None

                unused = len(mapping) - len(used)
                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = (
                    f"[Rename] Finished: {count} sequence(s); "
                    f"{renamed_count} renamed, {unmatched_count} unchanged."
                )
                if unused:
                    message += f"\n[Rename] Warning: {unused} rename map entry(ies) did not match any sequence ID."
                if duplicate_count:
                    message += f"\n[Rename] Warning: {duplicate_count} duplicate output ID(s) encountered."
                if map_errors:
                    message += f"\n[Rename] Warning: {len(map_errors)} malformed map line(s)."
                if output_path:
                    message += f"\n[Rename] Output written to: {output_path}"
                if truncated:
                    message += "\n[Rename] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[Rename] Error: {exc}", None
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
