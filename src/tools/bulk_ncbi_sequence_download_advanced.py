import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.ncbi_utils import (
    NcbiClient,
    extract_record_ids,
    parse_id_list,
    search_sequence_id,
    sequence_rettype,
)

_FORMATS = ("Fasta", "GenBank")
_SEQ_TYPES = ("nuccore", "protein")


class BulkNcbiSequenceDownloadAdvancedController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.id_textview = builder.get_object("id_textview")
        self.id_load_btn = builder.get_object("id_load_btn")
        self.seqtype_dropdown = builder.get_object("seqtype_dropdown")
        self.seqformat_dropdown = builder.get_object("seqformat_dropdown")
        self.greedy_check = builder.get_object("greedy_check")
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
        self.id_load_btn.connect("clicked", self._on_load_id_file_clicked)
        bind_file_chooser(
            self.output_browse_btn,
            self.output_entry,
            self.window,
            mode="save",
            title="Save NCBI Sequences",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Input loading ----------
    def _on_load_id_file_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select ID List File")
        dialog.open(self.window, None, self._on_id_file_opened)

    def _on_id_file_opened(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except GLib.Error:
            return
        if file and file.get_path():
            self._load_id_file(file.get_path())

    def _load_id_file(self, path):
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as handle:
                content = handle.read()
        except Exception as exc:
            self._append_log(f"[Advanced] Error reading ID list '{path}': {exc}")
            return
        self.id_textview.get_buffer().set_text(content)
        self._append_log(f"[Advanced] Loaded ID list from: {path}")

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.output_entry, is_output=True)
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_id_drop)
        self.id_textview.add_controller(target)

    def _attach_drop_target(self, entry, is_output: bool):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_entry_drop, entry, is_output)
        entry.add_controller(target)

    def _on_id_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        parts = []
        for file in files:
            path = file.get_path()
            if path and os.path.isfile(path):
                try:
                    with open(path, "r", encoding="utf-8", errors="replace") as handle:
                        parts.append(handle.read())
                except Exception as exc:
                    self._append_log(f"[Advanced] Error reading dropped file '{path}': {exc}")
        if not parts:
            return False
        self.id_textview.get_buffer().set_text("\n".join(parts))
        self._append_log(f"[Advanced] Loaded {len(parts)} ID list file(s) by drag and drop.")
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
            ext = "gb" if self._selected_format() == "genbank" else "fasta"
            entry.set_text(os.path.join(path, "ncbi_advanced." + ext))
        else:
            entry.set_text(path)
        return True

    # ---------- Helpers ----------
    def _selected_seqtype(self):
        index = self.seqtype_dropdown.get_selected()
        if index < 0 or index >= len(_SEQ_TYPES):
            index = 0
        return _SEQ_TYPES[index]

    def _selected_format(self):
        index = self.seqformat_dropdown.get_selected()
        if index < 0 or index >= len(_FORMATS):
            index = 0
        return _FORMATS[index].lower()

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
        buffer = self.id_textview.get_buffer()
        text = buffer.get_text(buffer.get_start_iter(), buffer.get_end_iter(), True)
        ids, duplicates = parse_id_list(text)
        if not ids:
            self._append_log("[Advanced] Error: The ID list is empty.")
            return
        if duplicates:
            self._append_log(f"[Advanced] Dropped {duplicates} duplicate ID(s).")

        seqtype = self._selected_seqtype()
        seq_format = self._selected_format()
        greedy = self.greedy_check.get_active()
        output_path = self.output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            ext = "gb" if seq_format == "genbank" else "fasta"
            output_path = os.path.join(output_path, "ncbi_advanced." + ext)
            self.output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"[Advanced] Error: Output directory does not exist: {out_dir}")
                return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[Advanced] Starting: {len(ids)} ID(s), seqtype={seqtype}, "
            f"format={seq_format}, greedy={greedy}"
            + (f" -> {output_path}" if output_path else " (Text Output only)")
        )

        def run_task():
            out_handle = None
            try:
                if output_path:
                    out_handle = open(output_path, "w", encoding="utf-8")
                client = NcbiClient()
                rettype = sequence_rettype(seqtype, seq_format)
                display_limit = 1_000_000
                pieces = []
                shown = 0
                truncated = False
                record_count = 0
                success_ids = 0
                failed_ids = 0

                for raw_id in ids:
                    try:
                        uids, queries = search_sequence_id(
                            client, seqtype, raw_id, greedy=greedy, retmax=5
                        )
                        if not uids:
                            failed_ids += 1
                            self._append_log(
                                f"[Advanced] {raw_id}: no {seqtype} record found "
                                f"(tried {', '.join(term for _db, term in queries)})."
                            )
                            continue
                        text = client.efetch(seqtype, uids, rettype=rettype)
                        record_ids = extract_record_ids(text, seq_format)
                        if not text.strip() or not record_ids:
                            failed_ids += 1
                            self._append_log(f"[Advanced] {raw_id}: NCBI returned no sequence.")
                            continue
                        success_ids += 1
                        record_count += len(record_ids)
                        if out_handle is not None:
                            out_handle.write(text)
                            if not text.endswith("\n"):
                                out_handle.write("\n")
                        if shown < display_limit:
                            take = text[: display_limit - shown]
                            if len(take) < len(text):
                                truncated = True
                            pieces.append(take)
                            shown += len(take)
                        else:
                            truncated = True
                        ids_line = ", ".join(record_ids[:5])
                        if len(record_ids) > 5:
                            ids_line += ", ..."
                        self._append_log(
                            f"[Advanced] {raw_id}: {len(record_ids)} record(s) fetched ({ids_line})."
                        )
                    except Exception as exc:
                        failed_ids += 1
                        self._append_log(f"[Advanced] {raw_id}: error: {exc}")

                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = (
                    f"[Advanced] Finished: {record_count} record(s) from {success_ids} ID(s); "
                    f"{failed_ids} ID(s) failed."
                )
                if output_path:
                    message += f"\n[Advanced] Output written to: {output_path}"
                if truncated:
                    message += "\n[Advanced] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[Advanced] Error: {exc}", None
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
