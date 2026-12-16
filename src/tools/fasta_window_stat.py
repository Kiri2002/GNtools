import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.fasta_id_utils import iter_fasta_headers, split_header


def iter_window_stats(sequence, window_size, overlap):
    """Yield (start, end, GCratio, GCskew, Nratio) for sliding windows.

    Windows use 0-based, end-exclusive coordinates. GCratio is
    (G+C)/(A+T+G+C), GCskew is (G-C)/(G+C), Nratio is N/window_length.
    Undefined ratios are reported as 0.0.
    """
    if window_size <= 0:
        raise ValueError("window_size must be positive")
    if overlap < 0 or overlap >= window_size:
        raise ValueError("overlap must be >= 0 and smaller than window_size")
    step = window_size - overlap
    upper = sequence.upper()
    length = len(upper)
    if length == 0:
        return
    bases = "ACGTN"
    start = 0
    end = min(window_size, length)
    counts = {base: upper[:end].count(base) for base in bases}
    while True:
        window_length = end - start
        atgc = counts["A"] + counts["C"] + counts["G"] + counts["T"]
        gc = counts["C"] + counts["G"]
        gc_ratio = (gc / atgc) if atgc else 0.0
        gc_skew = ((counts["G"] - counts["C"]) / gc) if gc else 0.0
        n_ratio = (counts["N"] / window_length) if window_length else 0.0
        yield start, end, gc_ratio, gc_skew, n_ratio
        if end >= length:
            break
        next_start = start + step
        next_end = min(next_start + window_size, length)
        removed = upper[start:next_start]
        added = upper[end:next_end]
        for base in bases:
            counts[base] += added.count(base) - removed.count(base)
        start, end = next_start, next_end


class FastaWindowStatController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.input_notebook = builder.get_object("input_notebook")
        self.input_entry = builder.get_object("input_entry")
        self.input_browse_btn = builder.get_object("input_browse_btn")
        self.input_textview = builder.get_object("input_textview")
        self.window_size_entry = builder.get_object("window_size_entry")
        self.window_overlap_entry = builder.get_object("window_overlap_entry")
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
        self.output_browse_btn.connect("clicked", self._on_output_browse_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_output_browse_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select Output Directory")
        dialog.select_folder(self.window, None, self._on_output_folder_selected)

    def _on_output_folder_selected(self, dialog, result):
        try:
            folder = dialog.select_folder_finish(result)
        except GLib.Error:
            return
        if folder and folder.get_path():
            self.output_entry.set_text(folder.get_path())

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
        if os.path.isdir(path) and not is_output:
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
        tab_index = self.input_notebook.get_current_page()
        input_path = None
        input_text = None
        if tab_index == 0:
            input_path = self.input_entry.get_text().strip()
            if not input_path or not os.path.isfile(input_path):
                self._append_log(
                    f"Error: Input FASTA file not found: {input_path or '(not set)'}"
                )
                return
        else:
            buf = self.input_textview.get_buffer()
            input_text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
            if not input_text.strip():
                self._append_log("Error: Paste Input is empty.")
                return

        raw_window = self.window_size_entry.get_text().strip()
        raw_overlap = self.window_overlap_entry.get_text().strip()
        try:
            window_size = int(raw_window)
            if window_size <= 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"Error: Window Size must be a positive integer, got {raw_window!r}."
            )
            return
        try:
            overlap = int(raw_overlap)
            if overlap < 0:
                raise ValueError
        except ValueError:
            self._append_log(
                f"Error: Window Overlap must be a non-negative integer, got {raw_overlap!r}."
            )
            return
        if overlap >= window_size:
            self._append_log(
                "Error: Window Overlap must be smaller than Window Size."
            )
            return

        output_raw = self.output_entry.get_text().strip()
        prefix = ""
        if output_raw:
            if os.path.isdir(output_raw):
                if input_path:
                    base = os.path.splitext(os.path.basename(input_path))[0]
                else:
                    base = "pasted_sequence"
                prefix = os.path.join(output_raw, base + ".Window.Stat")
                self.output_entry.set_text(prefix)
            else:
                prefix = output_raw
            out_dir = os.path.dirname(os.path.abspath(prefix))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[WindowStat] Starting: {input_path if input_path else 'Paste Input'} | "
            f"window={window_size}, overlap={overlap}"
            + (f" -> prefix {prefix}" if prefix else " (Text Output only)")
        )

        def run_task():
            handles = {}
            try:
                if prefix:
                    for suffix in ("GCratio", "GCskew", "Nratio"):
                        handles[suffix] = open(
                            prefix + "." + suffix, "w", encoding="utf-8"
                        )

                display_limit = 1_000_000
                pieces = [
                    f"# Window size: {window_size}, overlap: {overlap}, step: {window_size - overlap}; "
                    "coordinates are 0-based and end-exclusive\n",
                    "#SeqID\tStart\tEnd\tGCratio\tGCskew\tNratio\n",
                ]
                shown = sum(len(piece) for piece in pieces)
                truncated = False
                window_count = 0
                seq_count = 0

                if input_path is not None:
                    records = iter_fasta_headers(path=input_path)
                else:
                    records = iter_fasta_headers(text=input_text)

                for header, sequence in records:
                    seq_count += 1
                    seq_id = split_header(header)[0]
                    for start, end, gc_ratio, gc_skew, n_ratio in iter_window_stats(
                        sequence, window_size, overlap
                    ):
                        window_count += 1
                        if handles:
                            handles["GCratio"].write(
                                f"{seq_id}\t{start}\t{end}\t{gc_ratio:.4f}\n"
                            )
                            handles["GCskew"].write(
                                f"{seq_id}\t{start}\t{end}\t{gc_skew:.4f}\n"
                            )
                            handles["Nratio"].write(
                                f"{seq_id}\t{start}\t{end}\t{n_ratio:.4f}\n"
                            )
                        line = (
                            f"{seq_id}\t{start}\t{end}\t{gc_ratio:.4f}\t"
                            f"{gc_skew:.4f}\t{n_ratio:.4f}\n"
                        )
                        if shown < display_limit:
                            take = line[: display_limit - shown]
                            if len(take) < len(line):
                                truncated = True
                            pieces.append(take)
                            shown += len(take)
                        else:
                            truncated = True

                if seq_count == 0:
                    return False, "[WindowStat] Error: No FASTA records found in input.", None
                if window_count == 0:
                    return False, "[WindowStat] Error: No windows could be computed (empty sequence(s)).", None

                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an output prefix to save the full result. ...\n"
                    )
                message = (
                    f"[WindowStat] Finished: {window_count} window(s) "
                    f"from {seq_count} sequence(s)."
                )
                if prefix:
                    message += (
                        f"\n[WindowStat] Output files:\n  {prefix}.GCratio"
                        f"\n  {prefix}.GCskew\n  {prefix}.Nratio"
                    )
                if truncated:
                    message += "\n[WindowStat] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[WindowStat] Error: {exc}", None
            finally:
                for handle in handles.values():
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
