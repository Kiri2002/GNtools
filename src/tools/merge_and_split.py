import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.tools.widgets import bind_file_chooser
from gntools.tools.fasta_id_utils import format_fasta_record, iter_fasta_headers

_SPLIT_MODES = ("Record Per file", "Number of File", "Size(KB) per file")
_FASTA_EXTENSIONS = (".fasta", ".fa", ".fna", ".fas")


class MergeSplitController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.merge_input_list_textview = builder.get_object("merge_input_list_textview")
        self.merge_list_browse_btn = builder.get_object("merge_list_browse_btn")
        self.merge_output_entry = builder.get_object("merge_output_entry")
        self.merge_output_browse_btn = builder.get_object("merge_output_browse_btn")
        self.merge_run_btn = builder.get_object("merge_run_button")
        self.merge_progress_bar = builder.get_object("merge_progress_bar")

        self.split_input_entry = builder.get_object("split_input_entry")
        self.split_input_browse_btn = builder.get_object("split_input_browse_btn")
        self.split_prefix_entry = builder.get_object("split_prefix_entry")
        self.split_prefix_browse_btn = builder.get_object("split_prefix_browse_btn")
        self.split_count_entry = builder.get_object("split_count_entry")
        self.split_mode_dropdown = builder.get_object("split_mode_dropdown")
        self.split_run_btn = builder.get_object("split_run_button")
        self.split_progress_bar = builder.get_object("split_progress_bar")

        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._pulse_bar = None
        self._connect_signals()
        self._setup_dnd()

    def _connect_signals(self):
        self.merge_list_browse_btn.connect("clicked", self._on_merge_list_browse_clicked)
        bind_file_chooser(
            self.merge_output_browse_btn,
            self.merge_output_entry,
            self.window,
            mode="save",
            title="Save Merged Fasta File",
        )
        bind_file_chooser(
            self.split_input_browse_btn,
            self.split_input_entry,
            self.window,
            mode="open",
            title="Select Input Fasta File",
        )
        self.split_prefix_browse_btn.connect("clicked", self._on_split_prefix_browse_clicked)
        self.merge_run_btn.connect("clicked", self._on_merge_run_clicked)
        self.split_run_btn.connect("clicked", self._on_split_run_clicked)

    # ---------- Merge list file selection ----------
    def _on_merge_list_browse_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select Fasta Files")
        dialog.open_multiple(self.window, None, self._on_merge_files_selected)

    def _on_merge_files_selected(self, dialog, result):
        try:
            files = dialog.open_multiple_finish(result)
        except GLib.Error:
            return
        paths = []
        try:
            for i in range(files.get_n_items()):
                gfile = files.get_item(i)
                path = gfile.get_path() if gfile is not None else None
                if path:
                    paths.append(path)
        except Exception:
            pass
        if paths:
            self._append_merge_paths(paths)

    def _append_merge_paths(self, paths):
        buf = self.merge_input_list_textview.get_buffer()
        current = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
        lines = [line.strip() for line in current.splitlines() if line.strip()]
        for path in paths:
            if path not in lines:
                lines.append(path)
        buf.set_text("\n".join(lines) + ("\n" if lines else ""))

    def _on_split_prefix_browse_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Set Output Fasta File Prefix")
        dialog.save(self.window, None, self._on_split_prefix_saved)

    def _on_split_prefix_saved(self, dialog, result):
        try:
            file = dialog.save_finish(result)
        except GLib.Error:
            return
        if file and file.get_path():
            self.split_prefix_entry.set_text(self._normalize_prefix(file.get_path()))

    def _normalize_prefix(self, path):
        root, ext = os.path.splitext(path)
        if ext.lower() in _FASTA_EXTENSIONS:
            return root
        return path

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.merge_output_entry, is_output=True, kind="merge")
        self._attach_drop_target(self.split_input_entry, is_output=False, kind="split_input")
        self._attach_drop_target(self.split_prefix_entry, is_output=True, kind="split_prefix")

        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_merge_list_drop)
        self.merge_input_list_textview.add_controller(target)

    def _attach_drop_target(self, entry, is_output: bool, kind: str):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_entry_drop, entry, is_output, kind)
        entry.add_controller(target)

    def _file_list_paths(self, value):
        try:
            files = value.get_files()
        except Exception:
            return []
        paths = []
        for gfile in files or []:
            path = gfile.get_path()
            if path:
                paths.append(path)
        return paths

    def _on_merge_list_drop(self, target, value, x, y):
        paths = [p for p in self._file_list_paths(value) if os.path.isfile(p)]
        if not paths:
            return False
        self._append_merge_paths(paths)
        return True

    def _on_entry_drop(self, target, value, x, y, entry, is_output, kind):
        paths = self._file_list_paths(value)
        if not paths:
            return False
        path = paths[0]
        if kind == "split_prefix":
            if os.path.isdir(path):
                base = "split"
                input_fa = self.split_input_entry.get_text().strip()
                if input_fa:
                    base = os.path.splitext(os.path.basename(input_fa))[0] + "_split"
                entry.set_text(os.path.join(path, base))
            else:
                entry.set_text(self._normalize_prefix(path))
            return True

        if os.path.isdir(path):
            if not is_output:
                return False
            if kind == "merge":
                base = "merged"
                buf = self.merge_input_list_textview.get_buffer()
                text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
                for line in text.splitlines():
                    line = line.strip()
                    if line and not line.startswith("#") and os.path.isfile(line):
                        base = os.path.splitext(os.path.basename(line))[0] + "_merged"
                        break
            else:
                base = "split"
                input_fa = self.split_input_entry.get_text().strip()
                if input_fa:
                    base = os.path.splitext(os.path.basename(input_fa))[0] + "_split"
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
            self.result_textview.get_buffer().set_text(text)
        GLib.idle_add(update)

    def _start_pulse(self, bar):
        self._stop_pulse()
        self._pulse_bar = bar
        self._pulse_id = GLib.timeout_add(100, self._pulse_progress)

    def _pulse_progress(self):
        if self._pulse_bar is not None:
            self._pulse_bar.pulse()
        return True

    def _stop_pulse(self):
        if self._pulse_id is not None:
            GLib.source_remove(self._pulse_id)
            self._pulse_id = None
        self._pulse_bar = None

    def _set_running(self, running):
        self.merge_run_btn.set_sensitive(not running)
        self.split_run_btn.set_sensitive(not running)

    # ---------- Merge ----------
    def _on_merge_run_clicked(self, btn):
        buf = self.merge_input_list_textview.get_buffer()
        list_text = buf.get_text(buf.get_start_iter(), buf.get_end_iter(), True)
        paths = []
        invalid = []
        for lineno, raw in enumerate(list_text.splitlines(), 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if os.path.isfile(line):
                paths.append(line)
            else:
                invalid.append((lineno, line))
        if invalid:
            for lineno, line in invalid:
                self._append_log(
                    f"[Merge] Error: line {lineno} is not a file: {line}"
                )
            return
        if not paths:
            self._append_log(
                "Error: Input fasta file list is empty (one file path per line)."
            )
            return

        output_path = self.merge_output_entry.get_text().strip()
        if output_path and os.path.isdir(output_path):
            output_path = os.path.join(
                output_path,
                os.path.splitext(os.path.basename(paths[0]))[0] + "_merged.fasta",
            )
            self.merge_output_entry.set_text(output_path)
        if output_path:
            out_dir = os.path.dirname(os.path.abspath(output_path))
            if not os.path.isdir(out_dir):
                self._append_log(f"Error: Output directory does not exist: {out_dir}")
                return

        self._set_running(True)
        self.merge_progress_bar.set_fraction(0.0)
        self._start_pulse(self.merge_progress_bar)
        self._append_log(
            f"[Merge] Starting: {len(paths)} file(s)"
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
                total = 0
                empty_files = []
                for input_path in paths:
                    file_records = 0
                    for header, sequence in iter_fasta_headers(path=input_path):
                        line = format_fasta_record(header, sequence)
                        file_records += 1
                        total += 1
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
                    if file_records == 0:
                        empty_files.append(input_path)
                if total == 0:
                    return False, "[Merge] Error: No FASTA records found in the input file(s).", None
                result_text = "".join(pieces)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "Set an Output File to save the full result. ...\n"
                    )
                message = (
                    f"[Merge] Finished: merged {len(paths)} file(s), {total} record(s)."
                )
                if empty_files:
                    message += (
                        f"\n[Merge] Warning: {len(empty_files)} input file(s) contained no FASTA records."
                    )
                if output_path:
                    message += f"\n[Merge] Output written to: {output_path}"
                if truncated:
                    message += "\n[Merge] Warning: Text Output truncated at 1,000,000 characters."
                return True, message, result_text
            except Exception as exc:
                return False, f"[Merge] Error: {exc}", None
            finally:
                if out_handle is not None:
                    out_handle.close()

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            self._set_running(False)
            self.merge_progress_bar.set_fraction(0.0)
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)

        def worker():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=worker, daemon=True).start()

    # ---------- Split ----------
    def _on_split_run_clicked(self, btn):
        input_path = self.split_input_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            self._append_log(
                f"Error: Input FASTA file not found: {input_path or '(not set)'}"
            )
            return

        prefix = self.split_prefix_entry.get_text().strip()
        if not prefix:
            self._append_log("Error: Output Fasta File Prefix is required.")
            return
        if os.path.isdir(prefix):
            prefix = os.path.join(
                prefix,
                os.path.splitext(os.path.basename(input_path))[0] + "_split",
            )
            self.split_prefix_entry.set_text(prefix)
        out_dir = os.path.dirname(os.path.abspath(prefix))
        if not os.path.isdir(out_dir):
            self._append_log(f"Error: Output directory does not exist: {out_dir}")
            return

        mode_index = self.split_mode_dropdown.get_selected()
        if mode_index < 0 or mode_index >= len(_SPLIT_MODES):
            mode_index = 0
        mode_name = _SPLIT_MODES[mode_index]

        raw_count = self.split_count_entry.get_text().strip()
        try:
            if mode_index == 2:
                value = float(raw_count)
                if value <= 0:
                    raise ValueError
            else:
                value = int(raw_count)
                if value <= 0:
                    raise ValueError
        except ValueError:
            expected = (
                "a positive number (KB)" if mode_index == 2 else "a positive integer"
            )
            self._append_log(
                f"Error: Split into must be {expected}, got {raw_count!r}."
            )
            return

        self._set_running(True)
        self.split_progress_bar.set_fraction(0.0)
        self._start_pulse(self.split_progress_bar)
        self._append_log(
            f"[Split] Starting: {input_path} | mode={mode_name}, value={raw_count}, prefix={prefix!r}"
        )

        def run_task():
            try:
                files_created = []
                total = 0
                current_handle = None

                if mode_index == 0:
                    records_per_file = int(value)
                    for header, sequence in iter_fasta_headers(path=input_path):
                        if current_handle is None or files_created[-1][1] >= records_per_file:
                            if current_handle is not None:
                                current_handle.close()
                            path = f"{prefix}_{len(files_created) + 1}.fasta"
                            current_handle = open(path, "w", encoding="utf-8")
                            files_created.append([path, 0])
                        current_handle.write(format_fasta_record(header, sequence))
                        files_created[-1][1] += 1
                        total += 1
                elif mode_index == 1:
                    number_of_files = int(value)
                    total_records = sum(
                        1 for _ in iter_fasta_headers(path=input_path)
                    )
                    if total_records == 0:
                        return False, "[Split] Error: No FASTA records found in input.", None
                    if number_of_files > total_records:
                        return (
                            False,
                            f"[Split] Error: Number of files ({number_of_files}) "
                            f"exceeds number of sequences ({total_records}).",
                            None,
                        )
                    base, remainder = divmod(total_records, number_of_files)
                    targets = [
                        base + (1 if i < remainder else 0)
                        for i in range(number_of_files)
                    ]
                    file_index = 0
                    written_in_file = 0
                    for header, sequence in iter_fasta_headers(path=input_path):
                        if current_handle is None:
                            path = f"{prefix}_{file_index + 1}.fasta"
                            current_handle = open(path, "w", encoding="utf-8")
                            files_created.append([path, 0])
                        current_handle.write(format_fasta_record(header, sequence))
                        written_in_file += 1
                        files_created[-1][1] += 1
                        total += 1
                        if written_in_file >= targets[file_index]:
                            current_handle.close()
                            current_handle = None
                            file_index += 1
                            written_in_file = 0
                else:
                    target_bytes = max(1, int(round(value * 1024)))
                    current_bytes = 0
                    for header, sequence in iter_fasta_headers(path=input_path):
                        line = format_fasta_record(header, sequence)
                        line_bytes = len(line.encode("utf-8"))
                        if current_handle is None or (
                            files_created[-1][1] > 0
                            and current_bytes + line_bytes > target_bytes
                        ):
                            if current_handle is not None:
                                current_handle.close()
                            path = f"{prefix}_{len(files_created) + 1}.fasta"
                            current_handle = open(path, "w", encoding="utf-8")
                            files_created.append([path, 0])
                            current_bytes = 0
                        current_handle.write(line)
                        files_created[-1][1] += 1
                        total += 1
                        current_bytes += line_bytes

                if total == 0:
                    return False, "[Split] Error: No FASTA records found in input.", None

                result_lines = [
                    f"Split mode: {mode_name}",
                    f"Input: {input_path}",
                    f"Records split: {total}",
                    f"Files created: {len(files_created)}",
                    "",
                ]
                for path, count in files_created[:500]:
                    result_lines.append(f"{path}: {count} record(s)")
                if len(files_created) > 500:
                    result_lines.append(
                        f"... ({len(files_created) - 500} more file(s) not shown)"
                    )
                message = (
                    f"[Split] Finished: {total} record(s) -> {len(files_created)} file(s)."
                )
                if files_created:
                    message += f"\n[Split] First file: {files_created[0][0]}"
                return True, message, "\n".join(result_lines) + "\n"
            except Exception as exc:
                return False, f"[Split] Error: {exc}", None
            finally:
                if current_handle is not None:
                    current_handle.close()

        def on_task_done(success, message, result_text):
            self._stop_pulse()
            self._set_running(False)
            self.split_progress_bar.set_fraction(0.0)
            self._append_log(message)
            if result_text is not None:
                self._set_result(result_text)

        def worker():
            success, message, result_text = run_task()
            GLib.idle_add(on_task_done, success, message, result_text)

        threading.Thread(target=worker, daemon=True).start()
