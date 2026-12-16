import datetime
import os
import threading

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, GLib, Gtk

from gntools.config import config
from gntools.tools.ncbi_utils import NcbiClient, parse_id_list, smart_fetch_one

_TARGET_DBS = ("protein", "nuccore")
_FORMATS = ("Fasta", "GenBank")


class NcbiSmartMixedIdFetchController:
    def __init__(self, builder, page_root, window=None):
        self.builder = builder
        self.page_root = page_root
        self.window = window or page_root.get_root()

        self.id_textview = builder.get_object("id_textview")
        self.id_load_btn = builder.get_object("id_load_btn")
        self.output_dir_entry = builder.get_object("output_dir_entry")
        self.output_dir_browse_btn = builder.get_object("output_dir_browse_btn")
        self.target_db_dropdown = builder.get_object("target_db_dropdown")
        self.format_dropdown = builder.get_object("format_dropdown")
        self.run_btn = builder.get_object("run_button")
        self.options_btn = builder.get_object("options_button")
        self.progress_bar = builder.get_object("progress_bar")
        self.log_textview = builder.get_object("log_textview")
        self.result_textview = builder.get_object("result_textview")

        self._pulse_id = None
        self._init_defaults()
        self._connect_signals()
        self._setup_dnd()

    def _init_defaults(self):
        default_text = """# Mixed ID examples (one per line; lines starting with # are skipped)
# Nucleotide accession: NM_000240
# Protein accession:  NP_000240
# Gene ID:            GeneID:7157
# GI number:          gi:7157
# Free text:          MAOA
"""
        self.id_textview.get_buffer().set_text(default_text)

    def _connect_signals(self):
        self.id_load_btn.connect("clicked", self._on_load_id_file_clicked)
        self.output_dir_browse_btn.connect("clicked", self._on_output_dir_browse_clicked)
        self.options_btn.connect("clicked", self._on_options_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)

    # ---------- Input loading ----------
    def _on_load_id_file_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select Mixed ID List File")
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
            self._append_log(f"[SmartFetch] Error reading ID list '{path}': {exc}")
            return
        self.id_textview.get_buffer().set_text(content)
        self._append_log(f"[SmartFetch] Loaded ID list from: {path}")

    # ---------- Output directory ----------
    def _on_output_dir_browse_clicked(self, btn):
        dialog = Gtk.FileDialog(title="Select Output Directory")
        dialog.select_folder(self.window, None, self._on_output_folder_selected)

    def _on_output_folder_selected(self, dialog, result):
        try:
            folder = dialog.select_folder_finish(result)
        except GLib.Error:
            return
        if folder and folder.get_path():
            self.output_dir_entry.set_text(folder.get_path())

    # ---------- Drag and drop ----------
    def _setup_dnd(self):
        self._attach_drop_target(self.output_dir_entry)
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_id_drop)
        self.id_textview.add_controller(target)

    def _attach_drop_target(self, entry):
        target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        target.connect("drop", self._on_output_drop, entry)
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
                    self._append_log(
                        f"[SmartFetch] Error reading dropped file '{path}': {exc}"
                    )
        if not parts:
            return False
        self.id_textview.get_buffer().set_text("\n".join(parts))
        self._append_log(f"[SmartFetch] Loaded {len(parts)} ID list file(s) by drag and drop.")
        return True

    def _on_output_drop(self, target, value, x, y, entry):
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
            entry.set_text(path)
        elif os.path.isfile(path):
            entry.set_text(os.path.dirname(path))
        else:
            return False
        return True

    # ---------- Options ----------
    def _on_options_clicked(self, btn):
        dialog = Gtk.Dialog(
            title="NCBI Options", transient_for=self.window, modal=True
        )
        dialog.add_button("Cancel", Gtk.ResponseType.CANCEL)
        dialog.add_button("Save", Gtk.ResponseType.OK)
        area = dialog.get_content_area()
        area.set_spacing(8)
        area.set_margin_top(12)
        area.set_margin_bottom(12)
        area.set_margin_start(12)
        area.set_margin_end(12)

        grid = Gtk.Grid(column_spacing=8, row_spacing=8)
        area.append(grid)

        email_entry = Gtk.Entry(hexpand=True)
        email_entry.set_text(str(config.settings.get("ncbi_email", "")))
        api_entry = Gtk.Entry(hexpand=True)
        api_entry.set_text(str(config.settings.get("ncbi_api_key", "")))
        api_entry.set_tooltip_text("Optional NCBI API key; stored locally in the GNtools config.")
        max_entry = Gtk.Entry(width_chars=8)
        max_entry.set_text(str(config.settings.get("smart_max_records", 10)))

        grid.attach(Gtk.Label(label="NCBI email:", xalign=0), 0, 0, 1, 1)
        grid.attach(email_entry, 1, 0, 1, 1)
        grid.attach(Gtk.Label(label="NCBI API key:", xalign=0), 0, 1, 1, 1)
        grid.attach(api_entry, 1, 1, 1, 1)
        grid.attach(Gtk.Label(label="Max records per ID:", xalign=0), 0, 2, 1, 1)
        grid.attach(max_entry, 1, 2, 1, 1)

        note = Gtk.Label(
            label="Email and API key are optional and are used for all NCBI fetch pages. "
            "Max records per ID limits linked records fetched for one input ID.",
            xalign=0,
            wrap=True,
        )
        note.add_css_class("dim-label")
        area.append(note)

        def on_response(dlg, response):
            if response == Gtk.ResponseType.OK:
                raw = max_entry.get_text().strip()
                try:
                    max_records = int(raw)
                    if max_records <= 0:
                        raise ValueError
                except ValueError:
                    self._append_log(
                        f"[SmartFetch] Options error: Max records per ID must be a positive integer, got {raw!r}."
                    )
                    dlg.close()
                    return
                config.settings["ncbi_email"] = email_entry.get_text().strip()
                config.settings["ncbi_api_key"] = api_entry.get_text().strip()
                config.settings["smart_max_records"] = max_records
                try:
                    config.save()
                except Exception as exc:
                    self._append_log(f"[SmartFetch] Options error: could not save config: {exc}")
                else:
                    self._append_log(
                        f"[SmartFetch] Options saved (max records per ID: {max_records})."
                    )
            dlg.close()

        dialog.connect("response", on_response)
        dialog.present()

    # ---------- Helpers ----------
    def _selected_target(self):
        index = self.target_db_dropdown.get_selected()
        if index < 0 or index >= len(_TARGET_DBS):
            index = 0
        return _TARGET_DBS[index]

    def _selected_format(self):
        index = self.format_dropdown.get_selected()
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
            self._append_log("[SmartFetch] Error: The mixed ID list is empty.")
            return
        if duplicates:
            self._append_log(f"[SmartFetch] Dropped {duplicates} duplicate ID(s).")

        output_dir = self.output_dir_entry.get_text().strip()
        if not output_dir or not os.path.isdir(output_dir):
            self._append_log(
                f"[SmartFetch] Error: Output directory not found: {output_dir or '(not set)'}"
            )
            return
        target_db = self._selected_target()
        seq_format = self._selected_format()
        try:
            max_records = int(config.settings.get("smart_max_records", 10))
            if max_records <= 0:
                raise ValueError
        except (TypeError, ValueError):
            max_records = 10

        sequence_name = "smart_fetch.fa" if seq_format == "fasta" else "smart_fetch.gb"
        sequence_path = os.path.join(output_dir, sequence_name)
        report_path = os.path.join(output_dir, "smart_fetch_report.tsv")
        audit_path = os.path.join(output_dir, "smart_fetch_audit.txt")

        btn.set_sensitive(False)
        self.progress_bar.set_fraction(0.0)
        self._start_pulse()
        self._append_log(
            f"[SmartFetch] Starting: {len(ids)} ID(s), target={target_db}, "
            f"format={seq_format}, max_records={max_records} -> {output_dir}"
        )

        def run_task():
            handles = []
            try:
                seq_handle = open(sequence_path, "w", encoding="utf-8")
                report_handle = open(report_path, "w", encoding="utf-8")
                audit_handle = open(audit_path, "w", encoding="utf-8")
                handles = [seq_handle, report_handle, audit_handle]
                started = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
                run_header = (
                    "NCBI Smart Mixed-ID Sequence Fetch\n"
                    f"Started: {started}\n"
                    f"Input IDs: {len(ids)}\n"
                    f"Target DB: {target_db}\n"
                    f"Format: {seq_format}\n"
                    f"Max records per ID: {max_records}\n"
                )
                audit_handle.write(run_header)
                audit_handle.write("=" * 72 + "\n")
                report_header = (
                    "Input_ID\tDetected_Type\tSource_DB\tTarget_DB\tTarget_UIDs\t"
                    "Fetched_IDs\tRecords\tStatus\tMessage\n"
                )
                report_handle.write(report_header)
                report_lines = [report_header]
                display_limit = 1_000_000
                shown = len(report_header)
                truncated = False
                record_count = 0
                ok_ids = 0
                failed_ids = 0
                client = NcbiClient()

                for raw_id in ids:
                    try:
                        info, fetched = smart_fetch_one(
                            client,
                            raw_id,
                            target_db,
                            seq_format,
                            max_records=max_records,
                        )
                    except Exception as exc:
                        info = {
                            "input": raw_id,
                            "detected": "",
                            "source_db": "",
                            "target_uids": [],
                            "status": "ERROR",
                            "message": str(exc),
                            "queries": [],
                        }
                        fetched = ""
                    fetched_ids = info.get("fetched_ids", []) or []
                    if fetched:
                        seq_handle.write(fetched)
                        if not fetched.endswith("\n"):
                            seq_handle.write("\n")
                        record_count += len(fetched_ids)
                        ok_ids += 1
                    else:
                        failed_ids += 1

                    status = info.get("status", "UNKNOWN")
                    message = str(info.get("message", "")).replace("\t", " ").replace("\n", " ")
                    report_row = "\t".join(
                        [
                            str(info.get("input", raw_id)),
                            str(info.get("detected", "")),
                            str(info.get("source_db", "")),
                            target_db,
                            ";".join(str(uid) for uid in info.get("target_uids", [])),
                            ";".join(fetched_ids),
                            str(len(fetched_ids)),
                            status,
                            message,
                        ]
                    ) + "\n"
                    report_handle.write(report_row)
                    if shown < display_limit:
                        take = report_row[: display_limit - shown]
                        if len(take) < len(report_row):
                            truncated = True
                        report_lines.append(take)
                        shown += len(take)
                    else:
                        truncated = True

                    query_text = "; ".join(
                        f"{db}:{term}" for db, term in info.get("queries", [])
                    )
                    audit_handle.write(
                        f"[{datetime.datetime.now().strftime('%H:%M:%S')}] "
                        f"input={info.get('input', raw_id)} "
                        f"detected={info.get('detected', '')} "
                        f"source_db={info.get('source_db', '')} "
                        f"queries={query_text} "
                        f"target_uids={';'.join(str(uid) for uid in info.get('target_uids', []))} "
                        f"fetched_ids={';'.join(fetched_ids)} "
                        f"records={len(fetched_ids)} status={status} message={message}\n"
                    )
                    if fetched:
                        self._append_log(
                            f"[SmartFetch] {raw_id}: {status}, {len(fetched_ids)} record(s)"
                            + (f" ({', '.join(fetched_ids[:3])})" if fetched_ids else "")
                        )
                    else:
                        self._append_log(
                            f"[SmartFetch] {raw_id}: {status}"
                            + (f" - {message}" if message else "")
                        )

                finished = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
                audit_handle.write("=" * 72 + "\n")
                audit_handle.write(
                    f"Finished: {finished}\nRecords fetched: {record_count}\n"
                    f"IDs with records: {ok_ids}\nIDs without records: {failed_ids}\n"
                    f"Sequence file: {sequence_path}\nReport: {report_path}\n"
                )
                result_text = "".join(report_lines)
                if truncated:
                    result_text += (
                        "\n# ... Text Output truncated at 1,000,000 characters. "
                        "See smart_fetch_report.tsv for the full report. ...\n"
                    )
                message = (
                    f"[SmartFetch] Finished: {record_count} record(s) from {ok_ids} ID(s); "
                    f"{failed_ids} ID(s) produced no sequence.\n"
                    f"[SmartFetch] Files:\n  {sequence_path}\n  {report_path}\n  {audit_path}"
                )
                if record_count == 0:
                    message += "\n[SmartFetch] Warning: no sequences were fetched."
                return True, message, result_text
            except Exception as exc:
                return False, f"[SmartFetch] Error: {exc}", None
            finally:
                for handle in handles:
                    try:
                        handle.close()
                    except Exception:
                        pass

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
