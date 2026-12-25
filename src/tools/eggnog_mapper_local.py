# eggnog_mapper_local.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Standalone local eggNOG-mapper runner (GO & KEGG / Common Tools).

import os

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.config import config  # noqa: E402
from gntools.tools.blast_defaults import max_threads, run_cancellable  # noqa: E402
from gntools.tools.eggnog_helper import eggnog_helper  # noqa: E402
from gntools.tools.go_annotation import (  # noqa: E402
    GoAnnotationController,
    find_emapper_executable,
    run_eggnog_annotation,
)
from gntools.tools.widgets import bind_file_chooser  # noqa: E402

_RESULT_PREVIEW_LIMIT = 200000


class EggnogMapperLocalController(GoAnnotationController):
    """Runs the local eggNOG-mapper with a prefix and optional Helper parse."""

    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")
        self.output_prefix_entry = self.builder.get_object(
            "output_prefix_entry"
        )
        self.cpu_spin = self.builder.get_object("cpu_spin")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        self.auto_parse_check = self.builder.get_object("auto_parse_check")
        self.db_dir_entry = self.builder.get_object("db_dir_entry")
        self.db_dir_btn = self.builder.get_object("db_dir_btn")
        self.install_btn = self.builder.get_object("install_db_button")
        self.check_status_btn = self.builder.get_object("check_status_button")
        self.mapper_status_label = self.builder.get_object(
            "mapper_status_label"
        )
        self.db_status_label = self.builder.get_object("db_status_label")
        self.db_version_label = self.builder.get_object("db_version_label")
        self.latest_label = self.builder.get_object("latest_label")
        self.stop_btn = self.builder.get_object("stop_button")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Protein FASTA",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        bind_file_chooser(
            self.db_dir_btn, self.db_dir_entry, self.window,
            mode="folder", title="Select eggNOG Database Folder",
        )
        self._auto_output_dir = ""
        self._updating_output = False
        self._status_generation = 0
        self._status_timeout_id = None

        self.input_entry.connect("changed", self._on_input_changed)
        self.output_dir_entry.connect(
            "changed", self._on_output_dir_changed
        )
        self.db_dir_entry.connect("changed", self._on_db_dir_changed)
        self.install_btn.connect("clicked", self._on_install_clicked)
        self.check_status_btn.connect("clicked", self._on_check_status_clicked)
        self.run_btn.connect("clicked", self._on_run_clicked)
        self._setup_dnd()

        self.cpu_spin.set_value(max_threads())
        self.db_dir_entry.set_text(str(config.eggnog_db_dir))
        self._refresh_status_async(include_remote=True)

    # ---------- drag and drop ----------
    def _setup_dnd(self):
        input_target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        input_target.connect("drop", self._on_input_drop)
        self.input_entry.add_controller(input_target)

        output_target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        output_target.connect("drop", self._on_output_drop)
        self.output_dir_entry.add_controller(output_target)

    def _on_input_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path or os.path.isdir(path):
            return False
        self.input_entry.set_text(path)
        return True

    def _on_output_drop(self, target, value, x, y):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if not path:
            return False
        if not os.path.isdir(path):
            path = os.path.dirname(path)
        self.output_dir_entry.set_text(path)
        return True

    # ---------- automatic output directory ----------
    def _on_input_changed(self, _entry):
        input_path = self.input_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            return
        default_dir = os.path.dirname(
            os.path.abspath(os.path.expanduser(input_path))
        )
        current = self.output_dir_entry.get_text().strip()
        if not current or current == self._auto_output_dir:
            self._updating_output = True
            try:
                self.output_dir_entry.set_text(default_dir)
            finally:
                self._updating_output = False
            self._auto_output_dir = default_dir

    def _on_output_dir_changed(self, _entry):
        if self._updating_output:
            return
        self._auto_output_dir = ""

    # ---------- run ----------
    def _mapper_log(self, message):
        if message.startswith("[GOAnno]"):
            message = "[EggNOG]" + message[len("[GOAnno]"):]
        self._append_log(message)

    def _run_mapper(self, work, done):
        if self._busy:
            return
        for button in (self.install_btn, self.check_status_btn):
            if button is not None:
                button.set_sensitive(False)

        def wrapped_done(result, error):
            for button in (self.install_btn, self.check_status_btn):
                if button is not None:
                    button.set_sensitive(True)
            done(result, error)

        run_cancellable(self, work, wrapped_done)

    def _on_run_clicked(self, _button):
        if self._busy:
            return
        input_path = self.input_entry.get_text().strip()
        if not input_path or not os.path.isfile(input_path):
            self._append_log(
                "[EggNOG] Error: set a valid protein FASTA file."
            )
            return
        out_dir = self.output_dir_entry.get_text().strip()
        if not out_dir:
            out_dir = os.path.dirname(os.path.abspath(input_path)) or "."
        if os.path.exists(out_dir) and not os.path.isdir(out_dir):
            self._append_log(
                f"[EggNOG] Error: output path is a file: {out_dir}"
            )
            return
        prefix = self.output_prefix_entry.get_text().strip()
        if not prefix:
            self._append_log("[EggNOG] Error: set an output prefix (-o).")
            return
        if prefix != os.path.basename(prefix) or prefix in (".", ".."):
            self._append_log(
                "[EggNOG] Error: output prefix must be a file name, not a path."
            )
            return
        evalue_text = self.evalue_entry.get_text().strip() or "0.001"
        try:
            evalue = float(evalue_text)
        except ValueError:
            self._append_log(
                f"[EggNOG] Error: invalid E-value: {evalue_text}"
            )
            return
        if evalue <= 0:
            self._append_log("[EggNOG] Error: E-value must be greater than 0.")
            return
        cpu = int(self.cpu_spin.get_value())
        db_dir = os.path.abspath(
            os.path.expanduser(self.db_dir_entry.get_text().strip() or "")
        )
        if not db_dir or not os.path.isdir(db_dir):
            self._append_log(
                f"[EggNOG] Error: database folder not found: {db_dir}"
            )
            return
        emapper_bin = find_emapper_executable()
        if not emapper_bin:
            self._append_log(
                "[EggNOG] Error: eggNOG-mapper was not found. Expected "
                "~/Env/python/bio/bin/emapper.py or emapper.py on PATH."
            )
            return
        auto_parse = self.auto_parse_check.get_active()
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError as error:
            self._append_log(
                f"[EggNOG] Error: cannot create output directory: {error}"
            )
            return
        self._persist_db_dir(db_dir)
        output_base = os.path.join(out_dir, prefix)
        self._append_log(
            f"[EggNOG] Starting: {input_path} -> "
            f"{output_base}.emapper.annotations (CPU={cpu}, E-value={evalue})"
        )

        def work():
            mapper_stats = run_eggnog_annotation(
                input_path,
                output_base,
                ["tsv"],
                db_dir,
                emapper_bin,
                log=self._mapper_log,
                cpu=cpu,
                evalue=evalue,
            )
            helper_stats = None
            helper_error = None
            if auto_parse:
                try:
                    helper_stats = eggnog_helper(
                        mapper_stats["annotations_path"],
                        out_dir,
                        log=self._append_log,
                    )
                except Exception as exc:  # noqa: BLE001 - reported in Result
                    helper_error = str(exc)
            return {
                "mapper": mapper_stats,
                "helper": helper_stats,
                "helper_error": helper_error,
            }

        def done(result, error):
            if error is not None:
                self._append_log(f"[EggNOG] Error: {error}")
                self._set_result(
                    "# eggNOG-mapper (local)\n\n"
                    f"Error:\n{error}\n"
                )
                return
            mapper = result["mapper"]
            helper = result["helper"]
            helper_error = result["helper_error"]
            self._append_log(
                f"[EggNOG] Finished: {mapper.get('rows', 0)} annotated "
                f"query row(s) -> {mapper.get('annotations_path')}"
            )
            lines = [
                "# eggNOG-mapper (local)",
                f"Input: {input_path}",
                f"Input type: {mapper.get('input_type', 'Unknown')}",
                f"CPU threads: {cpu}",
                f"E-value: {evalue:g}",
            ]
            if mapper.get("translated"):
                lines.append(
                    f"Translated nucleotide/CDS records: "
                    f"{mapper['translated']} (standard genetic code table). "
                    "Translation may be incorrect; use protein FASTA for "
                    "reliable results."
                )
            if mapper.get("internal_stops"):
                lines.append(
                    "Internal stop codons replaced with X: "
                    f"{mapper['internal_stops']}"
                )
            lines.append(
                f"Database: {mapper.get('db_path')} "
                f"(version {mapper.get('db_version') or 'unknown'})"
            )
            if mapper.get("mapper_version"):
                lines.append(f"eggNOG-mapper: {mapper['mapper_version']}")
            lines.append(
                f"Output: {mapper.get('annotations_path')}"
            )
            lines.append(f"Annotation rows: {mapper.get('rows', 0)}")
            if helper is not None:
                lines.append(
                    f"Helper tables: {helper['records']} record(s)"
                )
                for name, path in helper["files"].items():
                    lines.append(f"  {name}: {path}")
            elif helper_error:
                lines.append(f"Helper tables failed: {helper_error}")
                self._append_log(
                    f"[EggNOG] Warning: Helper tables were not written: "
                    f"{helper_error}"
                )
            lines.append("")
            preview = ""
            preview_path = mapper.get("preview_path")
            if preview_path:
                try:
                    with open(
                        preview_path, "r", encoding="utf-8",
                        errors="replace",
                    ) as reader:
                        preview = reader.read(_RESULT_PREVIEW_LIMIT + 1)
                except OSError:
                    preview = ""
            if len(preview) > _RESULT_PREVIEW_LIMIT:
                preview = preview[:_RESULT_PREVIEW_LIMIT]
                preview += (
                    "\n[Preview truncated at 200000 characters; open the "
                    "output file for the full table.]"
                )
            self._set_result("\n".join(lines) + "\n\n" + preview)

        self._run_mapper(work, done)
