# go_level_compare.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GO Level Compare: compares GO level counts between several query2GO files
# and draws a grouped bar chart (TBtools GoCompare).

import os
import tempfile

os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

from gntools.tools.go_enrichment import (
    GoEnrichment,
    GoLevelGetter,
    format_go_num,
    parse_obo,
)


def _level_rows(database, level_getter, enrichment, level):
    rows = []
    for go_num in enrichment.parsed_go2genes:
        if level_getter.get_level(go_num) != level:
            continue
        term = database.get(go_num)
        if term is None:
            continue
        rows.append((
            go_num, term.name, term.namespace,
            len(enrichment.parsed_go2genes[go_num]),
        ))
    return rows


def go_level_compare(obo_path, query2go_paths, labels, out_dir, level=2,
                     width=1200, height=400, log=None):
    """Compares level counts across files and writes a table plus a PNG."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(obo_path):
        raise ValueError(f"go-basic.obo file not found: {obo_path}")
    paths = [path.strip() for path in query2go_paths if path.strip()]
    labels = [label.strip() for label in labels if label.strip()]
    if not paths:
        raise ValueError("At least one query2GO file is required.")
    for path in paths:
        if not os.path.isfile(path):
            raise ValueError(f"query2GO file not found: {path}")
    if len(labels) != len(paths):
        raise ValueError(
            f"The number of labels ({len(labels)}) must match the number of "
            f"query2GO files ({len(paths)})."
        )
    try:
        level = int(level)
    except (TypeError, ValueError):
        raise ValueError("The GO level must be an integer.") from None
    if level < 1:
        raise ValueError("The GO level must be at least 1.")
    os.makedirs(out_dir, exist_ok=True)

    log("[LevelCompare] Parsing GO obo database file ...")
    database = parse_obo(obo_path)
    level_getter = GoLevelGetter(database)
    combined = []
    for path, label in zip(paths, labels):
        enrichment = GoEnrichment(level_getter)
        enrichment.read_gene2go(path, log=log)
        enrichment.parse_all_go(log=log)
        annotated = len(enrichment.parsed_gene2go)
        rows = _level_rows(database, level_getter, enrichment, level)
        for go_num, name, namespace, counts in rows:
            percent = (counts / annotated * 100.0) if annotated else 0.0
            combined.append(
                (namespace, counts, label, name, percent, annotated, go_num)
            )
    combined.sort(key=lambda row: (row[0], row[1], row[2]))

    table_path = os.path.join(out_dir, f"GOcompare.at.Level.{level}.xls")
    with open(table_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(
            "GOid\tDescription\tClass\tCounts\tSpecies\tAnnotatedGeneCounts\n"
        )
        for namespace, counts, label, name, _percent, annotated, go_num in (
                combined
        ):
            writer.write(
                f"{format_go_num(go_num)}\t{name}\t{namespace}\t{counts}\t"
                f"{label}\t{annotated}\n"
            )
    log(f"[LevelCompare] Combined table: {table_path} ({len(combined)} rows)")

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {
        "molecular_function": "#1f77b4",
        "biological_process": "#2ca02c",
        "cellular_component": "#ff7f0e",
    }
    descriptions = []
    for row in combined:
        if row[3] not in descriptions:
            descriptions.append(row[3])
    species = []
    for row in combined:
        if row[2] not in species:
            species.append(row[2])
    positions = list(range(len(descriptions)))
    bar_width = 0.8 / max(1, len(species))
    figure, axes = plt.subplots(figsize=(max(6.0, width / 150.0),
                                        max(2.5, height / 150.0)))
    for index, label in enumerate(species):
        values = []
        for name in descriptions:
            value = 0.0
            for row in combined:
                row_label, row_name, percent = row[2], row[3], row[4]
                if row_label == label and row_name == name:
                    value = percent
                    break
            values.append(value)
        axes.bar(
            [position + index * bar_width for position in positions],
            values, width=bar_width, label=label,
            color=colors.get(label, None),
        )
    axes.set_xticks([position + 0.4 - bar_width / 2 for position in positions])
    axes.set_xticklabels(descriptions, rotation=90, fontsize=6)
    axes.set_ylabel("Percent of annotated genes")
    axes.set_title(f"GO Classification At Level {level}")
    axes.legend(fontsize=7, title="Species")
    figure.tight_layout()
    chart_path = os.path.join(out_dir, f"GOcompare.at.Level.{level}.png")
    figure.savefig(chart_path, dpi=150)
    plt.close(figure)
    log(f"[LevelCompare] Chart written: {chart_path}")
    return {
        "table_path": table_path,
        "chart_path": chart_path,
        "rows": len(combined),
        "files": len(paths),
        "level": level,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GoLevelCompareController(GxfPageController):
    def setup(self):
        self.obo_entry = self.builder.get_object("obo_entry")
        self.obo_btn = self.builder.get_object("obo_btn")
        self.files_view = self.builder.get_object("files_textview")
        self.add_file_btn = self.builder.get_object("add_file_btn")
        self.load_files_btn = self.builder.get_object("load_files_btn")
        self.labels_view = self.builder.get_object("labels_textview")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")
        self.level_spin = self.builder.get_object("level_spin")

        bind_file_chooser(
            self.obo_btn, self.obo_entry, self.window,
            mode="open", title="Select go-basic.obo File",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        self.add_file_btn.connect("clicked", self._on_add_file)
        self.load_files_btn.connect("clicked", self._on_load_files)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _append_line(self, view, text):
        buffer = view.get_buffer()
        end = buffer.get_end_iter()
        existing = buffer.get_text(
            buffer.get_start_iter(), end, True
        ).rstrip("\n")
        buffer.set_text((existing + "\n" + text).strip() if existing else text)

    def _on_add_file(self, btn):
        dialog = Gtk.FileDialog(title="Add query2GO File")
        dialog.open(self.window, None, self._on_file_selected)

    def _on_file_selected(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except Exception:
            return
        if file and file.get_path():
            self._append_line(self.files_view, file.get_path())

    def _on_load_files(self, btn):
        dialog = Gtk.FileDialog(title="Load query2GO File List")
        dialog.open(self.window, None, self._on_list_selected)

    def _on_list_selected(self, dialog, result):
        try:
            file = dialog.open_finish(result)
        except Exception:
            return
        if not file or not file.get_path():
            return
        try:
            with open(file.get_path(), "r", encoding="utf-8",
                      errors="replace") as reader:
                text = reader.read()
        except OSError as error:
            self._append_log(f"[LevelCompare] Error: {error}")
            return
        self.files_view.get_buffer().set_text(text.strip())

    def _on_run_clicked(self, btn):
        obo_path = self.obo_entry.get_text().strip()
        if not obo_path or not os.path.isfile(obo_path):
            self._append_log("[LevelCompare] Error: set a valid go-basic.obo.")
            return
        buffer = self.files_view.get_buffer()
        paths = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        ).splitlines()
        paths = [path.strip() for path in paths if path.strip()]
        if not paths:
            self._append_log("[LevelCompare] Error: add query2GO files.")
            return
        labels_buffer = self.labels_view.get_buffer()
        labels = labels_buffer.get_text(
            labels_buffer.get_start_iter(), labels_buffer.get_end_iter(), True
        ).splitlines()
        labels = [label.strip() for label in labels if label.strip()]
        if len(labels) != len(paths):
            self._append_log(
                f"[LevelCompare] Error: {len(labels)} labels for "
                f"{len(paths)} files."
            )
            return
        out_dir = self.output_dir_entry.get_text().strip()
        if not out_dir:
            out_dir = os.path.dirname(paths[0]) or "."
        self._append_log(f"[LevelCompare] Starting -> {out_dir}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[LevelCompare] Error: {error}")
                self._set_result(f"# GO Level Compare\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[LevelCompare] Done: {stats['files']} files, "
                f"{stats['rows']} rows."
            )
            preview = ""
            try:
                with open(stats["table_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(200000)
            except OSError:
                pass
            self._set_result(
                "# GO Level Compare\n"
                f"GO level: {stats['level']}\n"
                f"Files: {stats['files']}\n"
                f"Rows: {stats['rows']}\n"
                f"Table: {stats['table_path']}\n"
                f"Chart: {stats['chart_path']}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: go_level_compare(
                obo_path, paths, labels, out_dir,
                level=int(self.level_spin.get_value()),
                log=self._append_log,
            ),
            done,
        )
