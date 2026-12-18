# rpkm_tpm_calculate.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Expression Calculate (RPKM/FPKM/TPM): normalise a counts matrix by gene
# length and library size.

import os

from gntools.tools.blast_xml_tables import _java_double_to_string


def _java_split(line):
    parts = line.split("\t")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def _is_number(text):
    try:
        float(text)
        return True
    except (TypeError, ValueError):
        return False


def _read_lengths(path, log):
    lengths = {}
    if not path or not os.path.isfile(path):
        raise ValueError(f"Gene length table not found: {path}")
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            info = _java_split(line)
            if len(info) < 2:
                log(f"[ExprCalc] Skip length line: [{line}] (<2 columns)")
                continue
            if not _is_number(info[1]):
                log(f"[ExprCalc] Skip length line: [{line}] (no length)")
                continue
            try:
                lengths[info[0]] = float(info[1])
            except ValueError:
                log(f"[ExprCalc] Skip length line: [{line}] (bad length)")
    if not lengths:
        raise ValueError(
            "Gene length info is empty. Check that the delimiter is a tab."
        )
    return lengths


def calculate_expression(counts_path, length_path, out_path, mode="RPKM",
                         log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(counts_path):
        raise ValueError(f"Counts table not found: {counts_path}")
    if mode not in ("RPKM", "TPM"):
        raise ValueError(f"Unsupported mode: {mode}")
    lengths = _read_lengths(length_path, log)
    with open(counts_path, "r", encoding="utf-8",
              errors="replace") as handle:
        header = handle.readline().rstrip("\r\n")
        header_cols = _java_split(header)
        sample_num = len(header_cols) - 1
        if sample_num < 1:
            raise ValueError("The counts table needs at least one sample.")
        rows = []
        for line in handle:
            line = line.rstrip("\r\n")
            info = _java_split(line)
            if len(info) < 2:
                log(f"[ExprCalc] Skip counts line: [{line}] (<2 columns)")
                continue
            if len(info) - 1 < sample_num:
                raise ValueError(
                    f"Row has {len(info) - 1} sample value(s), expected "
                    f"{sample_num}: {info[0]}"
                )
            try:
                values = [float(info[index]) for index in range(1,
                                                                sample_num + 1)]
            except ValueError:
                raise ValueError(
                    f"Non-numeric count for gene {info[0]}"
                ) from None
            rows.append((info[0], values))
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(header + "\n")
        if mode == "RPKM":
            library = [0.0] * sample_num
            for _name, values in rows:
                for index, value in enumerate(values):
                    library[index] += value
            skipped = 0
            for name, values in rows:
                gene_length = lengths.get(name)
                if gene_length is None:
                    log(f"[ExprCalc] No length for gene {name}; skipped")
                    skipped += 1
                    continue
                outputs = []
                for index, value in enumerate(values):
                    outputs.append(
                        value / (library[index] / 1_000_000.0)
                        / (gene_length / 1000.0)
                    )
                writer.write(name + "\t"
                             + "\t".join(_java_double_to_string(value)
                                         for value in outputs) + "\n")
        else:
            library = [0.0] * sample_num
            normalized = []
            for name, values in rows:
                gene_length = lengths.get(name)
                if gene_length is None or gene_length == 0:
                    log(f"[ExprCalc] No usable length for gene {name}; "
                        "skipped")
                    continue
                scaled = [value / (gene_length / 1000.0) for value in values]
                for index, value in enumerate(scaled):
                    library[index] += value
                normalized.append((name, scaled))
            for name, scaled in normalized:
                outputs = [
                    value / (library[index] / 1_000_000.0)
                    for index, value in enumerate(scaled)
                ]
                writer.write(name + "\t"
                             + "\t".join(_java_double_to_string(value)
                                         for value in outputs) + "\n")
    log(f"[ExprCalc] {mode}: {len(rows)} gene(s), {sample_num} sample(s)")
    log(f"[ExprCalc] Wrote {out_path}")
    return {
        "out_path": out_path,
        "mode": mode,
        "genes": len(rows),
        "samples": sample_num,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class RpkmTpmController(GxfPageController):
    def setup(self):
        self.counts_entry = self.builder.get_object("counts_entry")
        self.counts_btn = self.builder.get_object("counts_btn")
        self.length_entry = self.builder.get_object("length_entry")
        self.length_btn = self.builder.get_object("length_btn")
        self.mode_combo = self.builder.get_object("mode_combo")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.counts_btn, self.counts_entry, self.window,
            mode="open", title="Select Counts Table",
        )
        bind_file_chooser(
            self.length_btn, self.length_entry, self.window,
            mode="open", title="Select Gene Length Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Expression Table",
        )
        self.mode_combo.append_text("RPKM / FPKM")
        self.mode_combo.append_text("TPM")
        self.mode_combo.set_active(0)
        for entry in (self.counts_entry, self.length_entry,
                      self.output_entry):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, _target, value, _x, _y, entry):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files:
            return False
        path = files[0].get_path()
        if path:
            entry.set_text(path)
            return True
        return False

    def _on_run_clicked(self, _button):
        counts = self.counts_entry.get_text().strip()
        lengths = self.length_entry.get_text().strip()
        if not counts or not os.path.isfile(counts):
            self._append_log("[ExprCalc] Error: select a counts table.")
            return
        if not lengths or not os.path.isfile(lengths):
            self._append_log(
                "[ExprCalc] Error: select a gene length table."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(counts) or "."
            output = os.path.join(directory, "Expression_Normalized.tab")
        active = self.mode_combo.get_active()
        mode = "TPM" if active == 1 else "RPKM"
        self._append_log(f"[ExprCalc] Calculating {mode} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[ExprCalc] Error: {error}")
                self._set_result(
                    f"# Expression Calculate ({mode})\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ExprCalc] Done.")
            self._set_result(
                f"# Expression Calculate ({stats['mode']})\n"
                f"Genes: {stats['genes']}\n"
                f"Samples: {stats['samples']}\n"
                f"Output: {stats['out_path']}\n"
            )

        self.run_in_background(
            lambda: calculate_expression(
                counts, lengths, output, mode, log=self._append_log
            ),
            done,
        )
