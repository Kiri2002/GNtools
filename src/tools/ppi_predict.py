# ppi_predict.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# PPI Predict: transfer a subject-species protein interaction network to a
# query species through reciprocal best hits.

import os

from gntools.tools.blast_wrappers import reciprocal_blast


def _fasta_ids(path):
    identifiers = set()
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                identifiers.add(line[1:].split()[0])
    return identifiers


def ppi_predict(query_pep, subject_pep, relationship, out_dir, min_score=900,
                threads=4, use_diamond=False, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    for label, path in (("query protein FASTA", query_pep),
                        ("subject protein FASTA", subject_pep),
                        ("relationship table", relationship)):
        if not os.path.isfile(path):
            raise ValueError(f"{label} not found: {path}")
    if not os.path.isdir(out_dir):
        if os.path.exists(out_dir):
            raise ValueError(f"Working directory is not a directory: {out_dir}")
        os.makedirs(out_dir, exist_ok=True)

    subject_ids = _fasta_ids(subject_pep)
    filtered = []
    skipped = 0
    with open(relationship, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            text = line.rstrip("\r\n")
            if not text.strip() or text.startswith("protein1"):
                continue
            columns = text.split()
            if len(columns) < 2:
                continue
            try:
                score = int(float(columns[-1]))
            except ValueError:
                skipped += 1
                continue
            if score < int(min_score):
                continue
            if columns[0] not in subject_ids or columns[1] not in subject_ids:
                continue
            filtered.append(columns)
    if skipped:
        log(f"[PPI] Skipped {skipped} row(s) with a non-numeric score")
    if not filtered:
        raise ValueError(
            "No relationship passed the score filter; check that protein IDs "
            "match the subject FASTA (and lower the minimum score)."
        )
    subject_name = os.path.basename(subject_pep)
    filtered_path = os.path.join(out_dir, subject_name + ".filteredDb")
    with open(filtered_path, "w", encoding="utf-8", newline="\n") as writer:
        for columns in filtered:
            writer.write("\t".join(columns) + "\n")
    log(f"[PPI] {len(filtered)} relationship row(s) pass the score filter")

    prefix = os.path.join(out_dir, "TBtools5599187596209721314RBH")
    reciprocal = reciprocal_blast(
        query_pep, subject_pep, prefix, threads=threads, evalue="1e-5",
        min_identity="0", min_weighted_coverage="0.33", retain_best_hit="5",
        use_diamond=use_diamond, clean_tmp=True, log=log,
    )
    if reciprocal["status"] != "SUCCESS":
        return reciprocal
    mapping_table = reciprocal["mapping_table"]
    query_name = os.path.basename(query_pep)
    out_prefix = os.path.join(out_dir, f"{query_name}.vs.{subject_name}")

    # Transfer quality tiers: first-seen query wins, levels in fixed order.
    confidence_path = out_prefix + ".mapping.confidence"
    quality_order = ("Excellent", "Good", "Average", "Fair", "Poor")
    with open(mapping_table, "r", encoding="utf-8") as reader:
        mapping_lines = reader.read().splitlines()
    confidence_rows = []
    seen = set()
    for level in quality_order:
        for line in mapping_lines:
            columns = line.split("\t")
            if not columns or columns[0] == "Query_ID" or len(columns) < 6:
                continue
            if columns[5] == "Hit":
                if columns[1] == "1" and columns[3] == "1":
                    flag = "Excellent"
                elif columns[1] == "1":
                    flag = "Good"
                elif columns[3] == "1":
                    flag = "Average"
                else:
                    flag = "Fair"
            else:
                flag = "Poor"
            if flag != level or columns[0] in seen:
                continue
            seen.add(columns[0])
            confidence_rows.append((columns[0], columns[2], flag))
    with open(confidence_path, "w", encoding="utf-8", newline="\n") as writer:
        for query_id, subject_id, flag in confidence_rows:
            writer.write(f"{query_id}\t{subject_id}\t{flag}\n")
    log(f"[PPI] {len(confidence_rows)} protein mapping(s) with confidence")

    subject_to_query = {}
    for query_id, subject_id, flag in confidence_rows:
        subject_to_query.setdefault(subject_id, []).append(
            f"{query_id}:{flag}"
        )
    ppi_path = out_prefix + ".PPI.prediction.tab"
    pairs = 0
    with open(ppi_path, "w", encoding="utf-8", newline="\n") as writer:
        for columns in filtered:
            if columns[0] not in subject_to_query:
                continue
            if columns[1] not in subject_to_query:
                continue
            for first in subject_to_query[columns[0]]:
                for second in subject_to_query[columns[1]]:
                    row = list(columns)
                    row[0] = first
                    row[1] = second
                    writer.write("\t".join(row) + "\n")
                    pairs += 1
    log(f"[PPI] Wrote {pairs} predicted interaction(s)")
    log(f"[PPI] Wrote {ppi_path}")
    return {
        "status": "SUCCESS",
        "filtered_path": filtered_path,
        "confidence_path": confidence_path,
        "ppi_path": ppi_path,
        "filtered_rows": len(filtered),
        "mapping_rows": len(confidence_rows),
        "ppi_pairs": pairs,
        "reciprocal": reciprocal,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class PpiPredictController(GxfPageController):
    def setup(self):
        for name in ("query_entry", "subject_entry", "relation_entry",
                     "out_dir_entry"):
            setattr(self, name, self.builder.get_object(name))
        for name in ("query_btn", "subject_btn", "relation_btn", "out_dir_btn"):
            setattr(self, name, self.builder.get_object(name))
        self.score_spin = self.builder.get_object("score_spin")
        self.threads_spin = self.builder.get_object("threads_spin")
        self.diamond_check = self.builder.get_object("diamond_check")
        bind_file_chooser(self.query_btn, self.query_entry, self.window,
                          mode="open", title="Select Query Protein FASTA")
        bind_file_chooser(self.subject_btn, self.subject_entry, self.window,
                          mode="open", title="Select Subject Protein FASTA")
        bind_file_chooser(self.relation_btn, self.relation_entry, self.window,
                          mode="open", title="Select Relationship Table")
        bind_file_chooser(self.out_dir_btn, self.out_dir_entry, self.window,
                          mode="folder", title="Select Working Directory")
        for entry in (self.query_entry, self.subject_entry,
                      self.relation_entry, self.out_dir_entry):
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
        paths = [self.query_entry.get_text().strip(),
                 self.subject_entry.get_text().strip(),
                 self.relation_entry.get_text().strip()]
        for path in paths:
            if not path or not os.path.isfile(path):
                self._append_log(
                    "[PPI] Error: select query/subject FASTA and the "
                    "relationship table."
                )
                return
        out_dir = self.out_dir_entry.get_text().strip()
        if not out_dir or not os.path.isdir(out_dir):
            self._append_log("[PPI] Error: select an existing working "
                             "directory.")
            return
        self._append_log("[PPI] Running reciprocal BLAST ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[PPI] Error: {error}")
                self._set_result(f"# PPI Predict\n\nError:\n{error}\n")
                return
            self._append_log("[PPI] Done.")
            self._set_result(
                "# PPI Predict\n"
                f"Filtered relationships: {stats['filtered_rows']}\n"
                f"Protein mappings: {stats['mapping_rows']}\n"
                f"Predicted interactions: {stats['ppi_pairs']}\n"
                f"Filtered DB: {stats['filtered_path']}\n"
                f"Confidence: {stats['confidence_path']}\n"
                f"Predictions: {stats['ppi_path']}\n"
            )

        self.run_in_background(
            lambda: ppi_predict(
                paths[0], paths[1], paths[2], out_dir,
                min_score=int(self.score_spin.get_value()),
                threads=int(self.threads_spin.get_value()),
                use_diamond=self.diamond_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
