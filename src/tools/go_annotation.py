# go_annotation.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GO Annotation: maps BLAST XML hits to NCBI IDs and then to GO terms through
# a PIR idmapping database (TBtools GoAnnoPipe port).

import gzip
import os
import re

from gntools.tools.blast_xml_tables import xml_to_table

_GI_PATTERN = re.compile(r"\S+?\|(\S+?)\|")


def _open_text(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8", errors="replace")
    return open(path, mode, encoding="utf-8", errors="replace")


def format_idmapping_db(in_path, out_path, log=None):
    """Builds the compressed `ids<TAB>GO terms` database used by GO mapping."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_path):
        raise ValueError(f"idmapping database not found: {in_path}")
    count = 0
    with _open_text(in_path, "rt") as reader, \
            gzip.open(out_path, "wt", encoding="utf-8", newline="\n") as writer:
        for line in reader:
            line = line.rstrip("\n")
            if not line:
                continue
            info = line.split("\t")
            go = info[7] if len(info) > 7 else ""
            if not go:
                continue
            parts = []
            if len(info) > 4 and info[4]:
                parts.append(info[4] + "; ")
            if info[0]:
                parts.append(info[0] + "; ")
            if len(info) > 3 and info[3]:
                parts.append(info[3] + "; ")
            if len(info) > 21 and info[21]:
                parts.append(re.sub(r"\s*-\s*", "", info[21]))
            mapping = "".join(parts)
            if not mapping:
                continue
            writer.write(mapping + "\t" + go + "\n")
            count += 1
    log(f"[GOAnno] Formatted idmapping database: {count} records -> {out_path}")
    return out_path


def _query2ncbi_ids(xml_path, min_cov, max_evalue, log):
    table_path = xml_path + ".TBtools.table"
    xml_to_table(xml_path, table_path, mode="tb", log=log)
    query2ids = {}
    with open(table_path, "r", encoding="utf-8", errors="replace") as reader:
        for line in reader:
            info = line.rstrip("\n").split("\t")
            if len(info) < 21 or info[0] == "Query_def":
                continue
            try:
                weight_cov = float(info[6])
                max_e = float(info[9])
            except ValueError:
                continue
            if weight_cov < min_cov or max_e > max_evalue:
                continue
            query = info[0]
            hit_id, hit_def, hit_acc = info[2], info[3], info[4]
            if hit_id.startswith("gnl|BL_ORD_ID"):
                all_ids = hit_def + " &gt;" + hit_acc
            else:
                all_ids = hit_id + " " + hit_def + " &gt;" + hit_acc
            bucket = query2ids.setdefault(query, set())
            for current in all_ids.split(" &gt;"):
                current = re.split(r"\s+", current)[0]
                if "|" in current:
                    for match in _GI_PATTERN.finditer(current):
                        bucket.add(match.group(1))
                else:
                    bucket.add(current)
    try:
        os.remove(table_path)
    except OSError:
        pass
    return query2ids


def _gi_to_go(db_path, wanted_ids, log):
    mapping = {}
    with gzip.open(db_path, "rt", encoding="utf-8", errors="replace") as reader:
        for line in reader:
            info = line.rstrip("\n").split("\t")
            if len(info) < 2:
                continue
            for ncbi_id in info[0].split("; "):
                if ncbi_id not in wanted_ids:
                    continue
                ids = mapping.setdefault(ncbi_id, set())
                for go in info[1].split("; "):
                    try:
                        value = int(go.split(":")[1] if go.startswith("GO:")
                                    else go)
                    except (IndexError, ValueError):
                        continue
                    ids.add(value)
    log(f"[GOAnno] GI-to-GO map: {len(mapping)} of {len(wanted_ids)} IDs mapped.")
    return mapping


def go_annotation(xml_path, idmapping_db, out_path, min_cov=0.33,
                  max_evalue="1e-5", log=None):
    """Writes `query<TAB>GO:0000001,GO:...` rows from a BLAST XML.

    ``idmapping_db`` may be a raw PIR idmapping file (plain or ``.gz``) or an
    already formatted ``.DB`` file produced by :func:`format_idmapping_db`.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(xml_path):
        raise ValueError(f"BLAST XML not found: {xml_path}")
    if not os.path.isfile(idmapping_db):
        raise ValueError(f"idmapping database not found: {idmapping_db}")
    db_path = idmapping_db
    if not str(db_path).endswith(".DB"):
        db_path = idmapping_db + ".DB"
        format_idmapping_db(idmapping_db, db_path, log=log)
    query2ids = _query2ncbi_ids(
        xml_path, float(min_cov), float(max_evalue), log
    )
    log(f"[GOAnno] Queries with hits: {len(query2ids)}")
    wanted = set()
    for ids in query2ids.values():
        wanted |= ids
    gi2go = _gi_to_go(db_path, wanted, log)
    rows = 0
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for query, ids in query2ids.items():
            terms = set()
            for ncbi_id in ids:
                terms |= gi2go.get(ncbi_id, set())
            if not terms:
                continue
            encoded = ",".join("GO:%07d" % term for term in sorted(terms))
            writer.write(query + "\t" + encoded + "\n")
            rows += 1
    log(f"[GOAnno] Wrote {rows} annotated queries to {out_path}")
    return {
        "out_path": out_path,
        "queries": len(query2ids),
        "annotated": rows,
        "db_path": db_path,
    }


def go_annotation_from_table(query2gi_path, idmapping_db, out_path, log=None):
    """Same mapping, but from a `query<TAB>id1,id2` table instead of XML."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(query2gi_path):
        raise ValueError(f"Query-to-GI table not found: {query2gi_path}")
    if not os.path.isfile(idmapping_db):
        raise ValueError(f"idmapping database not found: {idmapping_db}")
    db_path = idmapping_db
    if not str(db_path).endswith(".DB"):
        db_path = idmapping_db + ".DB"
        format_idmapping_db(idmapping_db, db_path, log=log)
    query2ids = {}
    with open(query2gi_path, "r", encoding="utf-8", errors="replace") as reader:
        for line in reader:
            info = line.rstrip("\n").split("\t")
            if len(info) < 2:
                continue
            query2ids.setdefault(info[0], set()).update(info[1].split(","))
    wanted = set()
    for ids in query2ids.values():
        wanted |= ids
    gi2go = _gi_to_go(db_path, wanted, log)
    rows = 0
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        for query, ids in query2ids.items():
            terms = set()
            for ncbi_id in ids:
                terms |= gi2go.get(ncbi_id, set())
            if not terms:
                continue
            encoded = ",".join("GO:%07d" % term for term in sorted(terms))
            writer.write(query + "\t" + encoded + "\n")
            rows += 1
    log(f"[GOAnno] Wrote {rows} annotated queries to {out_path}")
    return {
        "out_path": out_path,
        "queries": len(query2ids),
        "annotated": rows,
        "db_path": db_path,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import (  # noqa: E402
    apply_blast_defaults, evalue_text,
)
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GoAnnotationController(GxfPageController):
    def setup(self):
        self.xml_entry = self.builder.get_object("xml_entry")
        self.xml_btn = self.builder.get_object("xml_btn")
        self.table_entry = self.builder.get_object("query2gi_entry")
        self.table_btn = self.builder.get_object("query2gi_btn")
        self.db_entry = self.builder.get_object("idmapping_entry")
        self.db_btn = self.builder.get_object("idmapping_btn")
        self.min_cov_entry = self.builder.get_object("min_cov_entry")
        self.evalue_entry = self.builder.get_object("evalue_entry")
        apply_blast_defaults(self.evalue_entry)
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.format_check = self.builder.get_object("format_check")

        bind_file_chooser(
            self.xml_btn, self.xml_entry, self.window,
            mode="open", title="Select BLAST XML File",
        )
        bind_file_chooser(
            self.table_btn, self.table_entry, self.window,
            mode="open", title="Select Query to GI Table",
        )
        bind_file_chooser(
            self.db_btn, self.db_entry, self.window,
            mode="open", title="Select idmapping Database",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save GO Annotation Table",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        xml_path = self.xml_entry.get_text().strip()
        table_path = self.table_entry.get_text().strip()
        db_path = self.db_entry.get_text().strip()
        if not db_path or not os.path.isfile(db_path):
            self._append_log("[GOAnno] Error: idmapping database is required.")
            return
        use_xml = bool(xml_path) and os.path.isfile(xml_path)
        if not use_xml and not (table_path and os.path.isfile(table_path)):
            self._append_log(
                "[GOAnno] Error: set a BLAST XML file or a query-to-GI table."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            source = xml_path if use_xml else table_path
            output = os.path.join(
                os.path.dirname(source) or ".",
                os.path.basename(source) + ".TBtools.GOAnno.xls",
            )
        self._append_log(f"[GOAnno] Starting -> {output}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[GOAnno] Error: {error}")
                self._set_result(f"# GO Annotation\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[GOAnno] Done: {stats['annotated']} of "
                f"{stats['queries']} queries annotated."
            )
            preview = ""
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(200000)
            except OSError:
                pass
            self._set_result(
                "# GO Annotation\n"
                f"Queries with hits: {stats['queries']}\n"
                f"Annotated queries: {stats['annotated']}\n"
                f"Output: {stats['out_path']}\n"
                f"idmapping DB: {stats['db_path']}\n"
                "\n" + preview
            )

        min_cov = self.min_cov_entry.get_text().strip() or "0.33"
        max_e = evalue_text(self.evalue_entry)
        if use_xml:
            work = lambda: go_annotation(
                xml_path, db_path, output, min_cov=min_cov,
                max_evalue=max_e, log=self._append_log,
            )
        else:
            work = lambda: go_annotation_from_table(
                table_path, db_path, output, log=self._append_log,
            )
        self.run_in_background(work, done)
