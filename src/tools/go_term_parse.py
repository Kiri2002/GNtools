# go_term_parse.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# GO Term Parse: expands a query-to-GO background file with the GO
# namespaces, names and ancestor terms from go-basic.obo and writes the
# gene-to-GO / GO-to-gene tables (TBtools GOtermParser port).

import os

from gntools.tools.go_enrichment import (
    GoEnrichment,
    GoLevelGetter,
    _iter_int_keys,
    _iter_str_keys,
    format_go_num,
    parse_obo,
)


def _term_text(database, go_num, log, tool="TermParse"):
    term = database.get(go_num)
    if term is None:
        log(
            f"[{tool}] Skip GO:{go_num:07d}: not present in the OBO file."
        )
        return None
    return term.namespace, term.name


def parse_go_terms(obo_path, query2go_path, out_dir, log=None):
    """Writes `<query2GO>.Parsed.Gene2Go.xls` and `<query2GO>.Parsed.Go2Gene.xls`."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(obo_path):
        raise ValueError(f"go-basic.obo file not found: {obo_path}")
    if not os.path.isfile(query2go_path):
        raise ValueError(f"query2GO file not found: {query2go_path}")
    os.makedirs(out_dir, exist_ok=True)

    log("[TermParse] Parsing GO obo database file ...")
    database = parse_obo(obo_path)
    level_getter = GoLevelGetter(database)
    enrichment = GoEnrichment(level_getter)
    log("[TermParse] Parsing query2GO background file ...")
    enrichment.read_gene2go(query2go_path, log=log)
    log("[TermParse] Propagating annotations to ancestors ...")
    enrichment.parse_all_go(log=log)

    prefix = os.path.join(out_dir, os.path.basename(query2go_path))
    gene2go_path = prefix + ".Parsed.Gene2Go.xls"
    go2gene_path = prefix + ".Parsed.Go2Gene.xls"

    gene_rows = 0
    with open(gene2go_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("GeneId\tGoId\tGoNameSpace\tGoName\n")
        for gene_id in _iter_str_keys(enrichment.parsed_gene2go):
            for go_num in _iter_int_keys(enrichment.parsed_gene2go[gene_id]):
                info = _term_text(database, go_num, log)
                if info is None:
                    continue
                namespace, name = info
                writer.write(
                    f"{gene_id}\t{format_go_num(go_num)}\t{namespace}\t"
                    f"{name}\t\n"
                )
                gene_rows += 1

    go_rows = 0
    with open(go2gene_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("GoId\tGoNameSpace\tGoName\tGeneId\n")
        for go_num in _iter_int_keys(enrichment.parsed_go2genes):
            info = _term_text(database, go_num, log)
            if info is None:
                continue
            namespace, name = info
            go_id = format_go_num(go_num)
            for gene_id in _iter_str_keys(enrichment.parsed_go2genes[go_num]):
                writer.write(f"{go_id}\t{namespace}\t{name}\t{gene_id}\n")
                go_rows += 1

    log(
        f"[TermParse] Wrote {gene_rows} gene-to-GO rows and {go_rows} "
        f"GO-to-gene rows."
    )
    return {
        "gene2go_path": gene2go_path,
        "go2gene_path": go2gene_path,
        "gene_rows": gene_rows,
        "go_rows": go_rows,
        "genes": len(enrichment.parsed_gene2go),
        "terms": len(enrichment.parsed_go2genes),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class GoTermParseController(GxfPageController):
    def setup(self):
        self.obo_entry = self.builder.get_object("obo_entry")
        self.obo_btn = self.builder.get_object("obo_btn")
        self.query2go_entry = self.builder.get_object("query2go_entry")
        self.query2go_btn = self.builder.get_object("query2go_btn")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")

        bind_file_chooser(
            self.obo_btn, self.obo_entry, self.window,
            mode="open", title="Select go-basic.obo File",
        )
        bind_file_chooser(
            self.query2go_btn, self.query2go_entry, self.window,
            mode="open", title="Select query2GO File",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        obo_path = self.obo_entry.get_text().strip()
        query2go = self.query2go_entry.get_text().strip()
        if not obo_path or not os.path.isfile(obo_path):
            self._append_log("[TermParse] Error: set a valid go-basic.obo file.")
            return
        if not query2go or not os.path.isfile(query2go):
            self._append_log("[TermParse] Error: set a valid query2GO file.")
            return
        out_dir = self.output_dir_entry.get_text().strip()
        if not out_dir:
            out_dir = os.path.dirname(query2go) or "."
        elif not os.path.isdir(out_dir):
            out_dir = os.path.dirname(out_dir) or "."
        self._append_log(f"[TermParse] Starting -> {out_dir}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[TermParse] Error: {error}")
                self._set_result(f"# GO Term Parse\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[TermParse] Done: {stats['genes']} genes, "
                f"{stats['terms']} terms."
            )
            preview = ""
            try:
                with open(stats["gene2go_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(100000)
            except OSError:
                pass
            self._set_result(
                "# GO Term Parse\n"
                f"Genes: {stats['genes']}\n"
                f"Terms: {stats['terms']}\n"
                f"Gene-to-GO rows: {stats['gene_rows']}\n"
                f"GO-to-gene rows: {stats['go_rows']}\n"
                f"Gene-to-GO table: {stats['gene2go_path']}\n"
                f"GO-to-gene table: {stats['go2gene_path']}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: parse_go_terms(
                obo_path, query2go, out_dir, log=self._append_log
            ),
            done,
        )
