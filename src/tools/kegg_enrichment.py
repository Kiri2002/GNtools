# kegg_enrichment.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# KEGG Enrichment Analyse: hypergeometric enrichment of a selected gene set
# against KEGG pathway annotations fetched from the KEGG REST API.

import os
import urllib.parse
import urllib.request

from gntools.tools.blast_xml_tables import _java_double_to_string
from gntools.tools.go_enrichment import GoEnrichment
from gntools.tools.simple_enrich import _hypergeom_pvalue

_BASE = "https://rest.kegg.jp"
_USER_AGENT = "GNtools/0.1 (KEGG enrichment)"


def _fetch(path, timeout=120):
    request = urllib.request.Request(
        _BASE + path, headers={"User-Agent": _USER_AGENT}
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8", "replace")


def fetch_kegg_annotations(organism, log=None, timeout=120):
    """Returns (gene2pathways, pathway2genes, pathway_names) for an organism."""
    if log is None:
        log = lambda message: None  # noqa: E731
    organism = organism.strip()
    if not organism:
        raise ValueError("A KEGG organism code is required (for example ath).")
    log(f"[KEGGEnrich] Fetching gene-pathway links for {organism} ...")
    links = _fetch(f"/link/pathway/{urllib.parse.quote(organism)}", timeout)
    gene2pathways = {}
    pathway2genes = {}
    for line in links.splitlines():
        columns = line.split("\t")
        if len(columns) < 2:
            continue
        gene, pathway = columns[0].strip(), columns[1].strip()
        if pathway.startswith("path:"):
            pathway = pathway[5:]
        gene2pathways.setdefault(gene, set()).add(pathway)
        pathway2genes.setdefault(pathway, set()).add(gene)
    if not gene2pathways:
        raise ValueError(
            f"No KEGG pathway links were returned for organism {organism!r}. "
            "Check the KEGG organism code."
        )
    log(
        f"[KEGGEnrich] {len(gene2pathways)} genes, "
        f"{len(pathway2genes)} pathways."
    )
    names = {}
    try:
        listing = _fetch(f"/list/pathway/{urllib.parse.quote(organism)}", timeout)
        for line in listing.splitlines():
            columns = line.split("\t")
            if len(columns) < 2:
                continue
            pathway = columns[0].strip()
            if pathway.startswith("path:"):
                pathway = pathway[5:]
            names[pathway] = columns[1].strip()
    except Exception as error:  # names are cosmetic; links are essential
        log(f"[KEGGEnrich] Warning: pathway names unavailable ({error})")
    return gene2pathways, pathway2genes, names


def _normalize_ids(ids, organism):
    normalized = set()
    for value in ids:
        value = value.strip()
        if not value:
            continue
        if ":" not in value:
            value = organism + ":" + value
        normalized.add(value)
    return normalized


def kegg_enrichment(organism, selection_ids, background_ids=None,
                    out_path=None, log=None):
    """Enriches selected genes against KEGG pathways of one organism."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not selection_ids:
        raise ValueError("The selection gene list is empty.")
    gene2pathways, pathway2genes, names = fetch_kegg_annotations(
        organism, log=log
    )
    selected = _normalize_ids(selection_ids, organism) & set(gene2pathways)
    if background_ids:
        background = _normalize_ids(background_ids, organism) & set(
            gene2pathways
        )
        if not background:
            raise ValueError("No background gene is annotated in KEGG.")
    else:
        background = set(gene2pathways)
    log(
        f"[KEGGEnrich] Selection: {len(selected)} annotated genes; "
        f"background: {len(background)} genes."
    )
    if not selected:
        raise ValueError(
            "None of the selected genes has a KEGG pathway annotation for "
            f"{organism}."
        )

    rows = []
    for pathway in pathway2genes:
        members = pathway2genes[pathway] & background
        if not members:
            continue
        hits = members & selected
        if not hits:
            continue
        p_value = _hypergeom_pvalue(
            len(hits), len(background), len(members), len(selected)
        )
        rows.append({
            "pathway": pathway,
            "name": names.get(pathway, pathway),
            "hits": len(hits),
            "pathway_size": len(members),
            "selection_size": len(selected),
            "background_size": len(background),
            "p_value": p_value,
            "genes": sorted(hits),
        })
    if not rows:
        raise ValueError("No pathway is enriched in the selected gene set.")
    rows.sort(key=lambda row: (row["p_value"], row["pathway"]))
    adjusted = GoEnrichment._padjust([row["p_value"] for row in rows])
    for row, padj in zip(rows, adjusted):
        row["padjust"] = padj
    if out_path in (None, ""):
        out_path = os.path.join(
            os.path.expanduser("~"), f"KEGG.{organism}.enrichment.xls"
        )
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(
            "Pathway_ID\tPathway_Name\tHitsGenesCountsInSelectedSet\t"
            "HitsGenesInBackground\tAllGenesCountsInSelectedSet\t"
            "AllGenesCountsInBackground\tP_value\t"
            "corrected p-value(BH method)\tGenes\n"
        )
        for row in rows:
            writer.write(
                f"{row['pathway']}\t{row['name']}\t{row['hits']}\t"
                f"{row['pathway_size']}\t{row['selection_size']}\t"
                f"{row['background_size']}\t"
                f"{_java_double_to_string(row['p_value'])}\t"
                f"{_java_double_to_string(row['padjust'])}\t"
                f"{','.join(row['genes'])}\n"
            )
    log(f"[KEGGEnrich] Wrote {len(rows)} pathway(s) to {out_path}")
    return {
        "out_path": out_path,
        "pathways": len(rows),
        "selection": len(selected),
        "background": len(background),
        "organism": organism,
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class KeggEnrichmentController(GxfPageController):
    def setup(self):
        self.organism_entry = self.builder.get_object("organism_entry")
        self.selection_view = self.builder.get_object("selection_textview")
        self.background_view = self.builder.get_object("background_textview")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save KEGG Enrichment Table",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _lines(self, view):
        buffer = view.get_buffer()
        text = buffer.get_text(
            buffer.get_start_iter(), buffer.get_end_iter(), True
        )
        return [line.strip() for line in text.splitlines() if line.strip()]

    def _on_run_clicked(self, btn):
        organism = self.organism_entry.get_text().strip()
        if not organism:
            self._append_log("[KEGGEnrich] Error: set a KEGG organism code.")
            return
        selection = self._lines(self.selection_view)
        if not selection:
            self._append_log("[KEGGEnrich] Error: the selection list is empty.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            output = os.path.join(
                os.path.expanduser("~"),
                f"KEGG.{organism}.enrichment.xls",
            )
        self._append_log(
            f"[KEGGEnrich] Starting: {len(selection)} gene(s), organism "
            f"{organism} -> {output}"
        )

        def done(stats, error):
            if error is not None:
                self._append_log(f"[KEGGEnrich] Error: {error}")
                self._set_result(f"# KEGG Enrichment Analyse\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[KEGGEnrich] Done: {stats['pathways']} pathway(s)."
            )
            preview = ""
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(200000)
            except OSError:
                pass
            self._set_result(
                "# KEGG Enrichment Analyse\n"
                f"Organism: {stats['organism']}\n"
                f"Annotated selection: {stats['selection']}\n"
                f"Background genes: {stats['background']}\n"
                f"Enriched pathways: {stats['pathways']}\n"
                f"Output: {stats['out_path']}\n"
                "\n" + preview
            )

        background = self._lines(self.background_view) or None
        self.run_in_background(
            lambda: kegg_enrichment(
                organism, selection, background_ids=background,
                out_path=output, log=self._append_log,
            ),
            done,
        )
