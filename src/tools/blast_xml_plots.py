# blast_xml_plots.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# BLASTXML Visualization: alignment text view, dot-plot, NCBI-web-style
# alignment sketch and pileup graph built with matplotlib from BLAST XML.

import os
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

# Keep matplotlib's cache inside a writable temporary directory (the default
# ~/.config/matplotlib may be read-only under some sandboxes).
os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402


def _int(text, default=0):
    try:
        return int(text)
    except (TypeError, ValueError):
        return default


def _float(text, default=0.0):
    try:
        return float(text)
    except (TypeError, ValueError):
        return default


def load_blast_xml(xml_path):
    """Loads a BLAST XML into a list of iterations.

    Each iteration: {"query_def", "query_len", "hits":[
        {"def", "acc", "hsps":[{qstart,qend,sstart,send,evalue,bitscore,
                                pident,align_len,qseq,hseq,midline}]}]}
    """
    if not os.path.isfile(xml_path):
        raise ValueError(f"BLAST XML file not found: {xml_path}")
    try:
        root = ET.parse(xml_path).getroot()
    except ET.ParseError as error:
        raise ValueError(f"Invalid BLAST XML: {error}") from None
    iterations = []
    for iteration in root.iter("Iteration"):
        hits = []
        for hit in iteration.findall("Iteration_hits/Hit"):
            hsps = []
            for hsp in hit.findall("Hit_hsps/Hsp"):
                hsps.append({
                    "qstart": _int(hsp.findtext("Hsp_query-from")),
                    "qend": _int(hsp.findtext("Hsp_query-to")),
                    "sstart": _int(hsp.findtext("Hsp_hit-from")),
                    "send": _int(hsp.findtext("Hsp_hit-to")),
                    "evalue": hsp.findtext("Hsp_evalue") or "0",
                    "bitscore": _float(hsp.findtext("Hsp_bit-score")),
                    "pident": _float(hsp.findtext("Hsp_identity")),
                    "align_len": _int(hsp.findtext("Hsp_align-len")),
                    "qseq": hsp.findtext("Hsp_qseq") or "",
                    "hseq": hsp.findtext("Hsp_hseq") or "",
                    "midline": hsp.findtext("Hsp_midline") or "",
                })
            hits.append({
                "def": hit.findtext("Hit_def") or "",
                "acc": hit.findtext("Hit_accession") or "",
                "hsps": hsps,
            })
        iterations.append({
            "query_def": iteration.findtext("Iteration_query-def") or "",
            "query_len": _int(iteration.findtext("Iteration_query-len")),
            "hits": hits,
        })
    if not iterations:
        raise ValueError("The BLAST XML contains no Iteration records.")
    return iterations


def _hit_label(hit):
    accession = (hit["acc"] or "").strip()
    definition = (hit["def"] or "").strip()
    if accession in ("", "0"):
        return definition or "subject"
    return (accession + " " + definition).strip()


def _match_query(iterations, query):
    if not query:
        return iterations[0]
    for iteration in iterations:
        if query == iteration["query_def"] or query in iteration["query_def"]:
            return iteration
    raise ValueError(f"Query not found in the BLAST XML: {query}")


def _match_hit(iteration, hit):
    hits = [item for item in iteration["hits"] if item["hsps"]]
    if not hits:
        raise ValueError("The selected query has no HSPs.")
    if not hit:
        return hits[0]
    for item in hits:
        label = _hit_label(item)
        if hit == item["acc"] or hit in label:
            return item
    raise ValueError(f"Hit not found for the selected query: {hit}")


def _wrap(text, width=60):
    return [text[index:index + width]
            for index in range(0, len(text), width)]


def alignment_view(xml_path, out_text, query=None, hit=None, log=None):
    """Writes tab-free textual HSP alignments (all hits or a selection)."""
    if log is None:
        log = lambda message: None  # noqa: E731
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    chosen = _match_hit(iteration, hit)
    hits = [chosen] if hit else [item for item in iteration["hits"]
                                 if item["hsps"]]
    blocks = []
    for item in hits:
        label = _hit_label(item)
        blocks.append(f"Query: {iteration['query_def']}")
        blocks.append(f"Subject: {label}")
        blocks.append("")
        for index, hsp in enumerate(item["hsps"], 1):
            blocks.append(
                f"HSP {index}: query {hsp['qstart']}-{hsp['qend']}, "
                f"subject {hsp['sstart']}-{hsp['send']}, "
                f"E-value {hsp['evalue']}, bit score {hsp['bitscore']:.1f}"
            )
            for q_part, mid_part, s_part in zip(
                _wrap(hsp["qseq"]), _wrap(hsp["midline"]), _wrap(hsp["hseq"])
            ):
                blocks.append("Query  " + q_part)
                blocks.append("       " + mid_part)
                blocks.append("Sbjct  " + s_part)
                blocks.append("")
            blocks.append("-" * 70)
            blocks.append("")
    with open(out_text, "w", encoding="utf-8") as writer:
        writer.write("\n".join(blocks).rstrip("\n") + "\n")
    log(f"[BlastViz] Alignment view written for {len(hits)} hit(s).")
    return {"out_path": out_text, "hits": len(hits), "query": iteration["query_def"]}


def dot_plot(xml_path, out_png, query=None, hit=None, log=None):
    """Draws query position vs. subject position for every HSP of one hit."""
    if log is None:
        log = lambda message: None  # noqa: E731
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    chosen = _match_hit(iteration, hit)
    query_len = iteration["query_len"] or max(
        (hsp["qend"] for hsp in chosen["hsps"]), default=1
    )
    subject_len = max(
        (max(hsp["sstart"], hsp["send"]) for hsp in chosen["hsps"]), default=1
    )
    figure, axes = plt.subplots(figsize=(6, 6))
    for hsp in chosen["hsps"]:
        axes.plot(
            [hsp["qstart"], hsp["qend"]],
            [hsp["sstart"], hsp["send"]],
            linewidth=2.0, solid_capstyle="round",
        )
    axes.set_xlim(0, query_len * 1.02)
    axes.set_ylim(0, subject_len * 1.02)
    axes.set_xlabel(f"Query: {iteration['query_def']} (bp)")
    axes.set_ylabel(f"Subject: {_hit_label(chosen)}")
    axes.set_title(f"Dot-plot — {len(chosen['hsps'])} HSP(s)")
    axes.grid(True, alpha=0.3)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[BlastViz] Dot-plot written: {out_png}")
    return {"out_path": out_png, "hsps": len(chosen["hsps"])}


def ncbi_web_plot(xml_path, out_png, query=None, hit=None, log=None,
                  max_hits=20):
    """Draws a graphical summary in the style of the NCBI web BLAST plot."""
    if log is None:
        log = lambda message: None  # noqa: E731
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    hits = [item for item in iteration["hits"] if item["hsps"]]
    if hit:
        hits = [_match_hit(iteration, hit)]
    hits = hits[:max_hits]
    if not hits:
        raise ValueError("The selected query has no HSPs to plot.")
    query_len = iteration["query_len"] or max(
        (hsp["qend"] for item in hits for hsp in item["hsps"]), default=1
    )
    figure, axes = plt.subplots(
        figsize=(10, max(2.5, 0.45 * len(hits) + 1.2))
    )
    axes.set_xlim(0, query_len * 1.02)
    axes.set_ylim(-1, len(hits) + 0.5)
    for row, item in enumerate(hits):
        y = row + 0.2
        for hsp in item["hsps"]:
            start, end = sorted((hsp["qstart"], hsp["qend"]))
            color = "#d62728" if hsp["pident"] >= 90 else "#1f77b4"
            axes.add_patch(Rectangle(
                (start, y), max(1, end - start), 0.55,
                facecolor=color, edgecolor="black", linewidth=0.4,
            ))
    axes.set_yticks([row + 0.5 for row in range(len(hits))])
    axes.set_yticklabels(
        [(item["acc"] or item["def"])[:28] for item in hits], fontsize=7
    )
    # NCBI-style layout: first hit at the top and the query axis along the top.
    axes.invert_yaxis()
    axes.xaxis.tick_top()
    axes.xaxis.set_label_position("top")
    axes.set_xlabel(f"Query position: {iteration['query_def']} (bp)")
    axes.set_title("BLAST alignment summary")
    axes.grid(True, axis="x", alpha=0.3)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[BlastViz] Alignment summary written: {out_png}")
    return {"out_path": out_png, "hits": len(hits)}


def pileup_plot(xml_path, out_png, query=None, hit=None, log=None,
                max_hits=50):
    """Draws per-position coverage (number of hits) along the query."""
    if log is None:
        log = lambda message: None  # noqa: E731
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    hits = [item for item in iteration["hits"] if item["hsps"]]
    if hit:
        hits = [_match_hit(iteration, hit)]
    hits = hits[:max_hits]
    if not hits:
        raise ValueError("The selected query has no HSPs to plot.")
    query_len = iteration["query_len"] or max(
        (hsp["qend"] for item in hits for hsp in item["hsps"]), default=1
    )
    coverage = [0] * (query_len + 2)
    used = set()
    for item in hits:
        used.add(item["acc"] or item["def"])
        for hsp in item["hsps"]:
            start, end = sorted((hsp["qstart"], hsp["qend"]))
            for position in range(max(1, start), min(query_len, end) + 1):
                coverage[position] += 1
    figure, axes = plt.subplots(figsize=(10, 3.6))
    positions = list(range(1, query_len + 1))
    axes.fill_between(positions, [coverage[p] for p in positions],
                      step="mid", alpha=0.5)
    axes.plot(positions, [coverage[p] for p in positions], linewidth=1.0)
    axes.set_xlim(1, query_len)
    axes.set_xlabel(f"Query position: {iteration['query_def']} (bp)")
    axes.set_ylabel("Hit depth")
    axes.set_title(f"Pileup graph — {len(used)} hit(s)")
    axes.grid(True, alpha=0.3)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(f"[BlastViz] Pileup graph written: {out_png}")
    return {"out_path": out_png, "hits": len(used)}


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import head_lines  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class _BlastVizBase(GxfPageController):
    plot_func = None
    is_text = False
    open_png = False
    tool_label = "BlastViz"

    def setup(self):
        self.input_entry = self.builder.get_object("input_xml_entry")
        self.input_btn = self.builder.get_object("input_xml_btn")
        self.query_entry = self.builder.get_object("query_entry")
        self.hit_entry = self.builder.get_object("hit_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select BLAST XML File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save",
            title="Save Text Output" if self.is_text else "Save PNG Figure",
        )
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_drop(self, target, value, x, y, entry, is_output):
        try:
            files = value.get_files()
        except Exception:
            return False
        if not files or not files[0].get_path():
            return False
        entry.set_text(files[0].get_path())
        return True

    def _open_system_viewer(self, path):
        try:
            subprocess.Popen(
                ["xdg-open", path],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            self._append_log(
                f"[{self.tool_label}] Opened in the system image viewer."
            )
        except OSError as error:
            self._append_log(
                f"[{self.tool_label}] Could not open image viewer: {error}"
            )

    def _on_run_clicked(self, btn):
        xml_path = self.input_entry.get_text().strip()
        if not xml_path or not os.path.isfile(xml_path):
            self._append_log(
                f"[{self.tool_label}] Error: BLAST XML file not found: "
                f"{xml_path or '(not set)'}"
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            stem = os.path.splitext(os.path.basename(xml_path))[0]
            output = os.path.join(
                os.path.dirname(xml_path) or ".",
                stem + ("_alignment.txt" if self.is_text else "_plot.png"),
            )
        if not self.is_text and not output.lower().endswith(".png"):
            output += ".png"
        query = (self.query_entry.get_text().strip()
                 if self.query_entry is not None else None) or None
        hit = (self.hit_entry.get_text().strip()
               if self.hit_entry is not None else None) or None
        self._append_log(f"[{self.tool_label}] Starting: {xml_path} -> {output}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[{self.tool_label}] Error: {error}")
                self._set_result(f"# BLASTXML Visualization\n\nError:\n{error}\n")
                return
            self._append_log(f"[{self.tool_label}] Output: {stats['out_path']}")
            preview = ""
            if self.is_text:
                preview = head_lines(stats["out_path"])
            else:
                preview = "Figure saved to:\n  " + stats["out_path"] + "\n"
            self._set_result(
                "# BLASTXML Visualization\n"
                f"Input: {xml_path}\n"
                f"Query filter: {query or '(first query)'}\n"
                f"Hit filter: {hit or '(first hit)'}\n"
                f"Output: {stats['out_path']}\n"
                "\n" + preview
            )
            if self.open_png and not self.is_text:
                self._open_system_viewer(stats["out_path"])

        self.run_in_background(
            lambda: self.plot_func(
                xml_path, output, query=query, hit=hit,
                log=self._append_log,
            ),
            done,
        )


class AlignmentViewController(_BlastVizBase):
    plot_func = staticmethod(alignment_view)
    is_text = True
    tool_label = "AlignmentView"


class DotPlotController(_BlastVizBase):
    plot_func = staticmethod(dot_plot)
    tool_label = "DotPlot"


class ImitateWebPlotController(_BlastVizBase):
    plot_func = staticmethod(ncbi_web_plot)
    open_png = True
    tool_label = "ImitateNCBIWeb"


class PileupGraphController(_BlastVizBase):
    plot_func = staticmethod(pileup_plot)
    tool_label = "PileupGraph"
