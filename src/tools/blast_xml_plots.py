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
import sys
import tempfile
import textwrap
import xml.etree.ElementTree as ET

# Keep matplotlib's cache inside a writable temporary directory (the default
# ~/.config/matplotlib may be read-only under some sandboxes).
os.environ.setdefault(
    "MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "gntools-matplotlib")
)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402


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
                    "qframe": _int(hsp.findtext("Hsp_query-frame"), 1),
                    "sstart": _int(hsp.findtext("Hsp_hit-from")),
                    "send": _int(hsp.findtext("Hsp_hit-to")),
                    "sframe": _int(hsp.findtext("Hsp_hit-frame"), 1),
                    "evalue": hsp.findtext("Hsp_evalue") or "0",
                    "bitscore": _float(hsp.findtext("Hsp_bit-score")),
                    "pident": _float(hsp.findtext("Hsp_identity")),
                    "align_len": _int(hsp.findtext("Hsp_align-len")),
                    "qseq": hsp.findtext("Hsp_qseq") or "",
                    "hseq": hsp.findtext("Hsp_hseq") or "",
                    "midline": hsp.findtext("Hsp_midline") or "",
                })
            hits.append({
                "id": hit.findtext("Hit_id") or "",
                "def": hit.findtext("Hit_def") or "",
                "acc": hit.findtext("Hit_accession") or "",
                "len": _int(hit.findtext("Hit_len")),
                "hsps": hsps,
            })
        iterations.append({
            "query_id": iteration.findtext("Iteration_query-ID") or "",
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
        if query and query == iteration.get("query_id"):
            return iteration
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
        if (item.get("id") and hit == item["id"]) or hit == item["acc"] or hit in label:
            return item
    raise ValueError(f"Hit not found for the selected query: {hit}")


def _wrap(text, width=60):
    return [text[index:index + width]
            for index in range(0, len(text), width)]


def alignment_view(xml_path, out_text, query=None, hit=None, log=None,
                   hits_per_query=0, max_hsps_per_hit=0):
    """Writes tab-free textual HSP alignments with optional limits."""
    if log is None:
        log = lambda message: None  # noqa: E731
    try:
        hits_per_query = int(hits_per_query or 0)
    except (TypeError, ValueError):
        hits_per_query = 0
    try:
        max_hsps_per_hit = int(max_hsps_per_hit or 0)
    except (TypeError, ValueError):
        max_hsps_per_hit = 0
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    chosen = _match_hit(iteration, hit)
    hits = [chosen] if hit else [item for item in iteration["hits"]
                                 if item["hsps"]]
    if hits_per_query > 0:
        hits = hits[:hits_per_query]
    blocks = []
    for item in hits:
        label = _hit_label(item)
        blocks.append(f"Query: {iteration['query_def']}")
        blocks.append(f"Subject: {label}")
        blocks.append("")
        hsps = item["hsps"]
        if max_hsps_per_hit > 0:
            hsps = hsps[:max_hsps_per_hit]
        for index, hsp in enumerate(hsps, 1):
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


def alignment_plot(xml_path, out_png, query=None, hit=None, log=None,
                   hits_per_query=0, max_hsps_per_hit=0):
    """Draw query/subject bars and HSP links for each selected hit."""
    if log is None:
        log = lambda message: None  # noqa: E731
    try:
        hits_per_query = int(hits_per_query or 0)
    except (TypeError, ValueError):
        hits_per_query = 0
    try:
        max_hsps_per_hit = int(max_hsps_per_hit or 0)
    except (TypeError, ValueError):
        max_hsps_per_hit = 0
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    if hit:
        hits = [_match_hit(iteration, hit)]
    else:
        hits = [item for item in iteration["hits"] if item["hsps"]]
    if hits_per_query > 0:
        hits = hits[:hits_per_query]
    panels = []
    for item in hits:
        hsps = item["hsps"]
        if max_hsps_per_hit > 0:
            hsps = hsps[:max_hsps_per_hit]
        if hsps:
            panels.append((item, hsps))
    if not panels:
        raise ValueError("No HSPs to draw for the selected query.")
    query_len = max(
        [iteration["query_len"] or 0]
        + [abs(hsp["qend"]) for _item, hsps in panels for hsp in hsps]
        + [abs(hsp["qstart"]) for _item, hsps in panels for hsp in hsps]
    ) or 1
    scores = [hsp["bitscore"] for _item, hsps in panels for hsp in hsps]
    low, high = min(scores), max(scores)
    if low == high:
        low -= 1.0
        high += 1.0
    norm = Normalize(vmin=low, vmax=high)
    cmap = plt.get_cmap("Greys")

    figure, axes = plt.subplots(
        len(panels), 1,
        figsize=(11, max(2.2, 1.8 * len(panels))),
        squeeze=False,
        layout="constrained",
    )
    for panel_index, (item, hsps) in enumerate(panels):
        axis = axes[panel_index][0]
        subject_len = max(
            [item.get("len") or 0]
            + [abs(hsp["send"]) for hsp in hsps]
            + [abs(hsp["sstart"]) for hsp in hsps]
        ) or 1
        query_scale = 100.0 / query_len
        subject_scale = 100.0 / subject_len
        axis.add_patch(Rectangle(
            (0, 0.72), 100, 0.10, facecolor="#eeeeee",
            edgecolor="#222222", linewidth=0.8, zorder=1,
        ))
        axis.add_patch(Rectangle(
            (0, 0.18), 100, 0.10, facecolor="#eeeeee",
            edgecolor="#222222", linewidth=0.8, zorder=1,
        ))
        for hsp in hsps:
            color = cmap(norm(hsp["bitscore"]))
            q1 = hsp["qstart"] * query_scale
            q2 = hsp["qend"] * query_scale
            s1 = hsp["sstart"] * subject_scale
            s2 = hsp["send"] * subject_scale
            axis.add_patch(Polygon(
                [(q1, 0.72), (q2, 0.72), (s2, 0.28), (s1, 0.28)],
                closed=True, facecolor=color, edgecolor="#555555",
                linewidth=0.65, alpha=0.38, zorder=2,
            ))
            axis.add_patch(Rectangle(
                (min(q1, q2), 0.72), abs(q2 - q1), 0.10,
                facecolor=color, edgecolor="#333333", linewidth=0.65,
                alpha=0.85, zorder=3,
            ))
            axis.add_patch(Rectangle(
                (min(s1, s2), 0.18), abs(s2 - s1), 0.10,
                facecolor=color, edgecolor="#333333", linewidth=0.65,
                alpha=0.85, zorder=3,
            ))
        query_label = textwrap.shorten(
            iteration["query_def"] or "query", width=95, placeholder="…"
        )
        subject_label = textwrap.shorten(
            _hit_label(item), width=95, placeholder="…"
        )
        axis.text(
            0, 0.88, f"Query: {query_label} ({query_len})",
            ha="left", va="bottom", fontsize=9,
        )
        axis.text(
            100, 0.88, f"{len(hsps)} HSP(s)",
            ha="right", va="bottom", fontsize=8, color="#555555",
        )
        axis.text(
            0, 0.13, f"Subject: {subject_label} ({subject_len})",
            ha="left", va="top", fontsize=9,
        )
        axis.set_title(
            f"Hit {panel_index + 1}", loc="left", fontsize=9, pad=3
        )
        axis.set_xlim(0, 100)
        axis.set_ylim(0, 1)
        axis.axis("off")
    colorbar = figure.colorbar(
        ScalarMappable(norm=norm, cmap=cmap),
        ax=list(axes.ravel()), orientation="vertical",
        fraction=0.025, pad=0.02,
    )
    colorbar.set_label("Bit score (darker = higher)")
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    total_hsps = sum(len(hsps) for _item, hsps in panels)
    log(
        f"[BlastViz] Alignment figure written for {len(panels)} hit(s) "
        f"and {total_hsps} HSP(s): {out_png}"
    )
    return {
        "out_path": out_png,
        "hits": len(panels),
        "hsps": total_hsps,
        "query": iteration["query_def"],
    }


def dot_plot(xml_path, out_png, query=None, hit=None, log=None,
             hits_per_query=0):
    """Draw query/subject alignment points for each selected hit."""
    if log is None:
        log = lambda message: None  # noqa: E731
    try:
        hits_per_query = int(hits_per_query or 0)
    except (TypeError, ValueError):
        hits_per_query = 0
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    if hit:
        hits = [_match_hit(iteration, hit)]
    else:
        hits = [item for item in iteration["hits"] if item["hsps"]]
    if hits_per_query > 0:
        hits = hits[:hits_per_query]
    panels = []
    for item in hits:
        points = []
        for hsp in item["hsps"]:
            midline = hsp.get("midline") or ""
            if not midline:
                continue
            q_dir = 1 if int(hsp.get("qframe", 1) or 1) >= 0 else -1
            s_dir = 1 if int(hsp.get("sframe", 1) or 1) >= 0 else -1
            for offset, char in enumerate(midline):
                if char == " ":
                    continue
                points.append((
                    hsp["qstart"] + q_dir * offset,
                    hsp["sstart"] + s_dir * offset,
                ))
        if points:
            panels.append((item, points))
    if not panels:
        raise ValueError("No aligned positions to draw for the selected query.")
    query_len = max(
        [iteration["query_len"] or 0]
        + [point[0] for _item, points in panels for point in points]
    ) or 1
    figure, axes = plt.subplots(
        len(panels), 1,
        figsize=(6.5, max(6.0, 4.5 * len(panels))),
        squeeze=False,
    )
    for panel_index, (item, points) in enumerate(panels):
        axis = axes[panel_index][0]
        subject_len = max(
            [item.get("len") or 0]
            + [point[1] for point in points]
        ) or 1
        xs = [point[0] for point in points]
        ys = [point[1] for point in points]
        axis.scatter(xs, ys, s=4, marker=".", color="#111111", linewidths=0)
        axis.set_xlim(0, query_len * 1.02)
        axis.set_ylim(0, subject_len * 1.02)
        axis.set_xlabel(f"Query: {iteration['query_def']} (bp)")
        subject_label = textwrap.shorten(
            _hit_label(item), width=70, placeholder="…"
        )
        axis.set_ylabel(f"Subject: {subject_label}")
        axis.set_title(
            f"Hit {panel_index + 1} — {len(points)} aligned point(s)"
        )
        axis.grid(True, alpha=0.3)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    total_points = sum(len(points) for _item, points in panels)
    log(
        f"[BlastViz] Dot-plot written for {len(panels)} hit(s), "
        f"{total_points} points: {out_png}"
    )
    return {
        "out_path": out_png,
        "hits": len(panels),
        "points": total_points,
    }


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
                max_hits=50, hits_per_query=None):
    """Draws one horizontal target bar row per hit beneath the query."""
    if log is None:
        log = lambda message: None  # noqa: E731
    iterations = load_blast_xml(xml_path)
    iteration = _match_query(iterations, query)
    hits = [item for item in iteration["hits"] if item["hsps"]]
    if hit:
        hits = [_match_hit(iteration, hit)]
    if hits_per_query is not None:
        try:
            limit = int(hits_per_query)
        except (TypeError, ValueError):
            limit = 0
    else:
        limit = int(max_hits)
    if limit > 0:
        hits = hits[:limit]
    if not hits:
        raise ValueError("The selected query has no HSPs to plot.")
    query_len = iteration["query_len"] or max(
        (hsp["qend"] for item in hits for hsp in item["hsps"]), default=1
    )
    rows = []
    for item in hits:
        intervals = []
        for hsp in item["hsps"]:
            start, end = sorted((hsp["qstart"], hsp["qend"]))
            start = max(1, start)
            end = min(query_len, end)
            if end >= start:
                intervals.append((start, end))
        if not intervals:
            continue
        intervals.sort()
        merged = []
        for start, end in intervals:
            if merged and start <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], end))
            else:
                merged.append((start, end))
        rows.append(merged)
    if not rows:
        raise ValueError("No HSP intervals to draw for the selected query.")
    target_count = len(rows)
    figure, axes = plt.subplots(
        figsize=(10, max(3.6, 0.42 * target_count + 1.7))
    )
    axes.broken_barh(
        [(1, query_len)], (-0.32, 0.64),
        facecolors="#4c78a8", edgecolors="#1f4e79", linewidth=0.5,
    )
    for index, intervals in enumerate(rows, 1):
        axes.broken_barh(
            intervals, (index - 0.3, 0.6),
            facecolors="#8a8a8a", edgecolors="#555555", linewidth=0.5,
        )
    axes.set_xlim(1, query_len + 1)
    axes.set_ylim(target_count + 0.7, -1.7)
    axes.set_yticks([0] + list(range(1, target_count + 1)))
    axes.set_yticklabels(["Query"] + [str(i) for i in range(1, target_count + 1)])
    axes.set_xlabel(f"Query position: {iteration['query_def']} (bp)")
    axes.xaxis.tick_top()
    axes.xaxis.set_label_position("top")
    axes.set_ylabel("Target (top = 1)")
    axes.set_title(f"Pileup graph — {target_count} hit(s)")
    axes.grid(True, axis="x", alpha=0.3)
    figure.tight_layout()
    figure.savefig(out_png, dpi=150)
    plt.close(figure)
    log(
        f"[BlastViz] Pileup graph written for {target_count} hit(s): {out_png}"
    )
    return {"out_path": out_png, "hits": target_count}


# ==================== GTK page controllers ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.blast_defaults import head_lines  # noqa: E402
from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


def _safe_stem(text, limit=60):
    text = str(text or "").strip()
    token = text.split()[0] if text.split() else ""
    token = token or text or "item"
    token = re.sub(r"[^0-9A-Za-z._-]+", "_", token).strip("._-")
    return (token or "item")[:limit]


class _BlastVizBase(GxfPageController):
    plot_func = None
    is_text = False
    open_png = False
    auto_output = False
    output_tag = "_plot"
    separate_mode = "query"
    tool_label = "BlastViz"

    def setup(self):
        self.input_entry = self.builder.get_object("input_xml_entry")
        self.input_btn = self.builder.get_object("input_xml_btn")
        self.query_entry = self.builder.get_object("query_entry")
        self.hit_entry = self.builder.get_object("hit_entry")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.hits_per_query_entry = self.builder.get_object(
            "hits_per_query_entry"
        )
        self.max_hsps_per_hit_entry = self.builder.get_object(
            "max_hsps_per_hit_entry"
        )
        self.outfmt_png_check = self.builder.get_object("outfmt_png_check")
        self.outfmt_svg_check = self.builder.get_object("outfmt_svg_check")
        self.outfmt_pdf_check = self.builder.get_object("outfmt_pdf_check")
        self.separate_check = self.builder.get_object("separate_check")
        self.output_suffix_label = self.builder.get_object(
            "output_suffix_label"
        )

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select BLAST XML File",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Figure",
        )
        self._auto_output_base = ""
        self._updating_output = False
        if self.auto_output:
            self.input_entry.connect("changed", self._on_input_changed)
        self.output_entry.connect("changed", self._on_output_changed)
        for check in (
            self.outfmt_png_check, self.outfmt_svg_check,
            self.outfmt_pdf_check,
        ):
            if check is not None:
                check.connect("toggled", self._update_suffix_preview)
        for entry, is_output in (
            (self.input_entry, False),
            (self.output_entry, True),
        ):
            target = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
            target.connect("drop", self._on_drop, entry, is_output)
            entry.add_controller(target)
        self.run_btn.connect("clicked", self._on_run_clicked)
        self._update_suffix_preview()

    def _default_output_base_path(self, xml_path):
        stem = os.path.splitext(os.path.basename(xml_path))[0]
        return os.path.join(
            os.path.dirname(xml_path) or ".",
            stem + self.output_tag,
        )

    def _selected_output_formats(self):
        formats = []
        if self.outfmt_png_check is not None and self.outfmt_png_check.get_active():
            formats.append("png")
        if self.outfmt_svg_check is not None and self.outfmt_svg_check.get_active():
            formats.append("svg")
        if self.outfmt_pdf_check is not None and self.outfmt_pdf_check.get_active():
            formats.append("pdf")
        return formats

    def _split_output_text(self, text):
        text = (text or "").strip()
        if not text:
            return "", "", "empty"
        if text == self._auto_output_base:
            return text, "", "none"
        expanded = os.path.expanduser(text)
        if os.path.isdir(expanded):
            return expanded, "", "directory"
        base, ext = os.path.splitext(text)
        if ext:
            low = ext.lower()
            if low in (".png", ".svg", ".pdf"):
                return base, ext, low[1:]
            return text, ext, "unsupported"
        return text, "", "none"

    def _update_suffix_preview(self, *_args):
        if self.output_suffix_label is None:
            return
        _base, typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        formats = self._selected_output_formats()
        text = " ".join("." + fmt for fmt in formats) or "(no output selected)"
        if typed_suffix and typed_state in ("png", "svg", "pdf"):
            color = "#26a269"
        elif typed_suffix and typed_state == "unsupported":
            color = "#c01c28"
        else:
            color = "#3584e4"
        self.output_suffix_label.set_markup(
            f'<span foreground="{color}">{text}</span>'
        )

    def _on_input_changed(self, _entry):
        xml_path = self.input_entry.get_text().strip()
        if not xml_path or not os.path.isfile(xml_path):
            return
        default_output = self._default_output_base_path(xml_path)
        current = self.output_entry.get_text().strip()
        if not current or current == self._auto_output_base:
            self._updating_output = True
            try:
                self.output_entry.set_text(default_output)
            finally:
                self._updating_output = False
            self._auto_output_base = default_output
        self._update_suffix_preview()

    def _on_output_changed(self, _entry):
        if self._updating_output:
            return
        self._auto_output_base = ""
        self._update_suffix_preview()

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
            if sys.platform.startswith("win"):
                os.startfile(path)
            elif sys.platform == "darwin":
                subprocess.Popen(
                    ["open", path],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
            else:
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

    @staticmethod
    def _hit_selector(hit):
        if hit.get("id"):
            return hit["id"]
        if hit.get("acc") and hit["acc"] not in ("", "0"):
            return hit["acc"]
        return (hit.get("def") or "").split()[0] if hit.get("def") else ""

    def _separate_plans(self, xml_path, limits):
        iterations = load_blast_xml(xml_path)
        plans = []
        limit = int(limits.get("hits_per_query", 0) or 0)

        def query_key(iteration):
            return iteration.get("query_id") or iteration["query_def"]

        def query_label(iteration):
            return _safe_stem(iteration["query_def"] or iteration.get("query_id"))

        def hit_label(hit):
            return _safe_stem(hit.get("def") or hit.get("acc"))

        if self.separate_mode == "query":
            for qi, iteration in enumerate(iterations, 1):
                if not any(hit["hsps"] for hit in iteration["hits"]):
                    continue
                plans.append({
                    "name": f"q{qi:03d}_{query_label(iteration)}",
                    "query": query_key(iteration),
                    "hit": None,
                })
        elif self.separate_mode == "pair":
            for qi, iteration in enumerate(iterations, 1):
                hits = [hit for hit in iteration["hits"] if hit["hsps"]]
                if limit > 0:
                    hits = hits[:limit]
                for hi, hit in enumerate(hits, 1):
                    plans.append({
                        "name": (
                            f"q{qi:03d}_{query_label(iteration)}__"
                            f"t{hi:03d}_{hit_label(hit)}"
                        ),
                        "query": query_key(iteration),
                        "hit": self._hit_selector(hit),
                    })
        else:  # subplot: one file per selected hit of the first query
            if iterations:
                iteration = iterations[0]
                hits = [hit for hit in iteration["hits"] if hit["hsps"]]
                if limit > 0:
                    hits = hits[:limit]
                for hi, hit in enumerate(hits, 1):
                    plans.append({
                        "name": (
                            f"q001_{query_label(iteration)}__"
                            f"t{hi:03d}_{hit_label(hit)}"
                        ),
                        "query": query_key(iteration),
                        "hit": self._hit_selector(hit),
                    })
        return plans

    def _on_run_clicked(self, btn):
        xml_path = self.input_entry.get_text().strip()
        if not xml_path or not os.path.isfile(xml_path):
            self._append_log(
                f"[{self.tool_label}] Error: BLAST XML file not found: "
                f"{xml_path or '(not set)'}"
            )
            return
        formats = self._selected_output_formats()
        if not formats:
            self._append_log(
                f"[{self.tool_label}] Error: select at least one output "
                "format (PNG, SVG or PDF)."
            )
            return
        typed_base, _typed_suffix, typed_state = self._split_output_text(
            self.output_entry.get_text()
        )
        default_base = self._default_output_base_path(xml_path)
        if not typed_base:
            base = default_base
        elif typed_state == "directory":
            base = os.path.join(typed_base, os.path.basename(default_base))
        else:
            base = typed_base
        base = os.path.abspath(os.path.expanduser(base))
        os.makedirs(os.path.dirname(base) or ".", exist_ok=True)
        merged_paths = [base + "." + fmt for fmt in formats]
        separate = (self.separate_check is not None
                    and self.separate_check.get_active())
        separate_dir = base + "_separated" if separate else ""

        query = (self.query_entry.get_text().strip()
                 if self.query_entry is not None else None) or None
        hit = (self.hit_entry.get_text().strip()
               if self.hit_entry is not None else None) or None
        limits = {}
        for entry, key, label in (
            (self.hits_per_query_entry, "hits_per_query", "Hits per query"),
            (self.max_hsps_per_hit_entry, "max_hsps_per_hit",
             "Max HSPs per hit"),
        ):
            if entry is None:
                continue
            raw = entry.get_text().strip() or "0"
            try:
                value = int(raw)
            except ValueError:
                self._append_log(
                    f"[{self.tool_label}] Error: {label} must be a "
                    "non-negative integer."
                )
                return
            if value < 0:
                self._append_log(
                    f"[{self.tool_label}] Error: {label} must be a "
                    "non-negative integer."
                )
                return
            limits[key] = value
        self._append_log(
            f"[{self.tool_label}] Starting: {xml_path} -> "
            + ", ".join(merged_paths)
        )

        def work():
            first_stats = None
            for path in merged_paths:
                stats = self.plot_func(
                    xml_path, path, query=query, hit=hit,
                    log=self._append_log, **limits,
                )
                if first_stats is None:
                    first_stats = dict(stats)
            if separate:
                os.makedirs(separate_dir, exist_ok=True)
                plans = self._separate_plans(xml_path, limits)
                if not plans:
                    self._append_log(
                        f"[{self.tool_label}] No separated figures to save."
                    )
                for plan in plans:
                    for fmt in formats:
                        path = os.path.join(
                            separate_dir, plan["name"] + "." + fmt
                        )
                        self.plot_func(
                            xml_path, path,
                            query=plan.get("query"),
                            hit=plan.get("hit"),
                            log=self._append_log, **limits,
                        )
                first_stats["separate_dir"] = separate_dir
                first_stats["separate_count"] = len(plans)
            else:
                first_stats["separate_dir"] = ""
                first_stats["separate_count"] = 0
            first_stats["out_path"] = merged_paths[0]
            first_stats["outputs"] = merged_paths
            return first_stats

        def done(stats, error):
            if error is not None:
                self._append_log(f"[{self.tool_label}] Error: {error}")
                self._set_result(f"# BLASTXML Visualization\n\nError:\n{error}\n")
                return
            outputs = stats.get("outputs", [stats["out_path"]])
            for path in outputs:
                self._append_log(f"[{self.tool_label}] Output: {path}")
            if stats.get("separate_dir"):
                self._append_log(
                    f"[{self.tool_label}] Separated files: "
                    f"{stats['separate_dir']} "
                    f"({stats.get('separate_count', 0)} set(s))"
                )
            preview = ""
            if self.is_text:
                preview = head_lines(stats["out_path"])
            else:
                preview = "Merged figure saved to:\n" + "\n".join(
                    "  " + path for path in outputs
                ) + "\n"
                if stats.get("separate_dir"):
                    preview += (
                        "Separated files saved to:\n  "
                        + stats["separate_dir"] + "\n"
                    )
            lines = [
                "# BLASTXML Visualization",
                f"Input: {xml_path}",
                "Output formats: " + ", ".join(f.upper() for f in formats),
            ]
            if self.query_entry is not None:
                lines.append(f"Query filter: {query or '(first query)'}")
            if self.hit_entry is not None:
                lines.append(f"Hit filter: {hit or '(first hit)'}")
            for entry, key, label in (
                (self.hits_per_query_entry, "hits_per_query",
                 "Hits per query"),
                (self.max_hsps_per_hit_entry, "max_hsps_per_hit",
                 "Max HSPs per hit"),
            ):
                if entry is not None:
                    value = limits.get(key, 0)
                    lines.append(f"{label}: {value if value else 'unlimited'}")
            for path in outputs:
                lines.append(f"Output: {path}")
            if stats.get("separate_dir"):
                lines.append(
                    f"Separated files: {stats['separate_dir']} "
                    f"({stats.get('separate_count', 0)} set(s))"
                )
            lines.append("")
            lines.append(preview)
            self._set_result("\n".join(lines))
            if self.open_png and not self.is_text:
                self._open_system_viewer(outputs[0])

        self.run_in_background(work, done)


class AlignmentViewController(_BlastVizBase):
    plot_func = staticmethod(alignment_plot)
    is_text = False
    open_png = True
    auto_output = True
    output_tag = "_alignment"
    separate_mode = "pair"
    tool_label = "AlignmentView"


class DotPlotController(_BlastVizBase):
    plot_func = staticmethod(dot_plot)
    auto_output = True
    open_png = True
    separate_mode = "subplot"
    tool_label = "DotPlot"


class ImitateWebPlotController(_BlastVizBase):
    plot_func = staticmethod(ncbi_web_plot)
    open_png = True
    auto_output = True
    separate_mode = "query"
    tool_label = "ImitateNCBIWeb"


class PileupGraphController(_BlastVizBase):
    plot_func = staticmethod(pileup_plot)
    auto_output = True
    open_png = True
    separate_mode = "query"
    tool_label = "PileupGraph"
