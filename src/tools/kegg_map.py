# kegg_map.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# KEGG Pathway Map Illustrate: paints gene/KO colours onto downloaded KEGG
# pathway maps (html + png) and writes a browsable map set (TBtools
# MapGeneOnKeggMap / MapGeneOnKeggMapDefinedColor port).

import html
import os
import re

_UP_COLOR = (221, 79, 67)
_DOWN_COLOR = (23, 161, 95)
_MIX_COLOR = (255, 206, 67)
_SKIPPED = {"01100", "01110", "01120", "01130"}
_AREA_PATTERN = re.compile(
    r"<area\b[^>]*?shape\s*=\s*[\"']?(\w+)[\"']?[^>]*?"
    r"coords\s*=\s*[\"']([^\"']+)[\"'][^>]*?"
    r"href\s*=\s*[\"']([^\"']+)[\"'][^>]*>",
    re.IGNORECASE | re.DOTALL,
)
_IMG_PATTERN = re.compile(r"<img\b[^>]*>", re.IGNORECASE)
_KO_PATTERN = re.compile(r"\bK\d{5}\b")


def _read_gene2ko(path):
    gene2ko = {}
    with open(path, "r", encoding="utf-8", errors="replace") as reader:
        for line in reader:
            line = line.rstrip("\n")
            if not line:
                continue
            columns = line.split("\t")
            if len(columns) < 2:
                columns = line.split()
                if len(columns) < 2:
                    continue
            gene = columns[0]
            kos = gene2ko.setdefault(gene, [])
            for value in columns[1:]:
                if value.startswith("K"):
                    for item in value.split(","):
                        if item and item not in kos:
                            kos.append(item)
                else:
                    number = "K" + value.zfill(5)
                    if number not in kos:
                        kos.append(number)
    return gene2ko


def _read_gene_values(path, rgb_mode):
    values = {}
    with open(path, "r", encoding="utf-8", errors="replace") as reader:
        for line in reader:
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 2 or not columns[0]:
                continue
            try:
                if rgb_mode:
                    parts = [int(part) for part in columns[1].split(",")[:3]]
                    if len(parts) < 3:
                        continue
                    values[columns[0]] = tuple(parts)
                else:
                    values[columns[0]] = float(columns[1])
            except ValueError:
                continue
    return values


def _detect_rgb_mode(path):
    with open(path, "r", encoding="utf-8", errors="replace") as reader:
        for line in reader:
            columns = line.rstrip("\n").split("\t")
            if len(columns) >= 2:
                return "," in columns[1]
    return False


def _pathway_name(html_text, fallback):
    match = re.search(r"KEGG PATHWAY:\s*(.*?)\s*-\s*Reference pathway",
                      html_text)
    if match:
        return match.group(1)
    return fallback


def _areas(html_text):
    found = []
    for match in _AREA_PATTERN.finditer(html_text):
        shape, coords, href = match.group(1), match.group(2), match.group(3)
        kos = []
        if "?" in href:
            for token in href.split("?", 1)[1].split("+"):
                if _KO_PATTERN.fullmatch(token):
                    kos.append(token)
        found.append({"shape": shape, "coords": coords, "href": href,
                      "kos": kos})
    return found


def _rect(coords):
    try:
        parts = [float(value) for value in coords.split(",")]
    except ValueError:
        return None
    if len(parts) < 4:
        return None
    return parts[0], parts[1], parts[2], parts[3]


def kegg_pathway_map(map_dir, gene2ko_path, value_path, out_dir,
                     clean_empty=False, log=None):
    """Paints the maps and writes map PNG/HTML plus the two summary tables."""
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isdir(map_dir):
        raise ValueError(f"KEGG map directory not found: {map_dir}")
    if not os.path.isfile(gene2ko_path):
        raise ValueError(f"gene-to-KO table not found: {gene2ko_path}")
    if not os.path.isfile(value_path):
        raise ValueError(f"gene-to-value table not found: {value_path}")
    gene2ko = _read_gene2ko(gene2ko_path)
    rgb_mode = _detect_rgb_mode(value_path)
    values = _read_gene_values(value_path, rgb_mode)
    ko2genes = {}
    for gene, kos in gene2ko.items():
        if gene not in values:
            continue
        for ko in kos:
            ko2genes.setdefault(ko, []).append(gene)
    os.makedirs(out_dir, exist_ok=True)
    try:
        from PIL import Image, ImageDraw
    except ImportError:
        raise ValueError("Pillow is required to draw KEGG pathway maps.") from None

    map_id2name = {}
    map_id2ko2genes = {}
    gene2map = {}
    written = set()
    for name in sorted(os.listdir(map_dir)):
        if not name.lower().endswith(".html"):
            continue
        map_id = name[:-5]
        if map_id in _SKIPPED:
            continue
        html_path = os.path.join(map_dir, name)
        png_path = os.path.join(map_dir, map_id + ".png")
        with open(html_path, "r", encoding="utf-8", errors="replace") as reader:
            html_text = reader.read()
        if not os.path.isfile(png_path):
            log(f"[KEGGMap] Skip {map_id}: no matching PNG.")
            continue
        map_name = _pathway_name(html_text, map_id)
        map_id2name[map_id] = map_name
        shapes = []
        for area in _areas(html_text):
            colors = {}
            ko_genes = {}
            for ko in area["kos"]:
                for gene in ko2genes.get(ko, []):
                    if rgb_mode:
                        color = values[gene]
                    else:
                        value = values[gene]
                        color = (_UP_COLOR if value > 0 else
                                 _DOWN_COLOR if value < 0 else _MIX_COLOR)
                    colors[color] = colors.get(color, 0) + 1
                    ko_genes.setdefault(ko, []).append(gene)
                    gene2map.setdefault(gene, {}).setdefault(ko, set()).add(map_id)
            if ko_genes:
                map_id2ko2genes.setdefault(map_id, {}).update(ko_genes)
            if colors:
                shapes.append({"area": area, "colors": list(colors)})

        image = Image.open(png_path).convert("RGBA")
        overlay = Image.new("RGBA", image.size, (0, 0, 0, 0))
        draw = ImageDraw.Draw(overlay)
        for shape in shapes:
            if shape["area"]["shape"] != "rect":
                continue
            rectangle = _rect(shape["area"]["coords"])
            if rectangle is None:
                continue
            x1, y1, x2, y2 = rectangle
            colors = shape["colors"]
            step = (x2 - x1) / len(colors) if colors else 0
            for index, color in enumerate(colors):
                draw.rectangle(
                    [x1 + index * step, y1, x1 + (index + 1) * step, y2],
                    fill=(color[0], color[1], color[2], 153),
                )
        combined = Image.alpha_composite(image, overlay).convert("RGB")
        out_png = os.path.join(out_dir, "map" + map_id + ".png")
        combined.save(out_png)
        _write_map_html(
            html_text, map_id, map_name, out_dir, rgb_mode, values,
            ko2genes, shapes,
        )
        written.add(map_id)

    _write_summaries(out_dir, map_id2name, map_id2ko2genes, gene2map)
    if clean_empty:
        for name in os.listdir(out_dir):
            if not name.startswith("map"):
                continue
            map_id = name[3:].rsplit(".", 1)[0]
            if map_id not in map_id2ko2genes:
                os.remove(os.path.join(out_dir, name))
    log(
        f"[KEGGMap] Painted {len(written)} map(s); "
        f"{len(map_id2ko2genes)} contain selected genes."
    )
    return {
        "out_dir": out_dir,
        "maps": len(written),
        "with_genes": len(map_id2ko2genes),
        "rgb_mode": rgb_mode,
    }


def _write_map_html(source, map_id, map_name, out_dir, rgb_mode, values,
                    ko2genes, shapes):
    color_by_ko = {}
    for shape in shapes:
        colors = shape["colors"]
        for index, ko in enumerate(shape["area"]["kos"]):
            if ko in ko2genes and colors:
                color_by_ko[ko] = colors[0]
    parts = [
        "<html>\n<head>\n<meta http-equiv=\"content-type\" "
        "content=\"text/html; charset=utf-8\">\n",
        f"<title>map{html.escape(map_name)}</title>\n",
        "<style type=\"text/css\">\narea {cursor: pointer;}\n</style>\n",
        "</head>\n<body>\n",
        f"<map name=\"map{map_id}\">\n",
    ]
    for shape in shapes:
        area = shape["area"]
        if area["shape"] != "rect":
            continue
        rectangle = _rect(area["coords"])
        if rectangle is None:
            continue
        info = []
        for ko in area["kos"]:
            genes = ko2genes.get(ko)
            if not genes:
                continue
            labels = []
            for gene in genes:
                value = values.get(gene)
                if value is None:
                    continue
                if rgb_mode:
                    labels.append(f"{gene} ({value[0]},{value[1]},{value[2]})")
                else:
                    labels.append(f"{gene} ({value:g})")
            if labels:
                info.append(f"{ko}: " + ", ".join(labels))
        hover = ""
        if info:
            hover = (
                " onmouseover='javascript: showInfo(\"<ul>"
                + html.escape("<li>" + " | ".join(info) + "</li>")
                + "</ul>\");'"
            )
        parts.append(
            f"<area shape='{area['shape']}' coords='{area['coords']}' "
            f"href='{html.escape(area['href'])}'{hover} />\n"
        )
    parts.append("</map>\n")
    parts.append(
        f"<img src='./map{map_id}.png' usemap='#map{map_id}' />\n"
    )
    parts.append(
        "<div id='result' style='position: absolute; width: 50%; "
        "border: 1px solid #000; background-color: #ffce41; opacity: 0.95; "
        "font-size: 12px; padding-right: 20px; display: none;'></div>\n"
        "</body>\n</html>\n"
    )
    with open(os.path.join(out_dir, "map" + map_id + ".html"), "w",
              encoding="utf-8", newline="\n") as writer:
        writer.write("".join(parts))


def _write_summaries(out_dir, map_id2name, map_id2ko2genes, gene2map):
    header = (
        "<!DOCTYPE html>\n<html>\n<head>\n<meta charset=\"UTF-8\">\n"
        "<style type=\"text/css\">\n"
        "table.gridtable {font-family: verdana,arial,sans-serif;"
        "font-size:11px;border-collapse: collapse;}\n"
        "table.gridtable th, table.gridtable td {border: 1px solid #666666;"
        "padding: 8px;}\n"
        "</style>\n</head>\n<body>\n<table class=\"gridtable\">\n"
    )
    path2gene = os.path.join(out_dir, "000.TBtools.Path2Gene.summary.html")
    with open(path2gene, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(header)
        writer.write(
            "<tr><th>Pathway ID</th><th>Pathway Name</th>"
            "<th>K num And Gene IDs</th></tr>\n"
        )
        for map_id, ko2genes in map_id2ko2genes.items():
            pieces = [
                html.escape(f"{ko}:[{', '.join(genes)}]")
                for ko, genes in ko2genes.items()
            ]
            writer.write(
                f"<tr><td><a href=\"map{map_id}.html\">map{map_id}</a></td>"
                f"<td>{html.escape(map_id2name.get(map_id, map_id))}</td>"
                f"<td>{'<br />'.join(pieces)}</td></tr>\n"
            )
        writer.write("</table>\n</body>\n</html>\n")
    gene2path = os.path.join(out_dir, "000.TBtools.Gene2Path.summary.html")
    with open(gene2path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write(header)
        writer.write(
            "<tr><th>Gene ID</th><th>K num And Pathway Name</th></tr>\n"
        )
        for gene, ko2maps in gene2map.items():
            pieces = []
            for ko, maps in ko2maps.items():
                names = ", ".join(
                    map_id2name.get(map_id, map_id) for map_id in sorted(maps)
                )
                pieces.append(html.escape(f"{ko}: [{names}]"))
            writer.write(
                f"<tr><td>{html.escape(gene)}</td>"
                f"<td>{'<br />'.join(pieces)}</td></tr>\n"
            )
        writer.write("</table>\n</body>\n</html>\n")


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class KeggMapController(GxfPageController):
    def setup(self):
        self.map_dir_entry = self.builder.get_object("map_dir_entry")
        self.map_dir_btn = self.builder.get_object("map_dir_btn")
        self.gene2ko_entry = self.builder.get_object("gene2ko_entry")
        self.gene2ko_btn = self.builder.get_object("gene2ko_btn")
        self.value_entry = self.builder.get_object("value_entry")
        self.value_btn = self.builder.get_object("value_btn")
        self.output_dir_entry = self.builder.get_object("output_dir_entry")
        self.output_dir_btn = self.builder.get_object("output_dir_btn")
        self.clean_check = self.builder.get_object("clean_check")

        bind_file_chooser(
            self.map_dir_btn, self.map_dir_entry, self.window,
            mode="folder", title="Select KEGG Map Directory",
        )
        bind_file_chooser(
            self.gene2ko_btn, self.gene2ko_entry, self.window,
            mode="open", title="Select gene-to-KO Table",
        )
        bind_file_chooser(
            self.value_btn, self.value_entry, self.window,
            mode="open", title="Select gene-to-value Table",
        )
        bind_file_chooser(
            self.output_dir_btn, self.output_dir_entry, self.window,
            mode="folder", title="Select Output Directory",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        map_dir = self.map_dir_entry.get_text().strip()
        gene2ko = self.gene2ko_entry.get_text().strip()
        value = self.value_entry.get_text().strip()
        if not map_dir or not os.path.isdir(map_dir):
            self._append_log("[KEGGMap] Error: set a valid map directory.")
            return
        if not gene2ko or not os.path.isfile(gene2ko):
            self._append_log("[KEGGMap] Error: set a valid gene-to-KO table.")
            return
        if not value or not os.path.isfile(value):
            self._append_log("[KEGGMap] Error: set a valid value table.")
            return
        out_dir = self.output_dir_entry.get_text().strip()
        if not out_dir:
            out_dir = os.path.join(map_dir, "KEGG_Map_Output")
        self._append_log(f"[KEGGMap] Starting -> {out_dir}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[KEGGMap] Error: {error}")
                self._set_result(f"# KEGG Pathway Map Illustrate\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[KEGGMap] Done: {stats['maps']} map(s) painted, "
                f"{stats['with_genes']} with selected genes."
            )
            self._set_result(
                "# KEGG Pathway Map Illustrate\n"
                f"Maps painted: {stats['maps']}\n"
                f"Maps with genes: {stats['with_genes']}\n"
                f"Colour mode: "
                f"{'RGB values' if stats['rgb_mode'] else 'log2 fold change'}\n"
                f"Output directory: {stats['out_dir']}\n"
                f"Summaries: 000.TBtools.Path2Gene.summary.html, "
                f"000.TBtools.Gene2Path.summary.html\n"
            )

        self.run_in_background(
            lambda: kegg_pathway_map(
                map_dir, gene2ko, value, out_dir,
                clean_empty=self.clean_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
