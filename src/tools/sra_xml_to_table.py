# sra_xml_to_table.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# SRA XML to Table: flatten NCBI SRA ExperimentPackage XML into a run-level
# table plus a study summary.

import os
import re
import xml.etree.ElementTree as ET

DDBJ_LINK = "ftp://ftp.ddbj.nig.ac.jp/ddbj_database/dra/sralite/ByExp/litesra"
NCBI_FTP = "ftp://ftp-trace.ncbi.nih.gov/sra/sra-instant/reads/ByRun/sra"
NCBI_ASCP = "anonftp@ftp-private.ncbi.nlm.nih.gov:/sra/sra-instant/reads/ByRun/sra"

HEADER = [
    "runNum", "accession", "alias", "expPrimaryID", "title", "studyID",
    "published_time", "sampleID", "libraryName", "libraryStrategy",
    "librarySource", "librarySelection", "platform", "sampleAlias",
    "sampleAccession", "ScientificName", "NCBI_SRA_Links",
    "NCBI_HTTPS_Links", "DDBJ_Potential_SRR_Links", "NCBI_Aspera_Links",
    "Attrs...",
]


def _text(element, path, default=""):
    if element is None:
        return default
    found = element.find(path)
    if found is None or found.text is None:
        return default
    return found.text


def _attr(element, name, default=""):
    if element is None:
        return default
    return element.get(name, default)


def _split_packages(raw):
    """Split concatenated EXPERIMENT_PACKAGE_SET documents like TBtools."""
    packages = []
    position = 0
    while True:
        start = raw.find("<EXPERIMENT_PACKAGE_SET", position)
        if start == -1:
            break
        end = raw.find("</EXPERIMENT_PACKAGE_SET>", start)
        if end == -1:
            break
        end += len("</EXPERIMENT_PACKAGE_SET>")
        packages.append(raw[start:end])
        position = end
    if not packages:
        return [raw.strip()]
    return packages


def _parse_packages(raw):
    documents = []
    for part in _split_packages(raw):
        text = part.strip()
        if not text:
            continue
        if not text.startswith("<?xml"):
            text = '<?xml version="1.0" ?>\n' + text
        try:
            documents.append(ET.fromstring(text))
        except ET.ParseError as error:
            raise ValueError(f"Cannot parse SRA XML: {error}") from None
    if not documents:
        raise ValueError("The SRA XML file has no experiment packages.")
    return documents


def parse_sra_xml(xml_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(xml_path):
        raise ValueError(f"SRA XML not found: {xml_path}")
    with open(xml_path, "r", encoding="utf-8", errors="replace") as handle:
        raw = handle.read()
    documents = _parse_packages(raw)
    rows = []
    studies = []
    seen_studies = set()
    for document in documents:
        for package in document.findall("EXPERIMENT_PACKAGE"):
            experiment = package.find("EXPERIMENT")
            if experiment is None:
                continue
            accession = _attr(experiment, "accession")
            alias = _attr(experiment, "alias")
            exp_primary = _text(experiment, "IDENTIFIERS/PRIMARY_ID")
            title = _text(experiment, "TITLE")
            study_id = _text(experiment, "STUDY_REF/IDENTIFIERS/PRIMARY_ID")
            design = experiment.find("DESIGN")
            sample_id = _text(
                design, "SAMPLE_DESCRIPTOR/IDENTIFIERS/PRIMARY_ID"
            )
            library = design.find("LIBRARY_DESCRIPTOR") if design is not None else None
            library_name = _text(library, "LIBRARY_NAME")
            library_strategy = _text(library, "LIBRARY_STRATEGY")
            library_source = _text(library, "LIBRARY_SOURCE")
            library_selection = _text(library, "LIBRARY_SELECTION")
            platform_element = experiment.find("PLATFORM")
            platform = ""
            if platform_element is not None and len(platform_element):
                platform = _text(platform_element[0], "INSTRUMENT_MODEL")
            sample = package.find("SAMPLE")
            sample_alias = _attr(sample, "WS2")
            sample_accession = _attr(sample, "accession")
            scientific_name = _text(sample, "SAMPLE_NAME/SCIENTIFIC_NAME")
            run_set = package.find("RUN_SET")
            runs = run_set.findall("RUN") if run_set is not None else []
            if not runs:
                continue
            published_time = _attr(runs[0], "published")
            run_numbers = []
            ncbi_ftp = []
            ddbj_ftp = []
            aspera = []
            https_link = ""
            for run in runs:
                run_number = _attr(run, "accession")
                run_numbers.append(run_number)
                srr_prefix3 = run_number[:3]
                srr_prefix6 = run_number[:6]
                srx_prefix3 = accession[:3]
                srx_prefix6 = accession[:6]
                ncbi_ftp.append(
                    f"{NCBI_FTP}/{srr_prefix3}/{srr_prefix6}/{run_number}/"
                    f"{run_number}.sra"
                )
                ddbj_ftp.append(
                    f"{DDBJ_LINK}/{srx_prefix3}/{srx_prefix6}/{accession}/"
                    f"{run_number}/{run_number}.sra"
                )
                aspera.append(
                    f"{NCBI_ASCP}/{srr_prefix3}/{srr_prefix6}/{run_number}/"
                    f"{run_number}.sra"
                )
                files = run.find("SRAFiles")
                if files is not None:
                    for record in files.findall("SRAFile"):
                        url = record.get("url")
                        if url is not None:
                            https_link = url
            attributes = ""
            sample_attributes = sample.find("SAMPLE_ATTRIBUTES") if sample is not None else None
            if sample_attributes is not None:
                parts = []
                for attribute in sample_attributes.findall("SAMPLE_ATTRIBUTE"):
                    tag = _text(attribute, "TAG")
                    value = _text(attribute, "VALUE")
                    if tag.startswith("INSDC"):
                        continue
                    if len(value) > 100:
                        value = value[:100] + "..."
                    parts.append(f"[{tag}]:{value}")
                attributes = "".join("\t" + part for part in parts)
            rows.append(
                [
                    ",".join(run_numbers), accession, alias, exp_primary,
                    title, study_id, published_time, sample_id,
                    library_name, library_strategy, library_source,
                    library_selection, platform, sample_alias,
                    sample_accession, scientific_name, ";".join(ncbi_ftp),
                    https_link, ";".join(ddbj_ftp), ";".join(aspera),
                ]
            )
            if study_id not in seen_studies:
                seen_studies.add(study_id)
                study = package.find("STUDY")
                studies.append([
                    study_id,
                    _text(study, "DESCRIPTOR/STUDY_TITLE"),
                    _text(study, "DESCRIPTOR/STUDY_ABSTRACT"),
                ])
            if attributes:
                rows[-1].append(attributes.lstrip("\t"))
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("\t".join(HEADER) + "\n")
        for row in rows:
            if len(row) == 20:
                row.append("")
            writer.write("\t".join(row) + "\n")
    study_path = out_path + ".StudyInfo.tab.xls"
    with open(study_path, "w", encoding="utf-8", newline="\n") as writer:
        for study in studies:
            writer.write("\t".join(study) + "\n")
    log(f"[SRAXML] {len(rows)} run row(s), {len(studies)} study/studies")
    log(f"[SRAXML] Wrote {out_path}")
    log(f"[SRAXML] Wrote {study_path}")
    return {"out_path": out_path, "study_path": study_path,
            "runs": len(rows), "studies": len(studies)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SraXmlToTableController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select SRA XML",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Run Table",
        )
        for entry in (self.input_entry, self.output_entry):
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
        path = self.input_entry.get_text().strip()
        if not path or not os.path.isfile(path):
            self._append_log("[SRAXML] Error: select an SRA XML file.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "SraRunInfo.tab")
        self._append_log("[SRAXML] Parsing ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SRAXML] Error: {error}")
                self._set_result(
                    f"# SRA XML to Table\n\nError:\n{error}\n"
                )
                return
            self._append_log("[SRAXML] Done.")
            self._set_result(
                "# SRA XML to Table\n"
                f"Run rows: {stats['runs']}\n"
                f"Studies: {stats['studies']}\n"
                f"Output: {stats['out_path']}\n"
                f"Study info: {stats['study_path']}\n"
            )

        self.run_in_background(
            lambda: parse_sra_xml(path, output, log=self._append_log),
            done,
        )
