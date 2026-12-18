# sequencing_data_recommend.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Genome Assembly Sequencing Data Size Recommend: Hifi/HiC (and UltraLong for
# T2T) sequencing depth and data-size recommendations for a genome.

from gntools.tools.blast_xml_tables import _java_double_to_string

ASSEMBLY_OBJECTS = [
    "Mininum",
    "Draft",
    "Haplotyped_Resolved",
    "Haplotyped_T2T",
]

ASSEMBLY_NOTES = (
    "Mininum: complex regions, including some repeats, are not assembled; "
    "chromosome level with parts not mounted on chromosomes.\n"
    "Draft: centromeres and telomeres are not fully assembled, but most "
    "assembled sequences are mounted on chromosomes.\n"
    "Haplotyped_Resolved: each haplotype genome is assembled, but most are "
    "not at T2T level.\n"
    "Haplotyped_T2T: each haplotype genome is assembled and most are at T2T "
    "level."
)


def _depths(heterozygosity, polypoid, assembly_object):
    hifi_low = hifi_high = hic_low = hic_high = 0.0
    ul_low = ul_high = 0.0
    if assembly_object == "Mininum":
        if heterozygosity < 1.0:
            hifi_low, hifi_high = 8.0, 12.0
            hic_low, hic_high = 30.0, 60.0
        elif heterozygosity < 3.0:
            hifi_low, hifi_high = 15.0, 20.0
            hic_low, hic_high = 30.0, 60.0
        else:
            hifi_low, hifi_high = 30.0, 30.0
            hic_low, hic_high = 60.0, 100.0
        if polypoid:
            hifi_low *= 2.0
            hifi_high *= 2.0
    elif assembly_object == "Draft":
        if heterozygosity < 1.0:
            hifi_low, hifi_high = 15.0, 20.0
            hic_low, hic_high = 30.0, 60.0
        elif heterozygosity < 3.0:
            hifi_low, hifi_high = 30.0, 40.0
            hic_low, hic_high = 30.0, 60.0
        else:
            hifi_low, hifi_high = 45.0, 60.0
            hic_low, hic_high = 60.0, 100.0
        if polypoid:
            hifi_low *= 2.0
            hifi_high *= 2.0
    else:
        hifi_low = hifi_high = 60.0
        hic_low, hic_high = 60.0, 100.0
        if assembly_object == "Haplotyped_T2T":
            ul_low, ul_high = 30.0, 40.0
    return {
        "hifi_low": hifi_low, "hifi_high": hifi_high,
        "hic_low": hic_low, "hic_high": hic_high,
        "ul_low": ul_low, "ul_high": ul_high,
    }


def sequencing_data_recommend(genome_size, polypoid, heterozygosity,
                              assembly_object="Mininum"):
    try:
        genome_size = float(genome_size)
        heterozygosity = float(heterozygosity)
    except (TypeError, ValueError):
        raise ValueError(
            "Genome size and heterozygosity rate must be numbers."
        ) from None
    if assembly_object not in ASSEMBLY_OBJECTS:
        raise ValueError(f"Unknown assembly object: {assembly_object}")
    if genome_size <= 0:
        raise ValueError("Genome size must be greater than zero.")
    if heterozygosity < 0:
        raise ValueError("Heterozygosity rate cannot be negative.")
    depths = _depths(heterozygosity, bool(polypoid), assembly_object)
    fmt = _java_double_to_string
    lines = [
        "============== Input Paramters =================",
        " Genome Size of (1n): " + fmt(genome_size),
        "Diploid or PolyPloid: " + ("PloyPoid" if polypoid else "Diploid"),
        " Heterozygosity Rate: " + fmt(heterozygosity),
        "     Assembly Object: " + assembly_object,
        "============== Output Recommendation =================",
        "          Hifi Depth: " + fmt(depths["hifi_low"]) + "X - "
        + fmt(depths["hifi_high"]) + "X",
        "       Hifi DataSize: " + fmt(depths["hifi_low"] * genome_size)
        + " - " + fmt(depths["hifi_high"] * genome_size),
        "           HiC Depth: " + fmt(depths["hic_low"]) + "X - "
        + fmt(depths["hic_high"]) + "X",
        "        HiC DataSize: " + fmt(depths["hic_low"] * genome_size)
        + " - " + fmt(depths["hic_high"] * genome_size),
    ]
    if depths["ul_low"] != 0.0:
        lines.extend([
            "     UltraLong Depth: " + fmt(depths["ul_low"]) + "X - "
            + fmt(depths["ul_high"]) + "X",
            "  UltraLong DataSize: " + fmt(depths["ul_low"] * genome_size)
            + " - " + fmt(depths["ul_high"] * genome_size),
        ])
    lines.append("======== Master Craftsman - Dazhuang Edition  =========")
    return "\n".join(lines)


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402


class SequencingDataRecommendController(GxfPageController):
    def setup(self):
        self.size_entry = self.builder.get_object("size_entry")
        self.polypoid_check = self.builder.get_object("polypoid_check")
        self.heterozygosity_entry = self.builder.get_object(
            "heterozygosity_entry"
        )
        self.object_combo = self.builder.get_object("object_combo")
        for name in ASSEMBLY_OBJECTS:
            self.object_combo.append_text(name)
        self.object_combo.set_active(0)
        self.notes_button = self.builder.get_object("notes_button")
        self.notes_button.connect(
            "clicked", lambda _button: self._set_result(
                "# Assembly Objects\n\n" + ASSEMBLY_NOTES + "\n"
            )
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, _button):
        try:
            report = sequencing_data_recommend(
                self.size_entry.get_text().strip(),
                self.polypoid_check.get_active(),
                self.heterozygosity_entry.get_text().strip(),
                self.object_combo.get_active_text() or "Mininum",
            )
        except ValueError as error:
            self._append_log(f"[SeqRecommend] Error: {error}")
            self._set_result(f"# Sequencing Data Size Recommend\n\nError:\n{error}\n")
            return
        self._append_log("[SeqRecommend] Recommendation ready")
        self._set_result("# Sequencing Data Size Recommend\n\n" + report + "\n")
