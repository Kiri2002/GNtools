# simple_enrich.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Simple Enrich: adds a hypergeometric p-value and a BH-adjusted p-value to
# any tab-separated count table (TBtools SimpleEnricher port).

import math
import os

from gntools.tools.blast_xml_tables import _java_double_to_string
from gntools.tools.go_enrichment import GoEnrichment

# ---------------------------------------------------------------------------
# Bit-compatible port of Apache Commons Math HypergeometricDistribution
# (probability -> SaddlePointExpansion.logBinomialProbability, CDF sum) so
# p-values match TBtools' 1 - cumulativeProbability exactly, including its
# cancellation in the far tail.
# ---------------------------------------------------------------------------

_EXACT_STIRLING_ERRORS = (
    0.0, 0.1534264097200273452913848, 0.0810614667953272582196702,
    0.0548141210519176538961390, 0.0413406959554092940938221,
    0.03316287351993628748511048, 0.02767792568499833914878929,
    0.02374616365629749597132920, 0.02079067210376509311152277,
    0.01848845053267318523077934, 0.01664469118982119216319487,
    0.01513497322191737887351255, 0.01387612882307074799874573,
    0.01281046524292022692424986, 0.01189670994589177009505572,
    0.01110455975820691732662991, 0.010411265261972096497478567,
    0.009799416126158803298389475, 0.009255462182712732917728637,
    0.008768700134139385462952823, 0.008330563433362871256469318,
    0.007934114564314020547248100, 0.007573675487951840794972024,
    0.007244554301320383179543912, 0.006942840107209529865664152,
    0.006665247032707682442354394, 0.006408994188004207068439631,
    0.006171712263039457647532867, 0.005951370112758847735624416,
    0.005746216513010115682023589,
)
_HALF_LOG_2_PI = 0.5 * math.log(2.0 * math.pi)


def _stirling_error(z):
    if z < 15.0:
        z2 = 2.0 * z
        if math.floor(z2) == z2:
            return _EXACT_STIRLING_ERRORS[int(z2)]
        return (math.lgamma(z + 1.0) - (z + 0.5) * math.log(z) + z
                - _HALF_LOG_2_PI)
    z2 = z * z
    return (0.08333333333333333 - (0.002777777777777778 - (
        0.0007936507936507937 - (0.0005952380952380953
                                - 0.0008417508417508417 / z2) / z2) / z2) / z2) / z


def _deviance_part(x, mu):
    if abs(x - mu) < 0.1 * (x + mu):
        d = x - mu
        v = d / (x + mu)
        s1 = v * d
        s = float("nan")
        ej = 2.0 * x * v
        v *= v
        j = 1
        while True:
            s = s1
            ej *= v
            s1 = s + ej / (2 * j + 1)
            if s1 == s:
                break
            j += 1
        return s1
    return x * math.log(x / mu) + mu - x


def _log_binomial_probability(x, n, p, q):
    if x == 0:
        if p < 0.1:
            return -_deviance_part(n, n * q) - n * p
        return n * math.log(q)
    if x == n:
        if q < 0.1:
            return -_deviance_part(n, n * p) - n * q
        return n * math.log(p)
    result = (_stirling_error(n) - _stirling_error(x)
              - _stirling_error(n - x) - _deviance_part(x, n * p)
              - _deviance_part(n - x, n * q))
    factor = (2.0 * math.pi * x * (n - x)) / n
    return result - 0.5 * math.log(factor)


def _hypergeom_probability(x, population, successes, sample):
    p = sample / population
    q = (population - sample) / population
    return math.exp(
        _log_binomial_probability(x, successes, p, q)
        + _log_binomial_probability(sample - x, population - successes, p, q)
        - _log_binomial_probability(sample, population, p, q)
    )


def _hypergeom_pvalue(X, population, successes, sample):
    """TBtools' Enricher p-value: 1 - CDF(X - 1), clamped at zero."""
    lower = max(0, sample - (population - successes))
    upper = min(successes, sample)
    if X - 1 < lower:
        return 1.0
    if X - 1 >= upper:
        return 0.0
    cumulative = 0.0
    for value in range(lower, X):
        cumulative += _hypergeom_probability(value, population, successes,
                                             sample)
    p_value = 1.0 - cumulative
    return p_value if p_value > 0.0 else 0.0


def simple_enrich(in_table, out_table, selected_hit_index,
                  selected_anno_index, total_hit_index, total_anno_index,
                  header=True, log=None):
    """Processes a count table and writes rows sorted by raw p-value.

    Column indexes are 0-based, matching the TBtools panel's spin fields.
    """
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(in_table):
        raise ValueError(f"Input table not found: {in_table}")
    indexes = {
        "selected hit": int(selected_hit_index),
        "selected annotation": int(selected_anno_index),
        "total hit": int(total_hit_index),
        "total annotation": int(total_anno_index),
    }
    if any(value < 0 for value in indexes.values()):
        raise ValueError("Column indexes must not be negative.")
    with open(in_table, "r", encoding="utf-8", errors="replace") as reader:
        lines = [line.rstrip("\n") for line in reader]
    header_line = None
    if header:
        if not lines:
            raise ValueError("The input table is empty.")
        header_line = lines[0]
        lines = lines[1:]
    if not lines:
        raise ValueError("The input table has no data rows.")

    rows = []
    for line in lines:
        if line == "":
            continue
        columns = line.split("\t")
        required = max(indexes.values()) + 1
        if len(columns) < required:
            raise ValueError(
                f"Row has {len(columns)} columns, but index "
                f"{max(indexes.values())} was requested: {line}"
            )
        try:
            values = {
                key: int(columns[index])
                for key, index in indexes.items()
            }
        except ValueError:
            raise ValueError(f"Non-integer count in row: {line}") from None
        p_value = _hypergeom_pvalue(
            values["selected hit"],
            values["total annotation"],
            values["total hit"],
            values["selected annotation"],
        )
        rows.append((p_value, line))

    rows.sort(key=lambda item: item[0])
    p_values = [item[0] for item in rows]
    adjusted = GoEnrichment._padjust(p_values)
    with open(out_table, "w", encoding="utf-8", newline="\n") as writer:
        if header_line is not None:
            writer.write(
                header_line + "\tp_value\tp_adjust(BH method)\n"
            )
        for (p_value, line), padj in zip(rows, adjusted):
            writer.write(
                f"{line}\t{_java_double_to_string(p_value)}\t"
                f"{_java_double_to_string(padj)}\n"
            )
    log(f"[SimpleEnrich] Wrote {len(rows)} row(s) to {out_table}")
    return {
        "out_path": out_table,
        "rows": len(rows),
        "header": bool(header),
    }


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class SimpleEnrichController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")
        self.selected_hit_spin = self.builder.get_object("selected_hit_spin")
        self.selected_anno_spin = self.builder.get_object("selected_anno_spin")
        self.total_hit_spin = self.builder.get_object("total_hit_spin")
        self.total_anno_spin = self.builder.get_object("total_anno_spin")
        self.header_check = self.builder.get_object("header_check")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Count Table",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Enrichment Table",
        )
        self.run_btn.connect("clicked", self._on_run_clicked)

    def _on_run_clicked(self, btn):
        in_table = self.input_entry.get_text().strip()
        if not in_table or not os.path.isfile(in_table):
            self._append_log("[SimpleEnrich] Error: set a valid input table.")
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(in_table) or "."
            output = os.path.join(directory, "SimpleEnrich.out.xls")
        self._append_log(f"[SimpleEnrich] Starting -> {output}")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[SimpleEnrich] Error: {error}")
                self._set_result(f"# Simple Enrich\n\nError:\n{error}\n")
                return
            self._append_log(
                f"[SimpleEnrich] Done: {stats['rows']} row(s)."
            )
            preview = ""
            try:
                with open(stats["out_path"], "r", encoding="utf-8",
                          errors="replace") as reader:
                    preview = reader.read(200000)
            except OSError:
                pass
            self._set_result(
                "# Simple Enrich\n"
                f"Rows: {stats['rows']}\n"
                f"Header: {'yes' if stats['header'] else 'no'}\n"
                f"Output: {stats['out_path']}\n"
                "\n" + preview
            )

        self.run_in_background(
            lambda: simple_enrich(
                in_table, output,
                int(self.selected_hit_spin.get_value()),
                int(self.selected_anno_spin.get_value()),
                int(self.total_hit_spin.get_value()),
                int(self.total_anno_spin.get_value()),
                header=self.header_check.get_active(),
                log=self._append_log,
            ),
            done,
        )
