# protein_similarity_matrix.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Protein Pairwise Similarity Matrix: global Needleman-Wunsch alignment
# (BLOSUM62, affine gaps) and a similarity-percentage matrix.

import os
import struct
from decimal import Decimal, ROUND_HALF_UP

from gntools.tools.blosum62_data import BLOSUM62


def _f32(value):
    return struct.unpack("f", struct.pack("f", float(value)))[0]


def _format_percent(value):
    value = _f32(value)
    quantized = Decimal(value).quantize(Decimal("0.01"),
                                        rounding=ROUND_HALF_UP)
    return format(quantized, "f")


def read_fasta(path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    records = []
    name = None
    chunks = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                header = line[1:].strip()
                name = header.split()[0] if header else f"seq{len(records) + 1}"
                chunks = []
            elif name is not None:
                chunks.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(chunks)))
    if not records:
        raise ValueError("No FASTA records found.")
    return records


def _score(first, second, matrix=BLOSUM62):
    value = matrix.get(f"{first}-{second}")
    if value is not None:
        return value
    return matrix.get("*-*", -4)


def align(first, second, gap_open=10.0, gap_extension=0.5,
          matrix=BLOSUM62, end_gap_open=0.0, end_gap_extend=0.0):
    x = list(first.upper())
    y = list(second.upper())
    n = len(x)
    m = len(y)
    if n == 0 or m == 0:
        raise ValueError("Empty sequences cannot be aligned.")
    match = [[0.0] * m for _ in range(n)]
    xgap = [[0.0] * m for _ in range(n)]
    ygap = [[0.0] * m for _ in range(n)]
    match[0][0] = _score(x[0], y[0], matrix)
    ygap[0][0] = -end_gap_open - gap_open
    xgap[0][0] = -end_gap_open - gap_open
    for xp in range(1, n):
        match[xp][0] = _score(x[xp], y[0], matrix) - (
            end_gap_open + (xp - 1) * end_gap_extend)
        open_score = match[xp - 1][0] - gap_open
        extend_score = xgap[xp - 1][0] - gap_extension
        xgap[xp][0] = open_score if open_score > extend_score else extend_score
        ygap[xp][0] = -end_gap_open - xp * end_gap_extend - gap_open
    ygap[n - 1][0] = ygap[n - 1][0] - end_gap_open + gap_open
    for yp in range(1, m):
        match[0][yp] = _score(x[0], y[yp], matrix) - (
            end_gap_open + (yp - 1) * end_gap_extend)
        open_score = match[0][yp - 1] - gap_open
        extend_score = ygap[0][yp - 1] - gap_extension
        ygap[0][yp] = open_score if open_score > extend_score else extend_score
        xgap[0][yp] = -end_gap_open - yp * end_gap_extend - gap_open
    xgap[0][m - 1] = xgap[0][m - 1] - end_gap_open + gap_open
    for yp in range(1, m):
        for xp in range(1, n):
            current = _score(x[xp], y[yp], matrix)
            previous_match = match[xp - 1][yp - 1]
            previous_xgap = xgap[xp - 1][yp - 1]
            previous_ygap = ygap[xp - 1][yp - 1]
            if previous_match > previous_xgap and previous_match > previous_ygap:
                match[xp][yp] = current + previous_match
            elif previous_xgap > previous_ygap:
                match[xp][yp] = current + previous_xgap
            else:
                match[xp][yp] = current + previous_ygap
            if yp == m - 1:
                y_open = match[xp - 1][yp] - end_gap_open
                y_extend = xgap[xp - 1][yp] - end_gap_extend
            else:
                y_open = match[xp - 1][yp]
                if match[xp - 1][yp] < ygap[xp - 1][yp]:
                    y_open = ygap[xp - 1][yp]
                y_open -= gap_open
                y_extend = xgap[xp - 1][yp] - gap_extension
            xgap[xp][yp] = y_open if y_open > y_extend else y_extend
            if xp == n - 1:
                x_open = match[xp][yp - 1] - end_gap_open
                x_extend = ygap[xp][yp - 1] - end_gap_extend
            else:
                if match[xp][yp - 1] > xgap[xp][yp - 1]:
                    x_open = match[xp][yp - 1] - gap_open
                else:
                    x_open = xgap[xp][yp - 1] - gap_open
                x_extend = ygap[xp][yp - 1] - gap_extension
            ygap[xp][yp] = x_open if x_open > x_extend else x_extend
    directions = [[0] * m for _ in range(n)]
    UP, LEFT, DIAG = 1, 2, 3
    previous = 0
    xp = n - 1
    yp = m - 1
    while xp >= 0 and yp >= 0:
        cur_match = match[xp][yp]
        cur_ygap = ygap[xp][yp]
        cur_xgap = xgap[xp][yp]
        if previous == UP and (
                (end_gap_extend if yp == 0 else gap_extension)
                == xgap[xp][yp] - xgap[xp + 1][yp]
        ):
            directions[xp][yp] = UP
            previous = UP
            xp -= 1
            continue
        if previous == LEFT and (
                (end_gap_extend if xp == 0 else gap_extension)
                == ygap[xp][yp] - ygap[xp][yp + 1]
        ):
            directions[xp][yp] = LEFT
            previous = LEFT
            yp -= 1
            continue
        if cur_match >= cur_ygap and cur_match >= cur_xgap:
            directions[xp][yp] = DIAG
            previous = DIAG
            xp -= 1
            yp -= 1
            continue
        if cur_ygap > cur_xgap:
            directions[xp][yp] = LEFT
            previous = LEFT
            yp -= 1
            continue
        directions[xp][yp] = UP
        previous = UP
        xp -= 1
    while xp >= 0:
        directions[xp][0] = UP
        xp -= 1
    while yp >= 0:
        directions[0][yp] = LEFT
        yp -= 1
    x_alignment = []
    y_alignment = []
    xp = n - 1
    yp = m - 1
    while xp >= 0 and yp >= 0:
        direction = directions[xp][yp]
        if direction == DIAG:
            x_alignment.append(first[xp])
            y_alignment.append(second[yp])
            xp -= 1
            yp -= 1
        elif direction == UP:
            x_alignment.append(first[xp])
            y_alignment.append("-")
            xp -= 1
        else:
            x_alignment.append("-")
            y_alignment.append(second[yp])
            yp -= 1
    while xp >= 0:
        x_alignment.append(first[xp])
        y_alignment.append("-")
        xp -= 1
    while yp >= 0:
        x_alignment.append("-")
        y_alignment.append(second[yp])
        yp -= 1
    x_alignment.reverse()
    y_alignment.reverse()
    identity = 0
    similarity = 0
    for x_char, y_char in zip(x_alignment, y_alignment):
        if x_char == y_char:
            identity += 1
            similarity += 1
        elif x_char != "-" and y_char != "-" and \
                _score(x_char, y_char, matrix) > 0.0:
            similarity += 1
    length = len(x_alignment)
    score = max(match[n - 1][m - 1], xgap[n - 1][m - 1],
                ygap[n - 1][m - 1])
    return {
        "identity": identity,
        "similarity": similarity,
        "length": length,
        "score": score,
        "x_alignment": "".join(x_alignment),
        "y_alignment": "".join(y_alignment),
    }


def protein_similarity_matrix(fasta_path, out_path, log=None):
    if log is None:
        log = lambda message: None  # noqa: E731
    if not os.path.isfile(fasta_path):
        raise ValueError(f"FASTA not found: {fasta_path}")
    records = read_fasta(fasta_path, log=log)
    names = [name for name, _sequence in records]
    scores = []
    for first_name, first_sequence in records:
        row = []
        for second_name, second_sequence in records:
            result = align(first_sequence, second_sequence)
            row.append(result)
        scores.append(row)
        log(f"[ProtSim] {first_name}: correlated with "
            f"{len(records)} sequence(s)")
    with open(out_path, "w", encoding="utf-8", newline="\n") as writer:
        writer.write("\t" + "\t".join(names) + "\n")
        for index, name in enumerate(names):
            values = []
            for result in scores[index]:
                if result["length"]:
                    fraction = _f32(result["similarity"]) / _f32(
                        result["length"])
                    values.append(_format_percent(_f32(fraction * 100.0)))
                else:
                    values.append("0.00")
            writer.write(name + "\t" + "\t".join(values) + "\n")
    log(f"[ProtSim] {len(records)} sequence(s)")
    log(f"[ProtSim] Wrote {out_path}")
    return {"out_path": out_path, "sequences": len(records)}


# ==================== GTK page controller ====================

import gi

gi.require_version("Gtk", "4.0")
gi.require_version("Gdk", "4.0")
from gi.repository import Gdk, Gtk  # noqa: E402

from gntools.tools.gxf_page_base import GxfPageController  # noqa: E402
from gntools.tools.widgets import bind_file_chooser  # noqa: E402


class ProteinSimilarityController(GxfPageController):
    def setup(self):
        self.input_entry = self.builder.get_object("input_entry")
        self.input_btn = self.builder.get_object("input_btn")
        self.output_entry = self.builder.get_object("output_entry")
        self.output_btn = self.builder.get_object("output_btn")

        bind_file_chooser(
            self.input_btn, self.input_entry, self.window,
            mode="open", title="Select Protein FASTA",
        )
        bind_file_chooser(
            self.output_btn, self.output_entry, self.window,
            mode="save", title="Save Similarity Matrix",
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
            self._append_log(
                "[ProtSim] Error: select a protein FASTA file."
            )
            return
        output = self.output_entry.get_text().strip()
        if not output or os.path.isdir(output):
            directory = output or os.path.dirname(path) or "."
            output = os.path.join(directory, "ProteinSimilarity.tab")
        self._append_log(f"[ProtSim] Aligning {path} ...")

        def done(stats, error):
            if error is not None:
                self._append_log(f"[ProtSim] Error: {error}")
                self._set_result(
                    f"# Protein Pairwise Similarity Matrix\n\nError:\n{error}\n"
                )
                return
            self._append_log("[ProtSim] Done.")
            with open(stats["out_path"], "r", encoding="utf-8") as handle:
                preview = handle.read(100000)
            self._set_result(
                "# Protein Pairwise Similarity Matrix\n"
                f"Sequences: {stats['sequences']}\n"
                f"Output: {stats['out_path']}\n\n{preview}"
            )

        self.run_in_background(
            lambda: protein_similarity_matrix(
                path, output, log=self._append_log
            ),
            done,
        )
