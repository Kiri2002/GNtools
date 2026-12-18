# ab1_utils.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Shared ABI/Sanger trace reader for the Multi. Ab1 View and Align tools.

import os

BASE_COLORS = {
    "A": "#26a269",
    "C": "#1c71d8",
    "G": "#241f31",
    "T": "#e01b24",
    "N": "#77767b",
}


def read_ab1(path):
    if not os.path.isfile(path):
        raise ValueError(f"AB1 file not found: {path}")
    try:
        from Bio import SeqIO
    except ImportError as error:  # pragma: no cover - Biopython is required
        raise ValueError("Biopython is required to read AB1 files.") from error
    try:
        record = SeqIO.read(path, "abi")
    except Exception as error:
        raise ValueError(f"Cannot read {os.path.basename(path)}: {error}") \
            from error
    raw = record.annotations.get("abif_raw", {})
    channels = []
    for number in range(9, 13):
        key = f"DATA{number}"
        if key not in raw:
            raise ValueError(
                f"{os.path.basename(path)} has no {key} trace channel."
            )
        channels.append(list(raw[key]))
    positions = list(raw.get("PLOC2", ()))
    qualities = list(record.letter_annotations.get("phred_quality", []))
    sample = record.id if record.id not in ("<unknown id>", "") else \
        os.path.splitext(os.path.basename(path))[0]
    return {
        "path": path,
        "sample": sample,
        "bases": str(record.seq),
        "qualities": qualities,
        "positions": positions,
        "channels": channels,
        "length": max(len(channel) for channel in channels),
    }


def read_paths(list_path="", text=""):
    raw = ""
    if list_path:
        if not os.path.isfile(list_path):
            raise ValueError(f"File list not found: {list_path}")
        with open(list_path, "r", encoding="utf-8", errors="replace") as handle:
            raw = handle.read()
    else:
        raw = text or ""
    return [line.strip() for line in raw.splitlines()
            if line.strip() and not line.startswith("#")]
