# java_collections.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Emulation of java.util.HashSet iteration order for strings.
#
# Java's HashMap (which backs HashSet) stores entries in buckets indexed by
# ``hash(key) & (capacity - 1)``.  Iteration walks the buckets in index order
# and each bucket in insertion order; resizing splits buckets into low/high
# lists that keep their relative order.  This class reproduces that order for
# string keys, which several TBtools tools depend on for byte-identical output.

MASK32 = 0xFFFFFFFF


def java_string_hash(text):
    """Java's String.hashCode() as a signed 32-bit integer."""
    value = 0
    for char in text:
        value = (31 * value + ord(char)) & MASK32
    if value >= 0x80000000:
        value -= 0x100000000
    return value


def _spread(hash_value):
    unsigned = hash_value & MASK32
    return unsigned ^ (unsigned >> 16)


class JavaHashSet:
    """Iteration order of a java.util.HashSet populated by ``add``."""

    def __init__(self, capacity=16, load_factor=0.75):
        self._capacity = capacity
        self._load_factor = load_factor
        self._threshold = int(capacity * load_factor)
        self._buckets = [[] for _ in range(capacity)]
        self._members = set()
        self._size = 0

    def __len__(self):
        return self._size

    def __contains__(self, item):
        return item in self._members

    def add(self, item):
        if item in self._members:
            return False
        self._members.add(item)
        index = _spread(java_string_hash(item)) & (self._capacity - 1)
        self._buckets[index].append(item)
        self._size += 1
        if self._size > self._threshold:
            self._resize()
        return True

    def _resize(self):
        old_buckets = self._buckets
        self._capacity *= 2
        self._threshold = int(self._capacity * self._load_factor)
        self._buckets = [[] for _ in range(self._capacity)]
        for bucket in old_buckets:
            for item in bucket:
                index = _spread(java_string_hash(item)) & (
                    self._capacity - 1
                )
                self._buckets[index].append(item)

    def __iter__(self):
        for bucket in self._buckets:
            for item in bucket:
                yield item
