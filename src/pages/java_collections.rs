// Java `HashSet` iteration-order helpers used by TBtools-compatible tools.
//
// The Python reference simulates `java.util.HashSet` for strings so that
// aggregation order and floating-point sums stay stable. New Java-backed
// ports share this implementation instead of copying the bucket/resize logic.

use std::collections::HashSet;

fn java_string_hash(value: &str) -> u32 {
    let mut result = 0u32;
    for unit in value.encode_utf16() {
        result = result.wrapping_mul(31).wrapping_add(u32::from(unit));
    }
    result
}

fn java_spread(hash_value: u32) -> u32 {
    hash_value ^ (hash_value >> 16)
}

#[derive(Clone, Debug)]
pub(crate) struct JavaStringSet {
    capacity: usize,
    threshold: usize,
    buckets: Vec<Vec<String>>,
    members: HashSet<String>,
}

impl JavaStringSet {
    pub(crate) fn new() -> Self {
        Self {
            capacity: 16,
            threshold: 12,
            buckets: vec![Vec::new(); 16],
            members: HashSet::new(),
        }
    }

    pub(crate) fn add(&mut self, value: &str) -> bool {
        if self.members.contains(value) {
            return false;
        }
        let index = (java_spread(java_string_hash(value)) as usize) & (self.capacity - 1);
        self.buckets[index].push(value.to_string());
        self.members.insert(value.to_string());
        if self.members.len() > self.threshold {
            self.resize();
        }
        true
    }

    fn resize(&mut self) {
        let old_buckets = std::mem::take(&mut self.buckets);
        self.capacity *= 2;
        self.threshold = self.capacity * 3 / 4;
        self.buckets = vec![Vec::new(); self.capacity];
        for bucket in old_buckets {
            for value in bucket {
                let index = (java_spread(java_string_hash(&value)) as usize) & (self.capacity - 1);
                self.buckets[index].push(value);
            }
        }
    }

    pub(crate) fn iteration_order(&self) -> Vec<String> {
        self.buckets.iter().flatten().cloned().collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iteration_order_matches_java_hash_set_after_resize() {
        let mut set = JavaStringSet::new();
        for index in 1..=15 {
            set.add(&format!("S{index}"));
        }
        assert_eq!(
            set.iteration_order(),
            [
                "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S11", "S10", "S13", "S12", "S15", "S14",
                "S1", "S2"
            ]
        );
    }

    #[test]
    fn duplicates_do_not_change_membership_or_order() {
        let mut set = JavaStringSet::new();
        for value in ["TX1", "TX2", "TX3", "TX4", "TX2"] {
            set.add(value);
        }
        assert_eq!(set.iteration_order(), ["TX4", "TX1", "TX3", "TX2"]);
    }
}
