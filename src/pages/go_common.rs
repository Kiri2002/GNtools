use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::hash::Hash;
use std::io::{BufWriter, Write};
use std::path::Path;

use super::table_cast::{py_splitlines, split_tab};

pub(crate) const NAMESPACE_MF: &str = "molecular_function";
pub(crate) const NAMESPACE_CC: &str = "cellular_component";
pub(crate) const NAMESPACE_BP: &str = "biological_process";

pub(crate) const ROOT_MF: u32 = 3674;
pub(crate) const ROOT_CC: u32 = 5575;
pub(crate) const ROOT_BP: u32 = 8150;

pub(crate) fn namespace_root(namespace: &str) -> Option<u32> {
    match namespace {
        NAMESPACE_MF => Some(ROOT_MF),
        NAMESPACE_CC => Some(ROOT_CC),
        NAMESPACE_BP => Some(ROOT_BP),
        _ => None,
    }
}

pub(crate) fn resolve_namespace(value: &str) -> Result<&str, String> {
    match value {
        "MF" => Ok(NAMESPACE_MF),
        "CC" => Ok(NAMESPACE_CC),
        "BP" => Ok(NAMESPACE_BP),
        NAMESPACE_MF | NAMESPACE_CC | NAMESPACE_BP => Ok(value),
        _ => Err(format!("Unknown GO namespace: {value:?}")),
    }
}

#[derive(Clone, Debug)]
pub(crate) struct OrderedMap<K, V> {
    map: HashMap<K, V>,
    order: Vec<K>,
}

impl<K, V> Default for OrderedMap<K, V> {
    fn default() -> Self {
        Self {
            map: HashMap::new(),
            order: Vec::new(),
        }
    }
}

impl<K, V> OrderedMap<K, V>
where
    K: Eq + Hash + Clone,
{
    pub(crate) fn new() -> Self {
        Self::default()
    }

    pub(crate) fn insert(&mut self, key: K, value: V) -> bool {
        let inserted = !self.map.contains_key(&key);
        if inserted {
            self.order.push(key.clone());
        }
        self.map.insert(key, value);
        inserted
    }

    pub(crate) fn get(&self, key: &K) -> Option<&V> {
        self.map.get(key)
    }

    pub(crate) fn get_mut(&mut self, key: &K) -> Option<&mut V> {
        self.map.get_mut(key)
    }

    pub(crate) fn contains_key(&self, key: &K) -> bool {
        self.map.contains_key(key)
    }

    pub(crate) fn keys(&self) -> &[K] {
        &self.order
    }

    pub(crate) fn len(&self) -> usize {
        self.order.len()
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.order.is_empty()
    }
}

fn java_spread(hash_value: u32) -> u32 {
    hash_value ^ (hash_value >> 16)
}

fn java_string_hash(value: &str) -> u32 {
    let mut result = 0u32;
    for unit in value.encode_utf16() {
        result = result.wrapping_mul(31).wrapping_add(unit as u32);
    }
    result
}

fn java_hash_order<K>(keys: &[K], hash: impl Fn(&K) -> u32) -> Vec<K>
where
    K: Eq + Hash + Clone,
{
    let mut capacity = 16usize;
    let mut threshold = 12usize;
    let mut buckets: Vec<Vec<K>> = vec![Vec::new(); capacity];
    let mut seen: HashSet<K> = HashSet::new();
    let mut size = 0usize;
    for key in keys {
        if !seen.insert(key.clone()) {
            continue;
        }
        let index = (java_spread(hash(key)) as usize) & (capacity - 1);
        buckets[index].push(key.clone());
        size += 1;
        if size > threshold {
            capacity *= 2;
            threshold = capacity * 3 / 4;
            let old_buckets = std::mem::take(&mut buckets);
            buckets = vec![Vec::new(); capacity];
            for bucket in old_buckets {
                for entry in bucket {
                    let index = (java_spread(hash(&entry)) as usize) & (capacity - 1);
                    buckets[index].push(entry);
                }
            }
        }
    }
    buckets.into_iter().flatten().collect()
}

pub(crate) fn java_int_order(keys: &[u32]) -> Vec<u32> {
    java_hash_order(keys, |value| *value)
}

pub(crate) fn java_string_order(keys: &[String]) -> Vec<String> {
    java_hash_order(keys, |value| java_string_hash(value))
}

pub(crate) fn format_go_num(go_num: u32) -> String {
    format!("GO:{go_num:07}")
}

#[derive(Clone, Debug, Default)]
pub(crate) struct GoTerm {
    pub(crate) id: u32,
    pub(crate) name: String,
    pub(crate) namespace: String,
    pub(crate) obsolete: bool,
    pub(crate) is_a: Vec<u32>,
    pub(crate) alt_ids: Vec<u32>,
    pub(crate) subsets: Vec<String>,
    pub(crate) part_of: Vec<u32>,
    pub(crate) regulates: Vec<u32>,
    pub(crate) positively_regulates: Vec<u32>,
    pub(crate) negatively_regulates: Vec<u32>,
}

pub(crate) struct GoDatabase {
    terms: HashMap<u32, GoTerm>,
    order: Vec<u32>,
    level_cache: HashMap<u32, u32>,
}

fn java_split_literal<'a>(text: &'a str, separator: &str) -> Vec<&'a str> {
    let mut parts: Vec<&str> = text.split(separator).collect();
    while parts.last() == Some(&"") {
        parts.pop();
    }
    parts
}

fn split_once_whitespace(line: &str) -> Option<&str> {
    let index = line.find(|character: char| character.is_whitespace())?;
    Some(line[index..].trim_start_matches(|character: char| character.is_whitespace()))
}

fn parse_go_number(line: &str, text: &str) -> Result<u32, String> {
    let parts = java_split_literal(text, ":");
    if parts.len() < 2 {
        return Err(format!("Malformed OBO line: {line:?}"));
    }
    parts[1]
        .trim()
        .parse::<u32>()
        .map_err(|_| format!("Malformed OBO line: {line:?}"))
}

fn obo_id(line: &str) -> Result<u32, String> {
    let parts = java_split_literal(line, ":");
    if parts.len() < 3 {
        return Err(format!("Malformed OBO line: {line:?}"));
    }
    parts[2]
        .trim()
        .parse::<u32>()
        .map_err(|_| format!("Malformed OBO line: {line:?}"))
}

fn make_term(lines: &[&str]) -> Result<Option<GoTerm>, String> {
    let mut term = GoTerm::default();
    let mut seen_id = false;
    for line in lines {
        if line.starts_with("[Term]") || line.is_empty() {
            continue;
        }
        if line.starts_with("id") {
            term.id = obo_id(line)?;
            seen_id = true;
            continue;
        }
        if line.starts_with("name:") {
            term.name = split_once_whitespace(line)
                .ok_or_else(|| format!("Malformed OBO line: {line:?}"))?
                .to_string();
            continue;
        }
        if line.starts_with("namespace") {
            term.namespace = split_once_whitespace(line)
                .ok_or_else(|| format!("Malformed OBO line: {line:?}"))?
                .to_string();
            continue;
        }
        if line.starts_with("def") || line.starts_with("comment") {
            continue;
        }
        if line.starts_with("is_obsolete") {
            term.obsolete = true;
            continue;
        }
        if line.starts_with("consider") || line.starts_with("replaced_by") {
            continue;
        }
        if line.starts_with("is_a") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() < 2 {
                return Err(format!("Malformed OBO line: {line:?}"));
            }
            term.is_a.push(parse_go_number(line, parts[1])?);
            continue;
        }
        if line.starts_with("alt_id") {
            term.alt_ids.push(obo_id(line)?);
            continue;
        }
        if line.starts_with("subset") {
            let subset = split_once_whitespace(line)
                .ok_or_else(|| format!("Malformed OBO line: {line:?}"))?;
            term.subsets.push(subset.to_string());
            continue;
        }
        if line.starts_with("synonym") || line.starts_with("xref") {
            continue;
        }
        if line.starts_with("relationship") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() < 3 {
                continue;
            }
            let relation = parts[1];
            let target = parse_go_number(line, parts[2])?;
            match relation {
                "part_of" => term.part_of.push(target),
                "regulates" => term.regulates.push(target),
                "positively_regulates" => term.positively_regulates.push(target),
                "negatively_regulates" => term.negatively_regulates.push(target),
                _ => {}
            }
        }
    }
    if seen_id { Ok(Some(term)) } else { Ok(None) }
}

impl GoDatabase {
    pub(crate) fn parse_obo(path: &Path) -> Result<Self, String> {
        if !path.is_file() {
            return Err(format!("go-basic.obo file not found: {}", path.display()));
        }
        let bytes = fs::read(path).map_err(|error| error.to_string())?;
        let text = String::from_utf8_lossy(&bytes);
        let lines = py_splitlines(&text);
        let mut terms: HashMap<u32, GoTerm> = HashMap::new();
        let mut order: Vec<u32> = Vec::new();
        let mut stanza: Option<Vec<&str>> = None;
        for line in lines {
            if line.contains("[Typedef]") {
                break;
            }
            if line.starts_with("[Term]") {
                if let Some(current) = stanza.take() {
                    if let Some(term) = make_term(&current)? {
                        if !terms.contains_key(&term.id) {
                            order.push(term.id);
                        }
                        terms.insert(term.id, term);
                    }
                }
                stanza = Some(Vec::new());
                continue;
            }
            if let Some(current) = stanza.as_mut() {
                current.push(line);
            }
        }
        if let Some(current) = stanza {
            if let Some(term) = make_term(&current)? {
                if !terms.contains_key(&term.id) {
                    order.push(term.id);
                }
                terms.insert(term.id, term);
            }
        }
        Ok(Self {
            terms,
            order,
            level_cache: HashMap::new(),
        })
    }

    pub(crate) fn get(&self, go_num: u32) -> Option<&GoTerm> {
        self.terms.get(&go_num)
    }

    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.terms.len()
    }

    pub(crate) fn java_term_order(&self) -> Vec<u32> {
        java_int_order(&self.order)
    }

    fn direct_parent_ids(term: &GoTerm) -> Vec<u32> {
        let mut parents = Vec::with_capacity(
            term.regulates.len()
                + term.negatively_regulates.len()
                + term.positively_regulates.len()
                + term.part_of.len()
                + term.is_a.len(),
        );
        parents.extend(&term.regulates);
        parents.extend(&term.negatively_regulates);
        parents.extend(&term.positively_regulates);
        parents.extend(&term.part_of);
        parents.extend(&term.is_a);
        parents
    }

    fn count_distance(&self, term_id: u32, counts: u32, out: &mut Vec<u32>) -> Result<(), String> {
        let Some(term) = self.terms.get(&term_id) else {
            return Err(format!("GO:{term_id:07} is not in the OBO database"));
        };
        for parent_id in &term.is_a {
            let Some(parent) = self.terms.get(parent_id) else {
                return Err(format!(
                    "OBO is_a target of GO:{term_id:07} is missing from the database"
                ));
            };
            if parent.obsolete {
                continue;
            }
            if parent.is_a.is_empty() {
                out.push(counts);
            } else {
                self.count_distance(parent.id, counts + 1, out)?;
            }
        }
        Ok(())
    }

    pub(crate) fn get_level(&mut self, go_num: u32) -> Result<u32, String> {
        if let Some(level) = self.level_cache.get(&go_num) {
            return Ok(*level);
        }
        if !self.terms.contains_key(&go_num) {
            return Err(format!("GO:{go_num:07} is not in the OBO database"));
        }
        let mut distances = Vec::new();
        self.count_distance(go_num, 2, &mut distances)?;
        let level = distances.into_iter().max().unwrap_or(0);
        self.level_cache.insert(go_num, level);
        Ok(level)
    }

    fn parse_ancestors(&self, term: &GoTerm, out: &mut Vec<u32>, stack: &mut HashSet<u32>) {
        for parent_id in Self::direct_parent_ids(term) {
            let Some(parent) = self.terms.get(&parent_id) else {
                continue;
            };
            if parent.obsolete || Self::direct_parent_ids(parent).is_empty() {
                continue;
            }
            out.push(parent.id);
            if stack.insert(parent.id) {
                self.parse_ancestors(parent, out, stack);
                stack.remove(&parent.id);
            }
        }
    }

    pub(crate) fn get_ancestor(&self, go_num: u32) -> Vec<u32> {
        let mut unique = vec![go_num];
        if let Some(term) = self.terms.get(&go_num) {
            if !term.obsolete {
                if let Some(root) = namespace_root(&term.namespace) {
                    unique.push(root);
                }
            }
            let mut ancestors = Vec::new();
            let mut stack = HashSet::new();
            stack.insert(term.id);
            self.parse_ancestors(term, &mut ancestors, &mut stack);
            let mut seen: HashSet<u32> = HashSet::new();
            for ancestor in ancestors {
                if seen.insert(ancestor) {
                    unique.push(ancestor);
                }
            }
        } else {
            for other_go in self.java_term_order() {
                if let Some(term) = self.terms.get(&other_go) {
                    if term.alt_ids.contains(&go_num) {
                        return self.get_ancestor(other_go);
                    }
                }
            }
        }
        unique
    }

    pub(crate) fn get_ancestor_list(&self, go_nums: &[u32]) -> Vec<u32> {
        let mut result = Vec::new();
        for &go_num in go_nums {
            result.extend(self.get_ancestor(go_num));
        }
        result
    }
}

#[derive(Clone)]
pub(crate) struct GoAnnotations {
    pub(crate) gene2go: OrderedMap<String, OrderedMap<u32, ()>>,
    pub(crate) go2genes: OrderedMap<u32, OrderedMap<String, ()>>,
    pub(crate) parsed_gene2go: OrderedMap<String, OrderedMap<u32, ()>>,
    pub(crate) parsed_go2genes: OrderedMap<u32, OrderedMap<String, ()>>,
}

impl GoAnnotations {
    pub(crate) fn new() -> Self {
        Self {
            gene2go: OrderedMap::new(),
            go2genes: OrderedMap::new(),
            parsed_gene2go: OrderedMap::new(),
            parsed_go2genes: OrderedMap::new(),
        }
    }

    pub(crate) fn set_go2genes(&mut self, go2genes: OrderedMap<u32, OrderedMap<String, ()>>) {
        let mut gene2go: OrderedMap<String, OrderedMap<u32, ()>> = OrderedMap::new();
        for go_num in java_int_order(go2genes.keys()) {
            let Some(genes) = go2genes.get(&go_num) else {
                continue;
            };
            for gene_id in java_string_order(genes.keys()) {
                if !gene2go.contains_key(&gene_id) {
                    gene2go.insert(gene_id.clone(), OrderedMap::new());
                }
                let _ = gene2go
                    .get_mut(&gene_id)
                    .expect("just inserted gene")
                    .insert(go_num, ());
            }
        }
        self.gene2go = gene2go;
        self.go2genes = go2genes;
    }

    pub(crate) fn set_gene2go(&mut self, gene2go: OrderedMap<String, OrderedMap<u32, ()>>) {
        let mut go2genes: OrderedMap<u32, OrderedMap<String, ()>> = OrderedMap::new();
        for gene_id in java_string_order(gene2go.keys()) {
            let Some(gene_gos) = gene2go.get(&gene_id) else {
                continue;
            };
            for go_num in java_int_order(gene_gos.keys()) {
                if !go2genes.contains_key(&go_num) {
                    go2genes.insert(go_num, OrderedMap::new());
                }
                let _ = go2genes
                    .get_mut(&go_num)
                    .expect("just inserted GO term")
                    .insert(gene_id.clone(), ());
            }
        }
        self.gene2go = gene2go;
        self.go2genes = go2genes;
    }

    pub(crate) fn read_gene2go(
        &mut self,
        path: &Path,
        log: &mut dyn FnMut(&str),
    ) -> Result<(), String> {
        if !path.is_file() {
            return Err(format!(
                "query2GO background file not found: {}",
                path.display()
            ));
        }
        let bytes = fs::read(path).map_err(|error| error.to_string())?;
        let text = String::from_utf8_lossy(&bytes);
        let mut go2genes: OrderedMap<u32, OrderedMap<String, ()>> = OrderedMap::new();
        for line in py_splitlines(&text) {
            let info = split_tab(line);
            if info.len() < 2 || info[1].is_empty() {
                log(&format!(
                    "[GOEnrich] Skip line with less than two columns: {line}"
                ));
                continue;
            }
            let gene_ids = java_split_literal(info[0], ",");
            let mut go_ids: Vec<String> = Vec::new();
            if info.len() > 2 {
                for column in &info[1..] {
                    if !column.is_empty() {
                        go_ids.push((*column).to_string());
                    }
                }
            } else {
                let separator = if info[1].contains(';') { ";" } else { "," };
                go_ids = java_split_literal(info[1], separator)
                    .into_iter()
                    .filter(|value| !value.is_empty())
                    .map(str::to_string)
                    .collect();
            }
            for gene_id in &gene_ids {
                for go_text in &go_ids {
                    let cleaned: String = go_text
                        .chars()
                        .filter(|character| matches!(character, 'G' | 'O' | ':' | '0'..='9'))
                        .collect();
                    if cleaned.is_empty() {
                        log(&format!("[GOEnrich] Seems not GO annotation info: {line}"));
                        continue;
                    }
                    let current = if cleaned.starts_with("GO:") {
                        let pieces = java_split_literal(&cleaned, ":");
                        if pieces.len() < 2 {
                            log(&format!("[GOEnrich] Seems not GO annotation info: {line}"));
                            continue;
                        }
                        pieces[1].to_string()
                    } else {
                        cleaned.clone()
                    };
                    if !current.chars().all(|character| character.is_ascii_digit()) {
                        log(&format!("[GOEnrich] Seems not GO annotation info: {line}"));
                        continue;
                    }
                    let Ok(go_num) = current.parse::<u32>() else {
                        log(&format!("[GOEnrich] Seems not GO annotation info: {line}"));
                        continue;
                    };
                    if !go2genes.contains_key(&go_num) {
                        go2genes.insert(go_num, OrderedMap::new());
                    }
                    let _ = go2genes
                        .get_mut(&go_num)
                        .expect("just inserted GO term")
                        .insert(gene_id.to_string(), ());
                }
            }
        }
        self.set_go2genes(go2genes);
        log(&format!(
            "[GOEnrich] Background: {} genes, {} GO terms",
            self.gene2go.len(),
            self.go2genes.len()
        ));
        Ok(())
    }

    pub(crate) fn parse_all_go(
        &mut self,
        database: &GoDatabase,
        go_slim: Option<&str>,
        log: &mut dyn FnMut(&str),
    ) {
        let mut parsed: OrderedMap<String, OrderedMap<u32, ()>> = OrderedMap::new();
        for gene_id in java_string_order(self.gene2go.keys()) {
            let Some(gene_gos) = self.gene2go.get(&gene_id) else {
                continue;
            };
            let go_list = java_int_order(gene_gos.keys());
            let ancestors = database.get_ancestor_list(&go_list);
            let mut gos: OrderedMap<u32, ()> = OrderedMap::new();
            for ancestor in ancestors {
                let _ = gos.insert(ancestor, ());
            }
            if let Some(go_slim) = go_slim {
                let mut slim_gos: OrderedMap<u32, ()> = OrderedMap::new();
                for go_num in java_int_order(gos.keys()) {
                    let Some(term) = database.get(go_num) else {
                        continue;
                    };
                    if term.subsets.iter().any(|subset| subset == go_slim) {
                        let _ = slim_gos.insert(go_num, ());
                    }
                }
                if !slim_gos.is_empty() {
                    parsed.insert(gene_id, slim_gos);
                } else {
                    log(&format!(
                        "[GOEnrich] Gene without slim GO annotation: {gene_id}"
                    ));
                }
            } else {
                parsed.insert(gene_id, gos);
            }
        }
        self.parsed_gene2go = parsed;

        let mut parsed_go2genes: OrderedMap<u32, OrderedMap<String, ()>> = OrderedMap::new();
        for gene_id in java_string_order(self.parsed_gene2go.keys()) {
            let Some(gene_gos) = self.parsed_gene2go.get(&gene_id) else {
                continue;
            };
            for go_num in java_int_order(gene_gos.keys()) {
                if !parsed_go2genes.contains_key(&go_num) {
                    parsed_go2genes.insert(go_num, OrderedMap::new());
                }
                let _ = parsed_go2genes
                    .get_mut(&go_num)
                    .expect("just inserted GO term")
                    .insert(gene_id.clone(), ());
            }
        }
        self.parsed_go2genes = parsed_go2genes;
        log(&format!(
            "[GOEnrich] Parsed annotations: {} genes, {} GO terms",
            self.parsed_gene2go.len(),
            self.parsed_go2genes.len()
        ));
    }

    pub(crate) fn write_parsed_go(
        &self,
        database: &GoDatabase,
        path: &Path,
        log: &mut dyn FnMut(&str),
    ) -> Result<(), String> {
        let file = File::create(path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(file);
        for go_num in java_int_order(self.parsed_go2genes.keys()) {
            let Some(term) = database.get(go_num) else {
                log(&format!(
                    "[GOEnrich] Skip GO:{go_num:07}: not in the OBO file (needed for GO slim only if it is a slim term)"
                ));
                continue;
            };
            let Some(genes) = self.parsed_go2genes.get(&go_num) else {
                continue;
            };
            let mut gene_text = String::new();
            for gene_id in java_string_order(genes.keys()) {
                gene_text.push_str(&gene_id);
                gene_text.push(',');
            }
            writeln!(
                writer,
                "{go_num}\t{}\t{}\t{}",
                term.namespace, term.name, gene_text
            )
            .map_err(|error| error.to_string())?;
        }
        writer.flush().map_err(|error| error.to_string())
    }
}

#[derive(Clone, Debug)]
pub(crate) struct GoLevelRow {
    pub(crate) go_num: u32,
    pub(crate) name: String,
    pub(crate) namespace: String,
    pub(crate) counts: usize,
}

#[derive(Clone, Debug)]
pub(crate) struct GoCompareRow {
    pub(crate) namespace: String,
    pub(crate) counts: usize,
    pub(crate) label: String,
    pub(crate) name: String,
    pub(crate) percent: f64,
    pub(crate) annotated: usize,
    pub(crate) go_num: u32,
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-go-common-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    pub(crate) fn obo_text() -> &'static str {
        "format-version: 1.2\n\n[Term]\nid: GO:0008150\nname: biological_process\nnamespace: biological_process\n\n[Term]\nid: GO:0003674\nname: molecular_function\nnamespace: molecular_function\n\n[Term]\nid: GO:0005575\nname: cellular_component\nnamespace: cellular_component\n\n[Term]\nid: GO:0000001\nname: gene one\nnamespace: biological_process\nis_a: GO:0008150 ! biological_process\n\n[Term]\nid: GO:0000002\nname: gene two\nnamespace: biological_process\nis_a: GO:0000001 ! gene one\nrelationship: part_of GO:0000001 ! gene one\n\n[Term]\nid: GO:0000003\nname: obsolete one\nnamespace: biological_process\nis_obsolete: true\n\n[Typedef]\nid: part_of\nname: part of\n"
    }

    pub(crate) fn write_fixtures(work: &Path) -> (PathBuf, PathBuf) {
        let obo = work.join("go-basic.obo");
        let query = work.join("query2GO.tsv");
        fs::write(&obo, obo_text()).unwrap();
        fs::write(
            &query,
            "A\tGO:0000002\nB\tGO:0000001,GO:0000002\nC\t0000002;0000003;GO:0000003\n",
        )
        .unwrap();
        (obo, query)
    }

    #[test]
    fn parses_obo_terms_relationships_and_stops_at_typedef() {
        let work = temp_dir("obo");
        let (obo, _) = write_fixtures(&work);
        let database = GoDatabase::parse_obo(&obo).unwrap();
        assert_eq!(database.len(), 6);
        let term = database.get(2).unwrap();
        assert_eq!(term.name, "gene two");
        assert_eq!(term.is_a, vec![1]);
        assert_eq!(term.part_of, vec![1]);
        assert!(database.get(3).unwrap().obsolete);
        assert!(database.get(8150).unwrap().is_a.is_empty());
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn computes_levels_and_ancestors_with_java_order() {
        let work = temp_dir("levels");
        let (obo, _) = write_fixtures(&work);
        let mut database = GoDatabase::parse_obo(&obo).unwrap();
        assert_eq!(database.get_level(8150).unwrap(), 0);
        assert_eq!(database.get_level(1).unwrap(), 2);
        assert_eq!(database.get_level(2).unwrap(), 3);
        assert_eq!(database.get_level(3).unwrap(), 0);
        assert_eq!(database.get_ancestor(2), vec![2, 8150, 1]);
        assert_eq!(database.get_ancestor(3), vec![3]);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn parses_background_and_propagates_ancestors_in_python_order() {
        let work = temp_dir("annotations");
        let (obo, query) = write_fixtures(&work);
        let database = GoDatabase::parse_obo(&obo).unwrap();
        let mut annotations = GoAnnotations::new();
        let mut logs = Vec::new();
        annotations
            .read_gene2go(&query, &mut |message| logs.push(message.to_string()))
            .unwrap();
        annotations.parse_all_go(&database, None, &mut |message| {
            logs.push(message.to_string())
        });
        assert_eq!(annotations.gene2go.len(), 3);
        assert_eq!(annotations.go2genes.len(), 3);
        assert_eq!(annotations.parsed_gene2go.len(), 3);
        assert_eq!(annotations.parsed_go2genes.len(), 4);
        assert_eq!(
            java_string_order(annotations.parsed_gene2go.keys()),
            vec!["A".to_string(), "B".to_string(), "C".to_string()]
        );
        assert_eq!(
            java_int_order(
                annotations
                    .parsed_gene2go
                    .get(&"A".to_string())
                    .unwrap()
                    .keys()
            ),
            vec![1, 2, 8150]
        );
        assert_eq!(
            java_int_order(annotations.parsed_go2genes.keys()),
            vec![1, 2, 3, 8150]
        );
        assert!(
            logs.iter()
                .any(|line| line.contains("Background: 3 genes, 3 GO terms"))
        );
        let _ = fs::remove_dir_all(work);
    }
}
