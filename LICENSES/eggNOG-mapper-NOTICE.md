# eggNOG-mapper attribution and license notice

GNtools includes a built-in implementation of the eggNOG protein-annotation
pipeline and an eggNOG database downloader. Those components are derived from
**eggNOG-mapper v2.1.14** (tag `v2.1.14`, commit
`6ec647a3f7dd2ceb9d7b0b4ce0a357acd2524f3e`,
<https://github.com/eggnogdb/eggnog-mapper>), by Jaime Huerta-Cepas and
contributors.

The derived parts of GNtools are:

- `src/pages/eggnog_engine.rs` — the protein input → DIAMOND hit → OG/tax-scope
  selection, co-ortholog set construction, and annotation aggregation pipeline.
- `src/pages/eggnog_download.rs` — the eggNOG database file layout and download
  endpoints.
- `src/pages/eggnog_taxonomy.tsv` — taxonomic level names, depths and the
  default `auto` tax-scope list, extracted from
  `eggnogmapper/annotation/tax_scopes/vars.py` and `all`.
- The `.emapper.annotations` output column layout and constants used by
  `src/pages/eggnog_annotation.rs`.

## Upstream license statements

The upstream v2.1.14 tree contains conflicting license statements:

- `LICENSE.txt` is the GNU Affero General Public License, version 3. A verbatim
  copy is included at
  [`LICENSES/eggNOG-mapper-LICENSE.txt`](eggNOG-mapper-LICENSE.txt).
- `setup.cfg` declares `license = GPLv3` and points `license_file` at
  `LICENSE.txt`.
- `emapper.py` sets `__license__ = "GPL v2"`, and `eggnogmapper/common.py`
  prints that eggNOG-mapper is distributed under "the GPL v2 terms".
- `eggnogmapper/common.py` states that the eggNOG v5.0 data are distributed
  under the Creative Commons Attribution Non-Commercial 4.0 license.

This notice records the upstream statements rather than resolving them. The
eggNOG-mapper-derived components are not relicensed by GNtools; their upstream
terms continue to apply. GNtools' own code remains licensed under
GPL-3.0-or-later, as stated in `COPYING` and the Cargo manifest.

The eggNOG database itself is not distributed with GNtools. The GO Annotation
and eggNOG-mapper (local) pages download the eggNOG 5.0.2 database from the
eggNOG project only when the user asks them to.
