# browse_matrix.py
#
# Copyright 2026 Kiri <kiri@vern.cc>
#
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Browse Matrix (Design Matrix Explorer): paged, aligned view of a large
# numeric/design table.  Reuses the table pager from big_file_preview.

from gntools.tools.big_file_preview import _PreviewerBase, table_page


class BrowseMatrixController(_PreviewerBase):
    def setup(self):
        super().setup()
        self.setup_paging()

    def _setup_options(self):
        self.sep_entry = self.builder.get_object("sep_entry")
        self.skip_entry = self.builder.get_object("skip_entry")
        self.rows_spin = self.builder.get_object("rows_spin")
        self.run_btn.connect("clicked", self._on_run_clicked)
        self.prev_button.set_sensitive(False)
        self.next_button.set_sensitive(False)

    def _on_run_clicked(self, _button):
        self._page = 0
        self._load_page()

    def _load_page(self):
        path = self._input_path()
        if path is None:
            return
        page = self._page
        self._append_log(f"[BrowseMatrix] Page {page + 1} ...")

        def done(result, error):
            if error is not None:
                self._append_log(f"[BrowseMatrix] Error: {error}")
                self._set_result(
                    f"# Browse Matrix\n\nError:\n{error}\n"
                )
                return
            text, has_next = result
            self._has_next = has_next
            self.prev_button.set_sensitive(page > 0)
            self.next_button.set_sensitive(has_next)
            self._append_log(
                f"[BrowseMatrix] Page {page + 1} shown"
                + (" (more available)." if has_next else " (end of file).")
            )
            self._set_result(
                f"# Browse Matrix — page {page + 1}\n\n" + text
            )

        self.run_in_background(
            lambda: table_page(
                path, page,
                separator=self.sep_entry.get_text() or "\\t",
                skip_prefix=self.skip_entry.get_text(),
                rows_per_page=int(self.rows_spin.get_value()),
            ),
            done,
        )
