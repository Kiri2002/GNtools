import re
from pathlib import Path
import gi

gi.require_version("Gtk", "4.0")
from gi.repository import Gtk


def to_snake(name: str) -> str:
    name = name.strip()
    name = re.sub(r"[^\w\u4e00-\u9fff]+", "_", name, flags=re.UNICODE)
    name = re.sub(r"_+", "_", name).strip("_").lower()
    return name or "untitled"


class PageLoader:
    # 增加 app_window 参数
    def __init__(self, pages_dir: Path, app_window: Gtk.Window = None):
        self.pages_dir = pages_dir
        self.app_window = app_window
        self._cache: dict[tuple[str, ...], Gtk.Widget] = {}
        self._closed_history: list[tuple[tuple[str, ...], str]] = []

    def ui_path(self, menu_path: tuple[str, ...], title: str) -> Path:
        dir_path = self.pages_dir.joinpath(*[to_snake(p) for p in menu_path])
        return dir_path / f"{to_snake(title)}.ui"

    def _make_text_selectable(self, widget):
        if isinstance(widget, Gtk.Label):
            widget.set_selectable(True)
        elif isinstance(widget, Gtk.TextView):
            if not widget.get_editable():
                widget.set_can_focus(True)
                widget.set_cursor_visible(False)

        child = widget.get_first_child()
        while child:
            self._make_text_selectable(child)
            child = child.get_next_sibling()

    def _find_result_notebook(self, builder):
        result_textview = builder.get_object("result_textview")
        if result_textview is None:
            return None
        parent = result_textview.get_parent()
        while parent is not None:
            if isinstance(parent, Gtk.Notebook):
                return parent
            parent = parent.get_parent()
        return None

    def _wrap_page(self, page, result_notebook):
        # Pages are tall, form-like tool panels. Put the whole page in a
        # vertical scroller so the window itself does not grow to fit every
        # input frame and result panel.
        page.set_hexpand(True)
        page.set_vexpand(True)
        if result_notebook is not None:
            # Let the output panel take the remaining height instead of using
            # the old fixed height-request from the page XML. When the page is
            # taller than the window, the outer scroller handles scrolling.
            result_notebook.set_size_request(-1, -1)
            result_notebook.set_vexpand(True)

        scroller = Gtk.ScrolledWindow()
        scroller.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        scroller.set_hexpand(True)
        scroller.set_vexpand(True)
        scroller.set_child(page)
        scroller._page_root = page
        scroller._result_notebook = result_notebook
        page._page_scroller = scroller
        page._result_notebook = result_notebook
        return scroller

    def load(self, menu_path: tuple[str, ...], title: str) -> Gtk.Widget:
        key = menu_path + (title,)
        if key in self._cache:
            return self._cache[key]

        path = self.ui_path(menu_path, title)
        if not path.exists():
            page = Gtk.Label(label=f"Page not found:\n{path}")
            print(f"[PageLoader] UI not found for '{title}': {path}", flush=True)
            self._cache[key] = page
            return page

        print(f"[PageLoader] Loading '{title}' <- {path}", flush=True)
        builder = Gtk.Builder()
        try:
            builder.add_from_file(str(path))
        except Exception as e:
            import traceback

            print(f"[PageLoader Error] Failed to parse UI '{path}': {e}", flush=True)
            traceback.print_exc()
            page = Gtk.Label(label=f"Error loading UI:\n{path}\n\n{e}")
            self._cache[key] = page
            return page

        page = builder.get_object("page_root")
        if page is None:
            raise RuntimeError(f"Page ui missing #page_root: {path}")

        title_label = builder.get_object("page_title")
        if title_label is not None:
            title_label.set_label(title)
        desc_label = builder.get_object("page_description")
        if desc_label is not None:
            desc_label.set_label(" / ".join(menu_path + (title,)))

        # 全局文本可选
        self._make_text_selectable(page)

        # 挂载专属 Controller
        try:
            if title == "Fasta Extract (Recommended)":
                from gntools.tools.fasta_extract_recommended import (
                    FastaExtractRecommendedController,
                )

                page.controller = FastaExtractRecommendedController(builder, page)
            elif title == "Blast Zone":
                from gntools.tools.blast_zone import BlastZoneController

                # 将主窗口传递给 BlastZoneController
                page.controller = BlastZoneController(builder, page, self.app_window)
            elif title == "Fasta Subseq (Basic)":
                from gntools.tools.fasta_subseq import FastaSubseqController

                page.controller = FastaSubseqController(
                    builder, page, self.app_window
                )
            elif title == "Fasta Stats":
                from gntools.tools.fasta_stats import FastaStatsController

                page.controller = FastaStatsController(
                    builder, page, self.app_window
                )
            elif title == "Sequence Manipulate (Rev&Comp)":
                from gntools.tools.sequence_manipulate import (
                    SequenceManipulateController,
                )

                page.controller = SequenceManipulateController(
                    builder, page, self.app_window
                )
            elif title == "ID Simplify":
                from gntools.tools.id_simplify import IDSimplifyController

                page.controller = IDSimplifyController(
                    builder, page, self.app_window
                )
            elif title == "ID Rename":
                from gntools.tools.id_rename import IDRenameController

                page.controller = IDRenameController(
                    builder, page, self.app_window
                )
            elif title == "ID Prefix":
                from gntools.tools.id_prefix import IDPrefixController

                page.controller = IDPrefixController(
                    builder, page, self.app_window
                )
            elif title == "Fasta to Table Convert":
                from gntools.tools.fasta_to_table_convert import FastaToTableController

                page.controller = FastaToTableController(
                    builder, page, self.app_window
                )
            elif title == "Merge and Split":
                from gntools.tools.merge_and_split import MergeSplitController

                page.controller = MergeSplitController(
                    builder, page, self.app_window
                )
            elif title == "Fasta Get Representative":
                from gntools.tools.fasta_get_representative import (
                    FastaGetRepresentativeController,
                )

                page.controller = FastaGetRepresentativeController(
                    builder, page, self.app_window
                )
            elif title == "Sequence Pattern Locate":
                from gntools.tools.sequence_pattern_locate import (
                    SequencePatternLocateController,
                )

                page.controller = SequencePatternLocateController(
                    builder, page, self.app_window
                )
            elif title == "SSRminer":
                from gntools.tools.ssrminer import SSRMinerController

                page.controller = SSRMinerController(
                    builder, page, self.app_window
                )
            elif title == "Fasta Window Stat":
                from gntools.tools.fasta_window_stat import FastaWindowStatController

                page.controller = FastaWindowStatController(
                    builder, page, self.app_window
                )
            elif title == "NCBI Sequence Download (Basic)":
                from gntools.tools.ncbi_sequence_download_basic import (
                    NcbiSequenceDownloadBasicController,
                )

                page.controller = NcbiSequenceDownloadBasicController(
                    builder, page, self.app_window
                )
            elif title == "Bulk NCBI Sequence Download (Advanced)":
                from gntools.tools.bulk_ncbi_sequence_download_advanced import (
                    BulkNcbiSequenceDownloadAdvancedController,
                )

                page.controller = BulkNcbiSequenceDownloadAdvancedController(
                    builder, page, self.app_window
                )
            elif title == "NCBI Smart Mixed-ID Fetch (Detect+Convert)":
                from gntools.tools.ncbi_smart_mixed_id_fetch import (
                    NcbiSmartMixedIdFetchController,
                )

                page.controller = NcbiSmartMixedIdFetchController(
                    builder, page, self.app_window
                )
            elif title == "GenBank to Fasta":
                from gntools.tools.genbank_to_fasta import GenBankToFastaController

                page.controller = GenBankToFastaController(
                    builder, page, self.app_window
                )
            elif title == "Complete/Partial ORF Predict (Single Mode)":
                from gntools.tools.complete_partial_orf_predict_single_mode import (
                    CompletePartialOrfPredictSingleModeController,
                )

                page.controller = CompletePartialOrfPredictSingleModeController(
                    builder, page, self.app_window
                )
            elif title == "Complete ORF Predict (Batch Mode)":
                from gntools.tools.complete_orf_predict_batch_mode import (
                    CompleteOrfPredictBatchModeController,
                )

                page.controller = CompleteOrfPredictBatchModeController(
                    builder, page, self.app_window
                )
            elif title == "Batch Translate CDS to Protein":
                from gntools.tools.batch_translate_cds_to_protein import (
                    BatchTranslateCdsToProteinController,
                )

                page.controller = BatchTranslateCdsToProteinController(
                    builder, page, self.app_window
                )
            elif title == "Six Frame Translate":
                from gntools.tools.six_frame_translate import SixFrameTranslateController

                page.controller = SixFrameTranslateController(
                    builder, page, self.app_window
                )
            elif title == "Primer Check (Simple e-PCR)":
                from gntools.tools.primer_check import PrimerCheckController

                page.controller = PrimerCheckController(
                    builder, page, self.app_window
                )
            elif title == "GXF Sequences Extract":
                from gntools.tools.gxf_sequences_extract import (
                    GxfSequencesExtractController,
                )

                page.controller = GxfSequencesExtractController(
                    builder, page, self.app_window
                )
            elif title == "GXF Genome Match Test":
                from gntools.tools.gxf_genome_match_test import (
                    GxfGenomeMatchTestController,
                )

                page.controller = GxfGenomeMatchTestController(
                    builder, page, self.app_window
                )
            elif title == "GXF Gene Position & Info. Extract":
                from gntools.tools.gxf_gene_position_info_extract import (
                    GxfGenePositionInfoExtractController,
                )

                page.controller = GxfGenePositionInfoExtractController(
                    builder, page, self.app_window
                )
            elif title == "GXF Re-build from Sequences":
                from gntools.tools.gxf_re_build_from_sequences import (
                    GxfReBuildFromSequencesController,
                )

                page.controller = GxfReBuildFromSequencesController(
                    builder, page, self.app_window
                )
            elif title == "GXF ID Prefix":
                from gntools.tools.gxf_id_prefix import GxfIdPrefixController

                page.controller = GxfIdPrefixController(
                    builder, page, self.app_window
                )
            elif title == "GXF Rename":
                from gntools.tools.gxf_rename import GxfRenameController

                page.controller = GxfRenameController(
                    builder, page, self.app_window
                )
            elif title == "GXF Select":
                from gntools.tools.gxf_select import GxfSelectController

                page.controller = GxfSelectController(
                    builder, page, self.app_window
                )
            elif title == "GXF mRNA Feature Re-calc":
                from gntools.tools.gxf_mrna_feature_re_calc import (
                    GxfMrnaFeatureReCalcController,
                )

                page.controller = GxfMrnaFeatureReCalcController(
                    builder, page, self.app_window
                )
            elif title == "GXF Region Overlap":
                from gntools.tools.gxf_region_overlap import (
                    GxfRegionOverlapController,
                )

                page.controller = GxfRegionOverlapController(
                    builder, page, self.app_window
                )
            elif title == "GXF Representative mRNA ID Select":
                from gntools.tools.gxf_representative_id import (
                    GxfRepresentativeIdController,
                )

                page.controller = GxfRepresentativeIdController(
                    builder, page, self.app_window
                )
            elif title == "Representative GXF Obtain":
                from gntools.tools.gxf_representative_gxf import (
                    GxfRepresentativeGxfController,
                )

                page.controller = GxfRepresentativeGxfController(
                    builder, page, self.app_window
                )
            elif title == "Gene Density Profile":
                from gntools.tools.gxf_gene_density import GxfGeneDensityController

                page.controller = GxfGeneDensityController(
                    builder, page, self.app_window
                )
            elif title == "GXF Quick Diagnosis":
                from gntools.tools.gxf_quick_diagnosis import (
                    GxfQuickDiagnosisController,
                )

                page.controller = GxfQuickDiagnosisController(
                    builder, page, self.app_window
                )
            elif title == "GXF Phase Check":
                from gntools.tools.gxf_phase_check import GxfPhaseCheckController

                page.controller = GxfPhaseCheckController(
                    builder, page, self.app_window
                )
            elif title == "Zip Utils (split volumes)":
                from gntools.tools.zip_utils import SplitZipUtilsController

                page.controller = SplitZipUtilsController(
                    builder, page, self.app_window
                )
            elif title == "Zip Utils":
                from gntools.tools.zip_utils import ZipUtilsController

                page.controller = ZipUtilsController(
                    builder, page, self.app_window
                )
            elif title == "Table Merge":
                from gntools.tools.table_merge import TableMergeController

                page.controller = TableMergeController(
                    builder, page, self.app_window
                )
            elif title == "Table Column(Batch) Manipulate":
                from gntools.tools.table_column_batch_select import (
                    TableColumnBatchSelectController,
                )

                page.controller = TableColumnBatchSelectController(
                    builder, page, self.app_window
                )
            elif title == "Discrete Color Scheme Generator":
                from gntools.tools.discrete_color_scheme import (
                    DiscreteColorSchemeController,
                )

                page.controller = DiscreteColorSchemeController(
                    builder, page, self.app_window
                )
            elif title == "GFA Viz":
                from gntools.tools.gfa_viz import GfaVizController

                page.controller = GfaVizController(
                    builder, page, self.app_window
                )
            elif title == "PAF Ref. Cov Calc":
                from gntools.tools.paf_ref_cov import PafRefCovController

                page.controller = PafRefCovController(
                    builder, page, self.app_window
                )
            elif title == "Genome Gene Dotplot":
                from gntools.tools.gene_dotplot import GeneDotplotController

                page.controller = GeneDotplotController(
                    builder, page, self.app_window
                )
            elif title == "Merge BAM by Region Coverage":
                from gntools.tools.merge_bam_region import (
                    MergeBamRegionController,
                )

                page.controller = MergeBamRegionController(
                    builder, page, self.app_window
                )
            elif title == "BAM State Assessor":
                from gntools.tools.bam_state_assessor import (
                    BamStateAssessorController,
                )

                page.controller = BamStateAssessorController(
                    builder, page, self.app_window
                )
            elif title == "BAM File View":
                from gntools.tools.bam_view_wig import BamFileViewController

                page.controller = BamFileViewController(
                    builder, page, self.app_window
                )
            elif title == "BAM to Wlg":
                from gntools.tools.bam_view_wig import BamToWigController

                page.controller = BamToWigController(
                    builder, page, self.app_window
                )
            elif title == "BAM SubSet":
                from gntools.tools.bam_subset import BamSubSetController

                page.controller = BamSubSetController(
                    builder, page, self.app_window
                )
            elif title == "SAM/BAM/CRAM BIN Cov":
                from gntools.tools.hts_bin_cov import SamBamBinCovController

                page.controller = SamBamBinCovController(
                    builder, page, self.app_window
                )
            elif title == "VCF BIN Cov":
                from gntools.tools.hts_bin_cov import VcfBinCovController

                page.controller = VcfBinCovController(
                    builder, page, self.app_window
                )
            elif title == "PPI Predict":
                from gntools.tools.ppi_predict import PpiPredictController

                page.controller = PpiPredictController(
                    builder, page, self.app_window
                )
            elif title == "Pseudo Synteny Gene Block":
                from gntools.tools.pseudo_synteny_block import (
                    PseudoSyntenyController,
                )

                page.controller = PseudoSyntenyController(
                    builder, page, self.app_window
                )
            elif title == "MUSCLE Wrapper":
                from gntools.tools.phylo_wrappers import MuscleWrapperController

                page.controller = MuscleWrapperController(
                    builder, page, self.app_window
                )
            elif title == "MUSCLE Wrapper Version.5":
                from gntools.tools.phylo_wrappers import MuscleV5Controller

                page.controller = MuscleV5Controller(
                    builder, page, self.app_window
                )
            elif title == "trimAL Wrapper":
                from gntools.tools.phylo_wrappers import (
                    TrimalWrapperController,
                )

                page.controller = TrimalWrapperController(
                    builder, page, self.app_window
                )
            elif title == "IQ-Tree Wrapper":
                from gntools.tools.phylo_wrappers import (
                    IQTreeWrapperController,
                )

                page.controller = IQTreeWrapperController(
                    builder, page, self.app_window
                )
            elif title == "Fetch a TimeTree":
                from gntools.tools.fetch_timetree import FetchTimeTreeController

                page.controller = FetchTimeTreeController(
                    builder, page, self.app_window
                )
            elif title == "Find Gene Block Evolutionary Path by Gene Pairs":
                from gntools.tools.synteny_path import SyntenyPathController

                page.controller = SyntenyPathController(
                    builder, page, self.app_window
                )
            elif title == "Map Genes on Genome from Sequence Files":
                from gntools.tools.map_genes_on_genome import (
                    MapGenesOnGenomeController,
                )

                page.controller = MapGenesOnGenomeController(
                    builder, page, self.app_window
                )
            elif title == "Multi. Ab1 Align":
                from gntools.tools.ab1_align import Ab1AlignController

                page.controller = Ab1AlignController(
                    builder, page, self.app_window
                )
            elif title == "Multi. Ab1 View":
                from gntools.tools.ab1_view import Ab1ViewController

                page.controller = Ab1ViewController(
                    builder, page, self.app_window
                )
            elif title == "Multiple Micro-synteny View":
                from gntools.tools.micro_synteny_view import (
                    MicroSyntenyViewController,
                )

                page.controller = MicroSyntenyViewController(
                    builder, page, self.app_window
                )
            elif title == "Unlimited Synteny Plot for MCScanX":
                from gntools.tools.micro_synteny_plot import (
                    UnlimitedSyntenyController,
                )

                page.controller = UnlimitedSyntenyController(
                    builder, page, self.app_window
                )
            elif title == "e-GelImage":
                from gntools.tools.egel_image import EGelImageController

                page.controller = EGelImageController(
                    builder, page, self.app_window
                )
            elif title == "Genome Assembly Sequencing Data Size Recommend":
                from gntools.tools.sequencing_data_recommend import (
                    SequencingDataRecommendController,
                )

                page.controller = SequencingDataRecommendController(
                    builder, page, self.app_window
                )
            elif title == "Genome Analysis Init":
                from gntools.tools.genome_analysis_init import (
                    GenomeAnalysisInitController,
                )

                page.controller = GenomeAnalysisInitController(
                    builder, page, self.app_window
                )
            elif title == "UpSet Plot (Batch)":
                from gntools.tools.upset_plot_batch import (
                    UpsetBatchController,
                )

                page.controller = UpsetBatchController(
                    builder, page, self.app_window
                )
            elif title == "Multiple eFP Browser":
                from gntools.tools.efp_browser_multiple import (
                    MultipleEfpController,
                )

                page.controller = MultipleEfpController(
                    builder, page, self.app_window
                )
            elif title == "eFP Browser":
                from gntools.tools.efp_browser import EfpBrowserController

                page.controller = EfpBrowserController(
                    builder, page, self.app_window
                )
            elif title == "Prepare TGA Info. Files":
                from gntools.tools.tga_color_code import (
                    TgaColorCodeController,
                )

                page.controller = TgaColorCodeController(
                    builder, page, self.app_window
                )
            elif title == "Dual Systemy Plot for MCscanX":
                from gntools.tools.dual_synteny_plot import (
                    DualSyntenyController,
                )

                page.controller = DualSyntenyController(
                    builder, page, self.app_window
                )
            elif title == "Multiple Synteny Plot":
                from gntools.tools.multiple_synteny_plot import (
                    MultipleSyntenyController,
                )

                page.controller = MultipleSyntenyController(
                    builder, page, self.app_window
                )
            elif title == "Text Transformat for Micro-Synteny View":
                from gntools.tools.micro_synteny_format import (
                    MicroSyntenyFormatController,
                )

                page.controller = MicroSyntenyFormatController(
                    builder, page, self.app_window
                )
            elif title == "Text Merge for MCScanX":
                from gntools.tools.mcscanx_text_merge import (
                    McscanxTextMergeController,
                )

                page.controller = McscanxTextMergeController(
                    builder, page, self.app_window
                )
            elif title == "Genome Length Filter":
                from gntools.tools.genome_length_filter import (
                    GenomeLengthFilterController,
                )

                page.controller = GenomeLengthFilterController(
                    builder, page, self.app_window
                )
            elif title == "PAF Viz":
                from gntools.tools.paf_viz import PafVizController

                page.controller = PafVizController(
                    builder, page, self.app_window
                )
            elif title == "Random Item/Figure Select":
                from gntools.tools.random_item_select import (
                    RandomItemSelectController,
                )

                page.controller = RandomItemSelectController(
                    builder, page, self.app_window
                )
            elif title == "ColorPicker":
                from gntools.tools.color_picker import ColorPickerController

                page.controller = ColorPickerController(
                    builder, page, self.app_window
                )
            elif title == "Browse Matrix (Design Matrix Explorer)":
                from gntools.tools.browse_matrix import BrowseMatrixController

                page.controller = BrowseMatrixController(
                    builder, page, self.app_window
                )
            elif title == "SeqLogo":
                from gntools.tools.seq_logo import SeqLogoController

                page.controller = SeqLogoController(
                    builder, page, self.app_window
                )
            elif title == "Grouped Distribution Plot":
                from gntools.tools.grouped_distribution import (
                    GroupedDistributionController,
                )

                page.controller = GroupedDistributionController(
                    builder, page, self.app_window
                )
            elif title == "Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))":
                from gntools.tools.motif_pattern import (
                    MotifPatternController,
                )

                page.controller = MotifPatternController(
                    builder, page, self.app_window
                )
            elif title == "Generate Motif Matrix from Sequences":
                from gntools.tools.motif_matrix_generate import (
                    MotifMatrixController,
                )

                page.controller = MotifMatrixController(
                    builder, page, self.app_window
                )
            elif title == "MEME/MAST Xml to Tab":
                from gntools.tools.meme_mast_xml_to_tab import (
                    MemeMastXmlToTabController,
                )

                page.controller = MemeMastXmlToTabController(
                    builder, page, self.app_window
                )
            elif title == "Simple PlantCARE Classify":
                from gntools.tools.plantcare_classify import (
                    PlantCareClassifyController,
                )

                page.controller = PlantCareClassifyController(
                    builder, page, self.app_window
                )
            elif title == "Parse MAST XML File":
                from gntools.tools.mast_xml_parse import (
                    MastXmlParseController,
                )

                page.controller = MastXmlParseController(
                    builder, page, self.app_window
                )
            elif title == "Visualize Pfam Result (from InterPro Web)":
                from gntools.tools.interpro_pfam_view import (
                    InterProPfamViewController,
                )

                page.controller = InterProPfamViewController(
                    builder, page, self.app_window
                )
            elif title == "Visualize Domain Pattern (from NCBI Batch-CDD)":
                from gntools.tools.cdd_domain_view import (
                    CddDomainViewController,
                )

                page.controller = CddDomainViewController(
                    builder, page, self.app_window
                )
            elif title == "Gene Structure View (Advanced)":
                from gntools.tools.gene_structure_advanced import (
                    GeneStructureAdvancedController,
                )

                page.controller = GeneStructureAdvancedController(
                    builder, page, self.app_window
                )
            elif title == "Basic Biosequence View":
                from gntools.tools.biosequence_view import (
                    BiosequenceViewController,
                )

                page.controller = BiosequenceViewController(
                    builder, page, self.app_window
                )
            elif title == "Visualize Gene Structure (from GTF/GFF3 File)":
                from gntools.tools.gene_structure_gxf import (
                    GeneStructureGxfController,
                )

                page.controller = GeneStructureGxfController(
                    builder, page, self.app_window
                )
            elif title == "Basic Circos":
                from gntools.tools.basic_circos import BasicCircosController

                page.controller = BasicCircosController(
                    builder, page, self.app_window
                )
            elif title == "Circle Gene View":
                from gntools.tools.circle_gene_view import (
                    CircleGeneViewController,
                )

                page.controller = CircleGeneViewController(
                    builder, page, self.app_window
                )
            elif title == "Gene Location Visualize from GTF/GFF":
                from gntools.tools.gene_location_from_gxf import (
                    GeneLocationGxfController,
                )

                page.controller = GeneLocationGxfController(
                    builder, page, self.app_window
                )
            elif title == "Gene Location Visualize (Advanced)":
                from gntools.tools.gene_location_advanced import (
                    GeneLocationAdvancedController,
                )

                page.controller = GeneLocationAdvancedController(
                    builder, page, self.app_window
                )
            elif title == "Gene Location Visualize (Basic)":
                from gntools.tools.gene_location_basic import (
                    GeneLocationBasicController,
                )

                page.controller = GeneLocationBasicController(
                    builder, page, self.app_window
                )
            elif title == "Layout Heatmap":
                from gntools.tools.layout_heatmap import (
                    LayoutHeatMapController,
                )

                page.controller = LayoutHeatMapController(
                    builder, page, self.app_window
                )
            elif title == "Cubic HeatMap":
                from gntools.tools.cubic_heatmap import CubicHeatMapController

                page.controller = CubicHeatMapController(
                    builder, page, self.app_window
                )
            elif title == "HeatMap":
                from gntools.tools.heatmap import HeatMapController

                page.controller = HeatMapController(
                    builder, page, self.app_window
                )
            elif title == "Venn (Up to Six Sets)":
                from gntools.tools.venn_diagram import VennDiagramController

                page.controller = VennDiagramController(
                    builder, page, self.app_window
                )
            elif title == "UpSet Plot (Up to Any Sets)":
                from gntools.tools.upset_plot import UpSetPlotController

                page.controller = UpSetPlotController(
                    builder, page, self.app_window
                )
            elif title == "DEGs Dist Plot":
                from gntools.tools.degs_dist_plot import DegsDistPlotController

                page.controller = DegsDistPlotController(
                    builder, page, self.app_window
                )
            elif title == "Volcano Plot":
                from gntools.tools.volcano_plot import VolcanoPlotController

                page.controller = VolcanoPlotController(
                    builder, page, self.app_window
                )
            elif title == "Basic PCA Analysis":
                from gntools.tools.simple_pca import SimplePcaController

                page.controller = SimplePcaController(
                    builder, page, self.app_window
                )
            elif title == "Table Row Manipulate":
                from gntools.tools.table_row_manipulate import (
                    TableRowManipulateController,
                )

                page.controller = TableRowManipulateController(
                    builder, page, self.app_window
                )
            elif title == "Table Column(Simple) Manipulate":
                from gntools.tools.table_column_select import (
                    TableColumnSelectController,
                )

                page.controller = TableColumnSelectController(
                    builder, page, self.app_window
                )
            elif title == "Trans Value Sum":
                from gntools.tools.trans_value_sum import (
                    TransValueSumController,
                )

                page.controller = TransValueSumController(
                    builder, page, self.app_window
                )
            elif title == "Table Column Collapse":
                from gntools.tools.table_column_collapse import (
                    TableColumnCollapseController,
                )

                page.controller = TableColumnCollapseController(
                    builder, page, self.app_window
                )
            elif title == "Expression Calculate (RPKM/FPKM/TPM)":
                from gntools.tools.rpkm_tpm_calculate import (
                    RpkmTpmController,
                )

                page.controller = RpkmTpmController(
                    builder, page, self.app_window
                )
            elif title == "Expression Plot":
                from gntools.tools.expression_plot import (
                    ExpressionPlotController,
                )

                page.controller = ExpressionPlotController(
                    builder, page, self.app_window
                )
            elif title == "Needleman Wunsch (Global Alignment)":
                from gntools.tools.needleman_wunsch import (
                    NeedlemanWunschController,
                )

                page.controller = NeedlemanWunschController(
                    builder, page, self.app_window
                )
            elif title == "Protein Pairwise Similarity Matrix":
                from gntools.tools.protein_similarity_matrix import (
                    ProteinSimilarityController,
                )

                page.controller = ProteinSimilarityController(
                    builder, page, self.app_window
                )
            elif title == "Simple MSA Viewer":
                from gntools.tools.msa_viewer import MsaViewerController

                page.controller = MsaViewerController(
                    builder, page, self.app_window
                )
            elif title == "Unrooted Tree Viz":
                from gntools.tools.unrooted_tree_view import (
                    UnrootedTreeViewController,
                )

                page.controller = UnrootedTreeViewController(
                    builder, page, self.app_window
                )
            elif title == "Differential Expression Analysis Prepare":
                from gntools.tools.de_comparison_prepare import (
                    DeComparisonPrepareController,
                )

                page.controller = DeComparisonPrepareController(
                    builder, page, self.app_window
                )
            elif title == "SRR Number to ENA Info.":
                from gntools.tools.srr_to_ena_info import (
                    SrrToEnaInfoController,
                )

                page.controller = SrrToEnaInfoController(
                    builder, page, self.app_window
                )
            elif title == "SRA Run to Info. Tab":
                from gntools.tools.sra_run_info import SraRunInfoController

                page.controller = SraRunInfoController(
                    builder, page, self.app_window
                )
            elif title == "SRA XML to Table":
                from gntools.tools.sra_xml_to_table import (
                    SraXmlToTableController,
                )

                page.controller = SraXmlToTableController(
                    builder, page, self.app_window
                )
            elif title == "Admixture Qmatrix Viz":
                from gntools.tools.admixture_viz import (
                    AdmixtureVizController,
                )

                page.controller = AdmixtureVizController(
                    builder, page, self.app_window
                )
            elif title == "Protein Parameter Calc":
                from gntools.tools.protein_parameter_calc import (
                    ProteinParameterController,
                )

                page.controller = ProteinParameterController(
                    builder, page, self.app_window
                )
            elif title == "Multiple Alignment Trimming":
                from gntools.tools.msa_trim import MsaTrimController

                page.controller = MsaTrimController(
                    builder, page, self.app_window
                )
            elif title == "Newick SubTree":
                from gntools.tools.newick_subtree import (
                    NewickSubTreeController,
                )

                page.controller = NewickSubTreeController(
                    builder, page, self.app_window
                )
            elif title == "Expression Correlation Calc":
                from gntools.tools.expression_correlation import (
                    ExpressionCorrelationController,
                )

                page.controller = ExpressionCorrelationController(
                    builder, page, self.app_window
                )
            elif title == "Simple q-PCR Summary":
                from gntools.tools.qpcr_summary import QpcrSummaryController

                page.controller = QpcrSummaryController(
                    builder, page, self.app_window
                )
            elif title == "Simple Tree View":
                from gntools.tools.simple_tree_view import (
                    SimpleTreeViewController,
                )

                page.controller = SimpleTreeViewController(
                    builder, page, self.app_window
                )
            elif title == "Tissue Specificity Index (TAU) Calc":
                from gntools.tools.tau_calc import TauCalcController

                page.controller = TauCalcController(
                    builder, page, self.app_window
                )
            elif title == "Genbank Info. Extract":
                from gntools.tools.genbank_info_extract import (
                    GenbankInfoExtractController,
                )

                page.controller = GenbankInfoExtractController(
                    builder, page, self.app_window
                )
            elif title == "Big Text View":
                from gntools.tools.big_file_preview import (
                    BigTextViewerController,
                )

                page.controller = BigTextViewerController(
                    builder, page, self.app_window
                )
            elif title == "Big Text Preview":
                from gntools.tools.big_file_preview import (
                    BigTextPreviewController,
                )

                page.controller = BigTextPreviewController(
                    builder, page, self.app_window
                )
            elif title == "Big Table Preview":
                from gntools.tools.big_file_preview import (
                    BigTablePreviewController,
                )

                page.controller = BigTablePreviewController(
                    builder, page, self.app_window
                )
            elif title == "Table Collapse":
                from gntools.tools.table_collapse import (
                    TableCollapseController,
                )

                page.controller = TableCollapseController(
                    builder, page, self.app_window
                )
            elif title == "Table Cast":
                from gntools.tools.table_cast import TableCastController

                page.controller = TableCastController(
                    builder, page, self.app_window
                )
            elif title == "Text Block Extract":
                from gntools.tools.text_block_extract import (
                    TextBlockExtractController,
                )

                page.controller = TextBlockExtractController(
                    builder, page, self.app_window
                )
            elif title == "Pretty Table":
                from gntools.tools.pretty_table import PrettyTableController

                page.controller = PrettyTableController(
                    builder, page, self.app_window
                )
            elif title == "Table Append":
                from gntools.tools.table_append import TableAppendController

                page.controller = TableAppendController(
                    builder, page, self.app_window
                )
            elif title == "Table Column Unique":
                from gntools.tools.table_column_unique import (
                    TableColumnUniqueController,
                )

                page.controller = TableColumnUniqueController(
                    builder, page, self.app_window
                )
            elif title == "Invalid Char Clean":
                from gntools.tools.invalid_char_clean import (
                    InvalidCharCleanController,
                )

                page.controller = InvalidCharCleanController(
                    builder, page, self.app_window
                )
            elif title == "Batch String Replace":
                from gntools.tools.batch_string_replace import (
                    BatchStringReplaceController,
                )

                page.controller = BatchStringReplaceController(
                    builder, page, self.app_window
                )
            elif title == "Table Transposition":
                from gntools.tools.table_transposition import (
                    TableTranspositionController,
                )

                page.controller = TableTranspositionController(
                    builder, page, self.app_window
                )
            elif title == "File MD5Sum":
                from gntools.tools.file_md5sum import FileMd5SumController

                page.controller = FileMd5SumController(
                    builder, page, self.app_window
                )
            elif title == "File Line Count":
                from gntools.tools.file_line_count import (
                    FileLineCountController,
                )

                page.controller = FileLineCountController(
                    builder, page, self.app_window
                )
            elif title == "GXF Fix":
                from gntools.tools.gxf_fix import GxfFixController

                page.controller = GxfFixController(
                    builder, page, self.app_window
                )
            elif title == "GXF Stat":
                from gntools.tools.gxf_stat import GxfStatController

                page.controller = GxfStatController(
                    builder, page, self.app_window
                )
            elif title == "GXF Cat":
                from gntools.tools.gxf_cat import GxfCatController

                page.controller = GxfCatController(
                    builder, page, self.app_window
                )
            elif title == "GXF Split":
                from gntools.tools.gxf_split import GxfSplitController

                page.controller = GxfSplitController(
                    builder, page, self.app_window
                )
            elif title == "GXF Patch":
                from gntools.tools.gxf_patch import GxfPatchController

                page.controller = GxfPatchController(
                    builder, page, self.app_window
                )
            elif title == "GXF Struct. Anno. Compare":
                from gntools.tools.gxf_struct_compare import (
                    GxfStructCompareController,
                )

                page.controller = GxfStructCompareController(
                    builder, page, self.app_window
                )
            elif title == "Gene Family Gene Structure Error Detect":
                from gntools.tools.gene_family_structure import (
                    GeneFamilyStructureController,
                )

                page.controller = GeneFamilyStructureController(
                    builder, page, self.app_window
                )
            elif title == "Two Sequence Files":
                from gntools.tools.blast_wrappers import (
                    BlastTwoSequenceFilesController,
                )

                page.controller = BlastTwoSequenceFilesController(
                    builder, page, self.app_window
                )
            elif title == "Two Sequence Sets":
                from gntools.tools.blast_wrappers import (
                    BlastTwoSequenceSetsController,
                )

                page.controller = BlastTwoSequenceSetsController(
                    builder, page, self.app_window
                )
            elif title == "Several Sequences to a Big File [Commonly Used]":
                from gntools.tools.blast_wrappers import (
                    BlastSeveralSeq2BigFileController,
                )

                page.controller = BlastSeveralSeq2BigFileController(
                    builder, page, self.app_window
                )
            elif title == "Reciprocal BLAST":
                from gntools.tools.blast_wrappers import (
                    ReciprocalBlastController,
                )

                page.controller = ReciprocalBlastController(
                    builder, page, self.app_window
                )
            elif title == "The Best ID Converter":
                from gntools.tools.blast_wrappers import (
                    BestIDConverterController,
                )

                page.controller = BestIDConverterController(
                    builder, page, self.app_window
                )
            elif title == "BLASTXML to Table":
                from gntools.tools.blast_xml_tables import (
                    BlastXmlToTableController,
                )

                page.controller = BlastXmlToTableController(
                    builder, page, self.app_window
                )
            elif title == "BLASTall (Remote Version)":
                from gntools.tools.blastall import BlastAllController

                page.controller = BlastAllController(
                    builder, page, self.app_window
                )
            elif title == "Remote BLAST (via Web)":
                from gntools.tools.blast_remote import RemoteBlastController

                page.controller = RemoteBlastController(
                    builder, page, self.app_window
                )
            elif title == "e-Genome Walking or e-Race":
                from gntools.tools.genome_walking import (
                    GenomeWalkingController,
                )

                page.controller = GenomeWalkingController(
                    builder, page, self.app_window
                )
            elif title == "Imitate NCBI-Web Plot":
                from gntools.tools.blast_xml_plots import (
                    ImitateWebPlotController,
                )

                page.controller = ImitateWebPlotController(
                    builder, page, self.app_window
                )
            elif title == "Alignment View":
                from gntools.tools.blast_xml_plots import (
                    AlignmentViewController,
                )

                page.controller = AlignmentViewController(
                    builder, page, self.app_window
                )
            elif title == "Dot-plot":
                from gntools.tools.blast_xml_plots import DotPlotController

                page.controller = DotPlotController(
                    builder, page, self.app_window
                )
            elif title == "Pileup Graph":
                from gntools.tools.blast_xml_plots import (
                    PileupGraphController,
                )

                page.controller = PileupGraphController(
                    builder, page, self.app_window
                )
            elif title == "GO Annotation":
                from gntools.tools.go_annotation import GoAnnotationController

                page.controller = GoAnnotationController(
                    builder, page, self.app_window
                )
            elif title == "GO Enrichment":
                from gntools.tools.go_enrichment import GoEnrichmentController

                page.controller = GoEnrichmentController(
                    builder, page, self.app_window
                )
            elif title == "GO Term Parse":
                from gntools.tools.go_term_parse import GoTermParseController

                page.controller = GoTermParseController(
                    builder, page, self.app_window
                )
            elif title == "GO Level Count":
                from gntools.tools.go_level_count import GoLevelCountController

                page.controller = GoLevelCountController(
                    builder, page, self.app_window
                )
            elif title == "GO Level Compare":
                from gntools.tools.go_level_compare import (
                    GoLevelCompareController,
                )

                page.controller = GoLevelCompareController(
                    builder, page, self.app_window
                )
            elif title == "Prepare GO Annotation for BiNGO in Cytoscape":
                from gntools.tools.go_bingo import GoBingoController

                page.controller = GoBingoController(
                    builder, page, self.app_window
                )
            elif title == "Simple Enrich":
                from gntools.tools.simple_enrich import SimpleEnrichController

                page.controller = SimpleEnrichController(
                    builder, page, self.app_window
                )
            elif title == "Enrichment Bar Plot":
                from gntools.tools.enrichment_bar_plot import (
                    EnrichmentBarPlotController,
                )

                page.controller = EnrichmentBarPlotController(
                    builder, page, self.app_window
                )
            elif title == "eggNOG-mapper Helper":
                from gntools.tools.eggnog_helper import (
                    EggnogHelperController,
                )

                page.controller = EggnogHelperController(
                    builder, page, self.app_window
                )
            elif title == "KEGG Enrichment Analyse":
                from gntools.tools.kegg_enrichment import (
                    KeggEnrichmentController,
                )

                page.controller = KeggEnrichmentController(
                    builder, page, self.app_window
                )
            elif title == "KEGG Pathway Map Illustrate":
                from gntools.tools.kegg_map import KeggMapController

                page.controller = KeggMapController(
                    builder, page, self.app_window
                )
            elif title == "Quick Protein Anno":
                from gntools.tools.blast_anno import (
                    QuickProteinAnnoController,
                )

                page.controller = QuickProteinAnnoController(
                    builder, page, self.app_window
                )
            elif title == "Quick Gene Family Identification":
                from gntools.tools.blast_anno import (
                    QuickGeneFamilyIdentificationController,
                )

                page.controller = QuickGeneFamilyIdentificationController(
                    builder, page, self.app_window
                )
            elif title == "Several Sequences to FastQ":
                from gntools.tools.blast_extra import (
                    SeveralSequencesToFastqController,
                )

                page.controller = SeveralSequencesToFastqController(
                    builder, page, self.app_window
                )
            elif title == "Regions Between Two Genomes":
                from gntools.tools.blast_extra import (
                    RegionsBetweenTwoGenomesController,
                )

                page.controller = RegionsBetweenTwoGenomesController(
                    builder, page, self.app_window
                )
        except Exception as e:
            import traceback

            print(
                f"[PageLoader Error] Failed to setup controller for '{title}': {e}",
                flush=True,
            )
            traceback.print_exc()

        result_notebook = self._find_result_notebook(builder)
        self._wrap_page(page, result_notebook)

        self._cache[key] = page
        return page

    def open_in_notebook(
        self, notebook: Gtk.Notebook, menu_path: tuple[str, ...], title: str
    ):
        page = self.load(menu_path, title)
        notebook_page = getattr(page, "_page_scroller", page)

        n = notebook.get_n_pages()
        for i in range(n):
            if notebook.get_nth_page(i) is notebook_page:
                notebook.set_current_page(i)
                return

        tab_box = Gtk.Box(orientation=Gtk.Orientation.HORIZONTAL, spacing=4)
        tab_box.menu_path = menu_path
        tab_box.title = title

        tab_label = Gtk.Label(label=title)
        tab_label.set_margin_start(4)
        tab_box.append(tab_label)

        close_btn = Gtk.Button.new_from_icon_name("window-close-symbolic")
        close_btn.set_has_frame(False)
        close_btn.set_valign(Gtk.Align.CENTER)
        close_btn.set_tooltip_text("Close Tab")
        close_btn.add_css_class("circular")

        close_btn.connect(
            "clicked", lambda b: self._remove_page(notebook, notebook_page, tab_box)
        )
        tab_box.append(close_btn)

        page.set_visible(True)
        tab_box.set_visible(True)

        notebook.append_page(notebook_page, tab_box)
        notebook.set_current_page(notebook.get_n_pages() - 1)

    def _remove_page(self, notebook: Gtk.Notebook, page: Gtk.Widget, tab_box: Gtk.Box):
        page_num = notebook.page_num(page)
        if page_num != -1:
            self._closed_history.append((tab_box.menu_path, tab_box.title))
            if len(self._closed_history) > 20:
                self._closed_history.pop(0)
            notebook.remove_page(page_num)

    def close_current(self, notebook: Gtk.Notebook):
        current_idx = notebook.get_current_page()
        if current_idx != -1:
            page = notebook.get_nth_page(current_idx)
            tab_box = notebook.get_tab_label(page)
            self._remove_page(notebook, page, tab_box)

    def restore_last(self, notebook: Gtk.Notebook):
        if not self._closed_history:
            return
        menu_path, title = self._closed_history.pop()
        self.open_in_notebook(notebook, menu_path, title)
