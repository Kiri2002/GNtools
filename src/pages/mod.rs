use std::any::Any;
use std::cell::{Cell, RefCell};
use std::rc::Rc;
use std::sync::mpsc::{self, TryRecvError};
use std::time::Duration;

use gtk::glib;
use gtk::prelude::*;

pub mod ab1_align;
pub mod ab1_utils;
pub mod ab1_view;
pub mod advanced_circos;
pub mod basic_biosequence_view;
pub mod basic_circos;
pub mod batch_string_replace;
pub mod batch_translate_cds_to_protein;
pub mod best_id_converter;
pub mod biosequence_common;
pub mod blast_defaults;
pub mod blast_query_vs_subject;
pub mod blast_reciprocal;
pub mod blast_tree;
pub mod blast_xml;
pub mod blast_xml_plots;
pub mod blast_xml_to_table;
pub mod blast_zone;
pub mod blast_zone_core;
pub mod browse_matrix;
pub mod bulk_ncbi_sequence_download_advanced;
pub mod cdd_domain_view;
pub mod chromosome_common;
pub mod circle_gene_view;
pub mod color_picker;
pub mod complete_orf_predict_batch_mode;
pub mod complete_partial_orf_predict_single_mode;
pub mod cubic_heatmap;
pub mod degs_dist_plot;
pub mod diamond;
pub mod discrete_color_scheme;
pub mod dual_synteny_plot;
pub mod e_genome_walking;
pub mod efp_browser;
pub mod efp_common;
pub mod eggnog_annotation;
pub mod eggnog_download;
pub mod eggnog_engine;
pub mod eggnog_helper;
pub mod eggnog_mapper_local;
pub mod eggnog_process;
pub mod enrichment_bar_plot;
pub mod expression_calculate;
pub mod expression_correlation;
pub mod expression_plot;
pub mod external_tools;
pub mod fasta_extract_recommended;
pub mod fasta_get_representative;
pub mod fasta_id_utils;
pub mod fasta_index;
pub mod fasta_stats;
pub mod fasta_subseq;
pub mod fasta_to_table;
pub mod fasta_window_stat;
pub mod file_chooser;
pub mod file_line_count;
pub mod file_md5sum;
pub mod genbank_info_extract;
pub mod genbank_to_fasta;
pub mod genbank_utils;
pub mod gene_dotplot;
pub mod gene_family_structure;
pub mod gene_location_advanced;
pub mod gene_location_basic;
pub mod gene_location_gxf;
pub mod gene_structure_advanced;
pub mod gene_structure_common;
pub mod gene_structure_gxf;
pub mod genome_analysis_init;
pub mod genome_length_filter;
pub mod gfa_viz;
pub mod go_annotation;
pub mod go_bingo;
pub mod go_charts;
pub mod go_common;
pub mod go_enrichment;
pub mod go_level_compare;
pub mod go_level_count;
pub mod go_regex;
pub mod go_term_parse;
pub mod grouped_distribution;
pub mod gxf_cat;
pub mod gxf_fix;
pub mod gxf_gene_density;
pub mod gxf_gene_pos;
pub mod gxf_genome_match;
pub mod gxf_id_prefix;
pub mod gxf_io;
pub mod gxf_mrna_feature_re_calc;
pub mod gxf_patch;
pub mod gxf_phase_check;
pub mod gxf_quick_diagnosis;
pub mod gxf_rebuild;
pub mod gxf_region_overlap;
pub mod gxf_rename;
pub mod gxf_representative_gxf;
pub mod gxf_representative_id;
pub mod gxf_select;
pub mod gxf_sequences_extract;
pub mod gxf_split;
pub mod gxf_stat;
pub mod gxf_struct_compare;
pub mod heatmap;
pub mod hypergeom;
pub mod id_prefix;
pub mod id_rename;
pub mod id_simplify;
pub mod interpro_pfam_view;
pub mod invalid_char_clean;
pub mod java_collections;
pub mod json;
pub mod kegg_enrichment;
pub mod kegg_map;
pub mod layout_heatmap;
pub mod map_genes_on_genome;
pub mod mast_xml;
pub mod mcscanx_common;
pub mod mcscanx_pages;
pub mod mcscanx_text_merge;
pub mod merge_and_split;
pub mod micro_synteny_format;
pub mod micro_synteny_plot;
pub mod micro_synteny_view;
pub mod motif_pattern;
pub mod msa_viewer;
pub mod multiple_efp_browser;
pub mod multiple_synteny_plot;
pub mod ncbi_sequence_download_basic;
pub mod ncbi_smart_mixed_id_fetch;
pub mod ncbi_utils;
pub mod newick_subtree;
pub mod one_step_mcscanx;
pub mod one_step_ml_tree;
pub mod orf_utils;
pub mod paf_ref_cov;
pub mod paf_viz;
pub mod parse_mast_xml;
pub mod plantcare_classes;
pub mod ppi_predict;
pub mod prepare_tga_info;
pub mod pretty_table;
pub mod primer_check;
pub mod protein_align;
pub mod pseudo_synteny_block;
pub mod python_numeric;
pub mod python_regex;
pub mod python_stem;
pub mod python_unicode;
pub mod qpcr_summary;
pub mod quick_gene_family;
pub mod quick_protein_anno;
pub mod quick_run_mcscanx_wrapper;
pub mod random_item_select;
pub mod regions_between_two_genomes;
pub mod remote_blast;
pub mod seqlogo;
pub mod sequence_manipulate;
pub mod sequence_pattern_locate;
pub mod simple_enrich;
pub mod simple_hmm_search;
pub mod simple_ka_ks_calculator;
pub mod simple_pca;
pub mod simple_plantcare_classify;
pub mod simple_tree_view;
pub mod six_frame_translate;
pub mod ssrminer;
pub mod synteny_common;
pub mod synteny_path;
pub mod table_append;
pub mod table_cast;
pub mod table_collapse;
pub mod table_column_batch_select;
pub mod table_column_collapse;
pub mod table_column_select;
pub mod table_column_unique;
pub mod table_merge;
pub mod table_row_manipulate;
pub mod table_transposition;
pub mod tau_calc;
pub mod text_block_extract;
pub mod trans_value_sum;
pub mod tree_annotation;
pub mod unrooted_tree_view;
pub mod upset_plot;
pub mod upset_plot_batch;
pub mod venn_diagram;
pub mod volcano_plot;
pub mod web_utils;
pub mod zip_utils;

pub fn is_implemented(title: &str) -> bool {
    matches!(
        title,
        "Advanced Circos"
            | "Batch String Replace"
            | "Batch Translate CDS to Protein"
            | "Basic PCA Analysis"
            | "Basic Biosequence View"
            | "Basic Circos"
            | "Circle Gene View"
            | "Bulk NCBI Sequence Download (Advanced)"
            | "ColorPicker"
            | "Complete ORF Predict (Batch Mode)"
            | "Complete/Partial ORF Predict (Single Mode)"
            | "Cubic HeatMap"
            | "BLAST Query vs Subject"
            | "BLASTXML to Table"
            | "Blast Zone"
            | "Browse Matrix (Design Matrix Explorer)"
            | "DEGs Dist Plot"
            | "Discrete Color Scheme Generator"
            | "Remote BLAST (via Web)"
            | "Alignment View"
            | "Dot-plot"
            | "Imitate NCBI-Web Plot"
            | "Pileup Graph"
            | "Reciprocal BLAST"
            | "The Best ID Converter"
            | "Tree Annotation"
            | "Regions Between Two Genomes"
            | "Quick Protein Anno"
            | "Quick Gene Family Identification"
            | "e-Genome Walking or e-Race"
            | "Expression Plot"
            | "Expression Calculate (RPKM/FPKM/TPM)"
            | "Expression Correlation Calc"
            | "Fasta Extract (Recommended)"
            | "Fasta Get Representative"
            | "Fasta Subseq (Basic)"
            | "Fasta Stats"
            | "Fasta to Table Convert"
            | "Fasta Window Stat"
            | "File Line Count"
            | "File MD5Sum"
            | "Genbank Info. Extract"
            | "GenBank to Fasta"
            | "GO Annotation"
            | "GO Enrichment"
            | "GO Level Count"
            | "GO Level Compare"
            | "GO Term Parse"
            | "Prepare GO Annotation for BiNGO in Cytoscape"
            | "KEGG Enrichment Analyse"
            | "KEGG Pathway Map Illustrate"
            | "eggNOG-mapper Helper"
            | "eggNOG-mapper (local)"
            | "Simple Enrich"
            | "Enrichment Bar Plot"
            | "Gene Family Gene Structure Error Detect"
            | "GXF Cat"
            | "GXF Gene Position & Info. Extract"
            | "GXF Genome Match Test"
            | "GXF ID Prefix"
            | "GXF Fix"
            | "GXF mRNA Feature Re-calc"
            | "GXF Patch"
            | "GXF Phase Check"
            | "GXF Quick Diagnosis"
            | "GXF Re-build from Sequences"
            | "Gene Density Profile"
            | "GXF Stat"
            | "GXF Struct. Anno. Compare"
            | "GXF Split"
            | "GXF Rename"
            | "GXF Representative mRNA ID Select"
            | "Representative GXF Obtain"
            | "GXF Region Overlap"
            | "GXF Select"
            | "GXF Sequences Extract"
            | "HeatMap"
            | "Grouped Distribution Plot"
            | "ID Prefix"
            | "ID Rename"
            | "ID Simplify"
            | "Invalid Char Clean"
            | "Layout Heatmap"
            | "Merge and Split"
            | "Multi. Ab1 Align"
            | "Multi. Ab1 View"
            | "NCBI Sequence Download (Basic)"
            | "NCBI Smart Mixed-ID Fetch (Detect+Convert)"
            | "Newick SubTree"
            | "One Step Build a ML Tree"
            | "Simple MSA Viewer"
            | "Simple PlantCARE Classify"
            | "Simple HMM Search"
            | "Simple Ka/Ks Calculator"
            | "Pretty Table"
            | "Prepare TGA Info. Files"
            | "Parse MAST XML File"
            | "eFP Browser"
            | "Multiple eFP Browser"
            | "Primer Check (Simple e-PCR)"
            | "Sequence Manipulate (Rev&Comp)"
            | "SeqLogo"
            | "Sequence Pattern Locate"
            | "Simple q-PCR Summary"
            | "Simple Tree View"
            | "Six Frame Translate"
            | "SSRminer"
            | "UpSet Plot (Up to Any Sets)"
            | "UpSet Plot (Batch)"
            | "Venn (Up to Six Sets)"
            | "Unrooted Tree Viz"
            | "Table Append"
            | "Table Cast"
            | "Table Column(Batch) Manipulate"
            | "Table Column(Simple) Manipulate"
            | "Table Column Collapse"
            | "Table Column Unique"
            | "Table Collapse"
            | "Table Merge"
            | "Table Row Manipulate"
            | "Table Transposition"
            | "Tissue Specificity Index (TAU) Calc"
            | "Text Block Extract"
            | "Trans Value Sum"
            | "Volcano Plot"
            | "Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))"
            | "Visualize Domain Pattern (from NCBI Batch-CDD)"
            | "Visualize Pfam Result (from InterPro Web)"
            | "Visualize Gene Structure (from GTF/GFF3 File)"
            | "Gene Structure View (Advanced)"
            | "Gene Location Visualize (Advanced)"
            | "Gene Location Visualize from GTF/GFF"
            | "Gene Location Visualize (Basic)"
            | "Map Genes on Genome from Sequence Files"
            | "Quick Run MCScanX Wrapper"
            | "Random Item/Figure Select"
            | "One Step MCScanX"
            | "PPI Predict"
            | "Genome Length Filter"
            | "Genome Analysis Init"
            | "Dual Systemy Plot for MCscanX"
            | "Text Merge for MCScanX"
            | "Multiple Synteny Plot"
            | "Text Transformat for Micro-Synteny View"
            | "Multiple Micro-synteny View"
            | "Unlimited Synteny Plot for MCScanX"
            | "Find Gene Block Evolutionary Path by Gene Pairs"
            | "Pseudo Synteny Gene Block"
            | "Genome Gene Dotplot"
            | "PAF Viz"
            | "PAF Ref. Cov Calc"
            | "GFA Viz"
            | "Zip Utils"
            | "Zip Utils (split volumes)"
    )
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window, title: &str) -> Result<(), String> {
    match title {
        "Advanced Circos" => advanced_circos::setup(builder, window),
        "Batch String Replace" => batch_string_replace::setup(builder, window),
        "Batch Translate CDS to Protein" => batch_translate_cds_to_protein::setup(builder, window),
        "Bulk NCBI Sequence Download (Advanced)" => {
            bulk_ncbi_sequence_download_advanced::setup(builder, window)
        }
        "Complete ORF Predict (Batch Mode)" => {
            complete_orf_predict_batch_mode::setup(builder, window)
        }
        "Complete/Partial ORF Predict (Single Mode)" => {
            complete_partial_orf_predict_single_mode::setup(builder, window)
        }
        "ColorPicker" => color_picker::setup(builder, window),
        "Cubic HeatMap" => cubic_heatmap::setup(builder, window),
        "BLAST Query vs Subject" => blast_query_vs_subject::setup(builder, window),
        "BLASTXML to Table" => blast_xml_to_table::setup(builder, window),
        "Blast Zone" => blast_zone::setup(builder, window),
        "Browse Matrix (Design Matrix Explorer)" => browse_matrix::setup(builder, window),
        "DEGs Dist Plot" => degs_dist_plot::setup(builder, window),
        "Discrete Color Scheme Generator" => discrete_color_scheme::setup(builder, window),
        "Remote BLAST (via Web)" => remote_blast::setup(builder, window),
        "Alignment View" | "Dot-plot" | "Imitate NCBI-Web Plot" | "Pileup Graph" => {
            blast_xml_plots::setup(builder, window, title)
        }
        "Reciprocal BLAST" => blast_reciprocal::setup(builder, window),
        "The Best ID Converter" => best_id_converter::setup(builder, window),
        "Tree Annotation" => tree_annotation::setup(builder, window),
        "Regions Between Two Genomes" => regions_between_two_genomes::setup(builder, window),
        "Quick Protein Anno" => quick_protein_anno::setup(builder, window),
        "Quick Gene Family Identification" => quick_gene_family::setup(builder, window),
        "e-Genome Walking or e-Race" => e_genome_walking::setup(builder, window),
        "Expression Plot" => expression_plot::setup(builder, window),
        "Expression Calculate (RPKM/FPKM/TPM)" => expression_calculate::setup(builder, window),
        "Expression Correlation Calc" => expression_correlation::setup(builder, window),
        "Fasta Extract (Recommended)" => fasta_extract_recommended::setup(builder, window),
        "Fasta Get Representative" => fasta_get_representative::setup(builder, window),
        "Fasta Subseq (Basic)" => fasta_subseq::setup(builder, window),
        "Fasta Stats" => fasta_stats::setup(builder, window),
        "Fasta to Table Convert" => fasta_to_table::setup(builder, window),
        "Fasta Window Stat" => fasta_window_stat::setup(builder, window),
        "File Line Count" => file_line_count::setup(builder, window),
        "File MD5Sum" => file_md5sum::setup(builder, window),
        "Genbank Info. Extract" => genbank_info_extract::setup(builder, window),
        "GenBank to Fasta" => genbank_to_fasta::setup(builder, window),
        "GO Annotation" => go_annotation::setup(builder, window),
        "Prepare GO Annotation for BiNGO in Cytoscape" => go_bingo::setup(builder, window),
        "eggNOG-mapper Helper" => eggnog_helper::setup(builder, window),
        "eggNOG-mapper (local)" => eggnog_mapper_local::setup(builder, window),
        "Simple Enrich" => simple_enrich::setup(builder, window),
        "Enrichment Bar Plot" => enrichment_bar_plot::setup(builder, window),
        "KEGG Enrichment Analyse" => kegg_enrichment::setup(builder, window),
        "KEGG Pathway Map Illustrate" => kegg_map::setup(builder, window),
        "GO Level Compare" => go_level_compare::setup(builder, window),
        "GO Level Count" => go_level_count::setup(builder, window),
        "GO Term Parse" => go_term_parse::setup(builder, window),
        "GO Enrichment" => go_enrichment::setup(builder, window),
        "Gene Family Gene Structure Error Detect" => gene_family_structure::setup(builder, window),
        "GXF Cat" => gxf_cat::setup(builder, window),
        "GXF Gene Position & Info. Extract" => gxf_gene_pos::setup(builder, window),
        "GXF Genome Match Test" => gxf_genome_match::setup(builder, window),
        "GXF ID Prefix" => gxf_id_prefix::setup(builder, window),
        "GXF Fix" => gxf_fix::setup(builder, window),
        "GXF mRNA Feature Re-calc" => gxf_mrna_feature_re_calc::setup(builder, window),
        "GXF Patch" => gxf_patch::setup(builder, window),
        "GXF Phase Check" => gxf_phase_check::setup(builder, window),
        "GXF Quick Diagnosis" => gxf_quick_diagnosis::setup(builder, window),
        "GXF Re-build from Sequences" => gxf_rebuild::setup(builder, window),
        "Gene Density Profile" => gxf_gene_density::setup(builder, window),
        "GXF Stat" => gxf_stat::setup(builder, window),
        "GXF Struct. Anno. Compare" => gxf_struct_compare::setup(builder, window),
        "GXF Split" => gxf_split::setup(builder, window),
        "GXF Rename" => gxf_rename::setup(builder, window),
        "GXF Representative mRNA ID Select" => gxf_representative_id::setup(builder, window),
        "Representative GXF Obtain" => gxf_representative_gxf::setup(builder, window),
        "GXF Region Overlap" => gxf_region_overlap::setup(builder, window),
        "GXF Select" => gxf_select::setup(builder, window),
        "GXF Sequences Extract" => gxf_sequences_extract::setup(builder, window),
        "HeatMap" => heatmap::setup(builder, window),
        "Grouped Distribution Plot" => grouped_distribution::setup(builder, window),
        "ID Prefix" => id_prefix::setup(builder, window),
        "ID Rename" => id_rename::setup(builder, window),
        "ID Simplify" => id_simplify::setup(builder, window),
        "Invalid Char Clean" => invalid_char_clean::setup(builder, window),
        "Layout Heatmap" => layout_heatmap::setup(builder, window),
        "Merge and Split" => merge_and_split::setup(builder, window),
        "Multi. Ab1 Align" => ab1_align::setup(builder, window),
        "Multi. Ab1 View" => ab1_view::setup(builder, window),
        "NCBI Sequence Download (Basic)" => ncbi_sequence_download_basic::setup(builder, window),
        "NCBI Smart Mixed-ID Fetch (Detect+Convert)" => {
            ncbi_smart_mixed_id_fetch::setup(builder, window)
        }
        "Newick SubTree" => newick_subtree::setup(builder, window),
        "One Step Build a ML Tree" => one_step_ml_tree::setup(builder, window),
        "Simple MSA Viewer" => msa_viewer::setup(builder, window),
        "Simple PlantCARE Classify" => simple_plantcare_classify::setup(builder, window),
        "Simple HMM Search" => simple_hmm_search::setup(builder, window),
        "Simple Ka/Ks Calculator" => simple_ka_ks_calculator::setup(builder, window),
        "Pretty Table" => pretty_table::setup(builder, window),
        "Prepare TGA Info. Files" => prepare_tga_info::setup(builder, window),
        "Parse MAST XML File" => parse_mast_xml::setup(builder, window),
        "eFP Browser" => efp_browser::setup(builder, window),
        "Multiple eFP Browser" => multiple_efp_browser::setup(builder, window),
        "Primer Check (Simple e-PCR)" => primer_check::setup(builder, window),
        "Sequence Manipulate (Rev&Comp)" => sequence_manipulate::setup(builder, window),
        "SeqLogo" => seqlogo::setup(builder, window),
        "Sequence Pattern Locate" => sequence_pattern_locate::setup(builder, window),
        "Basic PCA Analysis" => simple_pca::setup(builder, window),
        "Basic Biosequence View" => basic_biosequence_view::setup(builder, window),
        "Basic Circos" => basic_circos::setup(builder, window),
        "Circle Gene View" => circle_gene_view::setup(builder, window),
        "Gene Location Visualize (Advanced)" => gene_location_advanced::setup(builder, window),
        "Gene Location Visualize from GTF/GFF" => gene_location_gxf::setup(builder, window),
        "Gene Location Visualize (Basic)" => gene_location_basic::setup(builder, window),
        "Map Genes on Genome from Sequence Files" => map_genes_on_genome::setup(builder, window),
        "Simple q-PCR Summary" => qpcr_summary::setup(builder, window),
        "Simple Tree View" => simple_tree_view::setup(builder, window),
        "Six Frame Translate" => six_frame_translate::setup(builder, window),
        "SSRminer" => ssrminer::setup(builder, window),
        "UpSet Plot (Up to Any Sets)" => upset_plot::setup(builder, window),
        "UpSet Plot (Batch)" => upset_plot_batch::setup(builder, window),
        "Venn (Up to Six Sets)" => venn_diagram::setup(builder, window),
        "Unrooted Tree Viz" => unrooted_tree_view::setup(builder, window),
        "Table Append" => table_append::setup(builder, window),
        "Table Cast" => table_cast::setup(builder, window),
        "Table Column(Batch) Manipulate" => table_column_batch_select::setup(builder, window),
        "Table Column Collapse" => table_column_collapse::setup(builder, window),
        "Table Column(Simple) Manipulate" => table_column_select::setup(builder, window),
        "Table Column Unique" => table_column_unique::setup(builder, window),
        "Table Collapse" => table_collapse::setup(builder, window),
        "Table Merge" => table_merge::setup(builder, window),
        "Table Row Manipulate" => table_row_manipulate::setup(builder, window),
        "Table Transposition" => table_transposition::setup(builder, window),
        "Tissue Specificity Index (TAU) Calc" => tau_calc::setup(builder, window),
        "Text Block Extract" => text_block_extract::setup(builder, window),
        "Trans Value Sum" => trans_value_sum::setup(builder, window),
        "Volcano Plot" => volcano_plot::setup(builder, window),
        "Quick Run MCScanX Wrapper" => quick_run_mcscanx_wrapper::setup(builder, window),
        "Random Item/Figure Select" => random_item_select::setup(builder, window),
        "One Step MCScanX" => one_step_mcscanx::setup(builder, window),
        "Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))" => {
            motif_pattern::setup(builder, window)
        }
        "Visualize Domain Pattern (from NCBI Batch-CDD)" => cdd_domain_view::setup(builder, window),
        "Visualize Pfam Result (from InterPro Web)" => interpro_pfam_view::setup(builder, window),
        "Visualize Gene Structure (from GTF/GFF3 File)" => {
            gene_structure_gxf::setup(builder, window)
        }
        "Gene Structure View (Advanced)" => gene_structure_advanced::setup(builder, window),
        "PPI Predict" => ppi_predict::setup(builder, window),
        "Genome Length Filter" => genome_length_filter::setup(builder, window),
        "Genome Analysis Init" => genome_analysis_init::setup(builder, window),
        "Dual Systemy Plot for MCscanX" => dual_synteny_plot::setup(builder, window),
        "Text Merge for MCScanX" => mcscanx_text_merge::setup(builder, window),
        "Multiple Synteny Plot" => multiple_synteny_plot::setup(builder, window),
        "Text Transformat for Micro-Synteny View" => micro_synteny_format::setup(builder, window),
        "Multiple Micro-synteny View" => micro_synteny_view::setup(builder, window),
        "Unlimited Synteny Plot for MCScanX" => micro_synteny_plot::setup(builder, window),
        "Find Gene Block Evolutionary Path by Gene Pairs" => synteny_path::setup(builder, window),
        "Pseudo Synteny Gene Block" => pseudo_synteny_block::setup(builder, window),
        "Genome Gene Dotplot" => gene_dotplot::setup(builder, window),
        "PAF Viz" => paf_viz::setup(builder, window),
        "PAF Ref. Cov Calc" => paf_ref_cov::setup(builder, window),
        "GFA Viz" => gfa_viz::setup(builder, window),
        "Zip Utils" => zip_utils::setup(builder, window),
        "Zip Utils (split volumes)" => zip_utils::setup_split(builder, window),
        _ => Err(format!("No Rust controller registered for '{title}'")),
    }
}

/// Runs a worker on a thread and delivers its result back on the GTK main
/// thread. It mirrors `GxfPageController.run_in_background`: the Run button is
/// disabled while busy and the progress bar pulses until the worker finishes.
#[derive(Clone)]
pub struct RunState {
    busy: Rc<Cell<bool>>,
    run_button: gtk::Button,
    progress_bar: gtk::ProgressBar,
    pulse: Rc<RefCell<Option<glib::SourceId>>>,
}

/// Runs a small background value-producing task and delivers its result on the
/// GTK main thread. Unlike `RunState`, this does not own the Run button or
/// progress bar; it is used for status checks and file downloads.
pub(crate) fn run_async<T, F, G>(work: F, done: G)
where
    T: Send + 'static,
    F: FnOnce() -> T + Send + 'static,
    G: FnOnce(T) + 'static,
{
    let (sender, receiver) = mpsc::channel::<T>();
    std::thread::spawn(move || {
        let _ = sender.send(work());
    });
    let mut done = Some(done);
    glib::timeout_add_local(Duration::from_millis(40), move || {
        match receiver.try_recv() {
            Ok(value) => {
                if let Some(done) = done.take() {
                    done(value);
                }
                glib::ControlFlow::Break
            }
            Err(TryRecvError::Empty) => glib::ControlFlow::Continue,
            Err(TryRecvError::Disconnected) => glib::ControlFlow::Break,
        }
    });
}

impl RunState {
    pub fn new(run_button: gtk::Button, progress_bar: gtk::ProgressBar) -> Self {
        Self {
            busy: Rc::new(Cell::new(false)),
            run_button,
            progress_bar,
            pulse: Rc::new(RefCell::new(None)),
        }
    }

    pub fn is_busy(&self) -> bool {
        self.busy.get()
    }

    pub fn run<T, F, G>(&self, work: F, done: G)
    where
        T: Send + 'static,
        F: FnOnce() -> Result<T, String> + Send + 'static,
        G: FnOnce(Result<T, String>) + 'static,
    {
        self.run_with_logs(
            move |_logs: mpsc::Sender<String>| work(),
            |_message: String| {},
            done,
        );
    }

    /// Like `run`, but the worker may send log lines through its channel;
    /// `update` receives them on the GTK main thread before `done` is called.
    pub fn run_with_logs<T, F, G, U>(&self, work: F, mut update: U, done: G)
    where
        T: Send + 'static,
        F: FnOnce(mpsc::Sender<String>) -> Result<T, String> + Send + 'static,
        G: FnOnce(Result<T, String>) + 'static,
        U: FnMut(String) + 'static,
    {
        if self.busy.replace(true) {
            return;
        }

        self.run_button.set_sensitive(false);
        self.progress_bar.set_fraction(0.0);
        let bar = self.progress_bar.clone();
        let pulse_id = glib::timeout_add_local(Duration::from_millis(100), move || {
            bar.pulse();
            glib::ControlFlow::Continue
        });
        *self.pulse.borrow_mut() = Some(pulse_id);

        let (sender, receiver) = mpsc::channel::<Result<T, String>>();
        let (log_sender, log_receiver) = mpsc::channel::<String>();
        let logs_for_worker = log_sender.clone();
        std::thread::spawn(move || {
            let result =
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| work(logs_for_worker)))
                    .unwrap_or_else(|payload| Err(panic_payload(payload)));
            let _ = sender.send(result);
        });

        let state = self.clone();
        let mut done = Some(done);
        glib::timeout_add_local(Duration::from_millis(40), move || {
            let result = receiver.try_recv();
            while let Ok(message) = log_receiver.try_recv() {
                update(message);
            }
            match result {
                Ok(result) => {
                    if let Some(done) = done.take() {
                        state.finish();
                        done(result);
                    }
                    glib::ControlFlow::Break
                }
                Err(TryRecvError::Empty) => glib::ControlFlow::Continue,
                Err(TryRecvError::Disconnected) => {
                    if let Some(done) = done.take() {
                        state.finish();
                        done(Err("background worker stopped unexpectedly".to_string()));
                    }
                    glib::ControlFlow::Break
                }
            }
        });
    }

    fn finish(&self) {
        if let Some(source) = self.pulse.borrow_mut().take() {
            source.remove();
        }
        self.progress_bar.set_fraction(0.0);
        self.run_button.set_sensitive(true);
        self.busy.set(false);
    }
}

fn panic_payload(payload: Box<dyn Any + Send>) -> String {
    if let Some(message) = payload.downcast_ref::<&str>() {
        (*message).to_string()
    } else if let Some(message) = payload.downcast_ref::<String>() {
        message.clone()
    } else {
        "background worker panicked".to_string()
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;
    use std::time::{Duration, Instant};

    use gtk::{gio, glib};

    use super::*;

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gtk-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn read_view(view: &gtk::TextView) -> String {
        let buffer = view.buffer();
        buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string()
    }

    fn wait_for_result(view: &gtk::TextView, done: impl Fn(&str) -> bool) -> String {
        let context = glib::MainContext::default();
        let deadline = Instant::now() + Duration::from_secs(5);
        loop {
            while context.iteration(false) {}
            let text = read_view(view);
            if done(&text) || Instant::now() >= deadline {
                return text;
            }
            std::thread::sleep(Duration::from_millis(10));
        }
    }

    fn wait_until(mut done: impl FnMut() -> bool) -> bool {
        let context = glib::MainContext::default();
        let deadline = Instant::now() + Duration::from_secs(5);
        loop {
            while context.iteration(false) {}
            if done() {
                return true;
            }
            if Instant::now() >= deadline {
                return false;
            }
            std::thread::sleep(Duration::from_millis(10));
        }
    }

    struct TestEnvGuard {
        key: &'static str,
        previous: Option<std::ffi::OsString>,
    }

    impl TestEnvGuard {
        fn set(key: &'static str, value: &std::ffi::OsStr) -> Self {
            let previous = std::env::var_os(key);
            unsafe {
                std::env::set_var(key, value);
            }
            Self { key, previous }
        }
    }

    impl Drop for TestEnvGuard {
        fn drop(&mut self) {
            unsafe {
                match &self.previous {
                    Some(value) => std::env::set_var(self.key, value),
                    None => std::env::remove_var(self.key),
                }
            }
        }
    }

    fn load_page_in(menu_path: &[&str], title: &str) -> crate::page_loader::LoadedPage {
        let menu_path: Vec<String> = menu_path
            .iter()
            .map(|segment| (*segment).to_string())
            .collect();
        crate::page_loader::load(&menu_path, title)
            .unwrap_or_else(|error| panic!("{title} should load from the gresource: {error}"))
    }

    fn load_page(title: &str) -> crate::page_loader::LoadedPage {
        load_page_in(&["Others", "Table/Text File Manipulator"], title)
    }

    #[test]
    fn go_kegg_menu_titles_are_marked_implemented() {
        for title in [
            "GO Annotation",
            "GO Enrichment",
            "GO Level Count",
            "GO Level Compare",
            "GO Term Parse",
            "Prepare GO Annotation for BiNGO in Cytoscape",
            "KEGG Enrichment Analyse",
            "KEGG Pathway Map Illustrate",
            "eggNOG-mapper Helper",
            "eggNOG-mapper (local)",
            "Simple Enrich",
            "Enrichment Bar Plot",
        ] {
            assert!(super::is_implemented(title), "{title} must be implemented");
        }
    }

    #[test]
    fn graphics_menu_titles_are_all_implemented() {
        fn collect(node: crate::menu::MenuNode, titles: &mut Vec<&'static str>) {
            match node {
                crate::menu::MenuNode::Group(_, children) => {
                    for child in children {
                        collect(*child, titles);
                    }
                }
                crate::menu::MenuNode::Leaf(title) => titles.push(title),
            }
        }

        let graphics = crate::menu::MENU
            .iter()
            .find_map(|node| match *node {
                crate::menu::MenuNode::Group("Graphics", children) => Some(children),
                _ => None,
            })
            .expect("Graphics group should exist");
        let mut titles = Vec::new();
        for node in graphics {
            collect(*node, &mut titles);
        }
        assert_eq!(titles.len(), 53);
        let missing: Vec<_> = titles
            .iter()
            .copied()
            .filter(|title| !super::is_implemented(title))
            .collect();
        assert!(
            missing.is_empty(),
            "Graphics pages still marked unimplemented: {missing:?}"
        );
    }

    #[test]
    #[allow(deprecated)]
    fn gtk_pages_run_headlessly() {
        if gtk::init().is_err() {
            eprintln!("skipping GTK test: no display available");
            return;
        }
        let resource = gio::Resource::from_data(&glib::Bytes::from_static(include_bytes!(
            concat!(env!("OUT_DIR"), "/gntools.gresource")
        )))
        .expect("failed to load gntools.gresource");
        gio::resources_register(&resource);

        let window = gtk::Window::new();

        // File Line Count: pasted text with empty and annotation filters.
        {
            let loaded = load_page("File Line Count");
            super::setup(&loaded.builder, &window, "File Line Count")
                .expect("line count setup should find all widgets");
            let paste: gtk::TextView = loaded.builder.object("paste_textview").unwrap();
            paste.buffer().set_text("a\n\n#note\nb\n");
            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            input_notebook.set_current_page(Some(1));
            let remove_empty_check: gtk::CheckButton =
                loaded.builder.object("remove_empty_check").unwrap();
            remove_empty_check.set_active(true);
            let anno_flag_entry: gtk::Entry = loaded.builder.object("anno_flag_entry").unwrap();
            anno_flag_entry.set_text("#");
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Number of Line:"));
            assert_eq!(result, "# File Line Count\nNumber of Line:2\n");
            let log = read_view(&log_view);
            assert!(log.contains("Counting pasted text"), "{log:?}");
            assert!(log.contains("Done: 2 line(s)."), "{log:?}");
            assert!(run_button.is_sensitive());
        }

        // File MD5Sum: one file with a leading zero nibble in its digest and
        // live worker log delivery.
        {
            let loaded = load_page("File MD5Sum");
            super::setup(&loaded.builder, &window, "File MD5Sum")
                .expect("MD5 setup should find all widgets");
            let path = temp_path("md5.txt");
            std::fs::write(&path, b"a").unwrap();
            let input_textview: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            input_textview.buffer().set_text(&path.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# File MD5Sum\n{}\tcc175b9c0f1b6a831c399e269772661\n",
                    path.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[MD5] {}\n", path.display())),
                "{log:?}"
            );
            assert!(log.contains("Done: 1 file(s)."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(path);
        }

        // Invalid Char Clean: blank-line filtering, non-ASCII replacement,
        // optional output file, and worker log delivery.
        {
            let loaded = load_page("Invalid Char Clean");
            super::setup(&loaded.builder, &window, "Invalid Char Clean")
                .expect("Invalid Char Clean setup should find all widgets");
            let input = temp_path("clean-input.txt");
            let output = temp_path("clean-output.txt");
            std::fs::write(&input, "aé\r\n\r\n\t\nok\tline\n😀\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Invalid Char Clean\nOutput: {}\n\na_\nok\tline\n__\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "a_\nok\tline\n__\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[Clean] Invalid Char: [é] at line:1"),
                "{log:?}"
            );
            assert!(
                log.contains("[Clean] Invalid Char: [😀] at line:5"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Clean] Wrote 3 line(s) to {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[Clean] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Table Cast: file input with output file, then pasted input with a
        // custom NA value and no output file.
        {
            let loaded = load_page("Table Cast");
            super::setup(&loaded.builder, &window, "Table Cast")
                .expect("Table Cast setup should find all widgets");
            let input = temp_path("cast-input.tsv");
            let output = temp_path("cast-output.tsv");
            std::fs::write(&input, "r1\tc1\tv1\nr1\tc2\tv2\nr2\tc1\tv3\n").unwrap();
            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            input_notebook.set_current_page(Some(0));
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let na_entry: gtk::Entry = loaded.builder.object("na_entry").unwrap();
            let paste: gtk::TextView = loaded.builder.object("paste_textview").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Cast\nOutput: {}\n\n\tc1\tc2\nr1\tv1\tv2\nr2\tv3\tNA\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "\tc1\tc2\nr1\tv1\tv2\nr2\tv3\tNA\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[TableCast] Casting {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[TableCast] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[TableCast] Done."), "{log:?}");

            result_view.buffer().set_text("");
            input_notebook.set_current_page(Some(1));
            paste.buffer().set_text("r1\tc1\tv1\nr2\tc2\tv2\n");
            output_entry.set_text("");
            na_entry.set_text("MISSING");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                "# Table Cast\n\tc1\tc2\nr1\tv1\tMISSING\nr2\tMISSING\tv2\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[TableCast] Casting pasted text ..."),
                "{log:?}"
            );
            assert!(log.contains("[TableCast] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Table Append: two files, the TBtools column-skip join quirk and an
        // optional output file.
        {
            let loaded = load_page("Table Append");
            super::setup(&loaded.builder, &window, "Table Append")
                .expect("Table Append setup should find all widgets");
            let first = temp_path("append-first.tsv");
            let second = temp_path("append-second.tsv");
            let output = temp_path("append-output.tsv");
            std::fs::write(&first, "name1\tid1\tA\nname2\tid2\tB\n").unwrap();
            std::fs::write(&second, "id1\tX\tY\nid1\tZ\tW\nid2\tP\tQ\n").unwrap();
            let input1: gtk::Entry = loaded.builder.object("input1_entry").unwrap();
            input1.set_text(&first.to_string_lossy());
            let input2: gtk::Entry = loaded.builder.object("input2_entry").unwrap();
            input2.set_text(&second.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let index1: gtk::SpinButton = loaded.builder.object("index1_spin").unwrap();
            index1.set_value(1.0);
            let index2: gtk::SpinButton = loaded.builder.object("index2_spin").unwrap();
            index2.set_value(0.0);
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Append\nOutput: {}\n\nname1\tid1\tA\tid1\tY;id1\tW\nname2\tid2\tB\tid2\tQ\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "name1\tid1\tA\tid1\tY;id1\tW\nname2\tid2\tB\tid2\tQ\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Append] {} (key 1) <- {} (key 0) ...",
                    first.display(),
                    second.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Append] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[Append] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(first);
            let _ = std::fs::remove_file(second);
            let _ = std::fs::remove_file(output);
        }

        // Table Column Unique: file input with header/frequency sort/output,
        // then pasted input with a custom regex separator.
        {
            let loaded = load_page("Table Column Unique");
            super::setup(&loaded.builder, &window, "Table Column Unique")
                .expect("Table Column Unique setup should find all widgets");
            let input = temp_path("unique-input.tsv");
            let output = temp_path("unique-output.tsv");
            std::fs::write(
                &input,
                "#comment\nid\tgroup\tvalue\ng1\ta\t1\ng2\tb\t2\ng3\ta\t3\n\nshort\n#another\tx\ty\n",
            )
            .unwrap();
            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            input_notebook.set_current_page(Some(0));
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let column_spin: gtk::SpinButton = loaded.builder.object("column_spin").unwrap();
            column_spin.set_value(1.0);
            let separator_entry: gtk::Entry = loaded.builder.object("separator_entry").unwrap();
            separator_entry.set_text("\\t");
            let comment_entry: gtk::Entry = loaded.builder.object("comment_entry").unwrap();
            comment_entry.set_text("#");
            let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
            header_check.set_active(true);
            let sort_check: gtk::CheckButton = loaded.builder.object("sort_check").unwrap();
            sort_check.set_active(true);
            let count_check: gtk::CheckButton = loaded.builder.object("count_check").unwrap();
            count_check.set_active(true);
            let paste: gtk::TextView = loaded.builder.object("paste_textview").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Column Unique\nOutput: {}\n\ngroup\tCount\na\t2\nb\t1\nx\t1\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "group\tCount\na\t2\nb\t1\nx\t1\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[ColumnUnique] Counting column 1 of {}",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ColumnUnique] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[ColumnUnique] Skip short line: 'short'"),
                "{log:?}"
            );
            assert!(log.contains("[ColumnUnique] Done."), "{log:?}");

            result_view.buffer().set_text("");
            input_notebook.set_current_page(Some(1));
            paste.buffer().set_text("a,1;b\na,2;c\n");
            output_entry.set_text("");
            separator_entry.set_text("[,;]");
            header_check.set_active(false);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, "# Table Column Unique\n1\t1\n2\t1\n");
            let log = read_view(&log_view);
            assert!(
                log.contains("[ColumnUnique] Counting column 1 of pasted text"),
                "{log:?}"
            );
            assert!(log.contains("[ColumnUnique] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Table Collapse: custom separator, duplicate-row merge, cleanup and
        // missing-value filling.
        {
            let loaded = load_page("Table Collapse");
            super::setup(&loaded.builder, &window, "Table Collapse")
                .expect("Table Collapse setup should find all widgets");
            let input = temp_path("collapse-input.tsv");
            let output = temp_path("collapse-output.tsv");
            std::fs::write(&input, "id,A,B\nr1,x;y,1\nr1,x,2\nr2,z\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let key_spin: gtk::SpinButton = loaded.builder.object("key_spin").unwrap();
            key_spin.set_value(0.0);
            let sep_entry: gtk::Entry = loaded.builder.object("sep_entry").unwrap();
            sep_entry.set_text(",");
            let comment_entry: gtk::Entry = loaded.builder.object("comment_entry").unwrap();
            comment_entry.set_text("#");
            let na_entry: gtk::Entry = loaded.builder.object("na_entry").unwrap();
            na_entry.set_text("MISSING");
            let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
            header_check.set_active(true);
            let empty_check: gtk::CheckButton = loaded.builder.object("empty_check").unwrap();
            empty_check.set_active(true);
            let dup_check: gtk::CheckButton = loaded.builder.object("dup_check").unwrap();
            dup_check.set_active(true);
            let first_check: gtk::CheckButton = loaded.builder.object("first_check").unwrap();
            first_check.set_active(false);
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Collapse\nOutput: {}\n\nid,A,B\nr1\tx;y\t1;2\nr2\tz\tMISSING\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "id,A,B\nr1\tx;y\t1;2\nr2\tz\tMISSING\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[Collapse] Collapsing {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Collapse] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[Collapse] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Table Column Collapse: the six aggregation modes use Java HashSet
        // sample order; the page reports the generated table.
        {
            let loaded = load_page("Table Column Collapse");
            super::setup(&loaded.builder, &window, "Table Column Collapse")
                .expect("Table Column Collapse setup should find all widgets");
            let input = temp_path("column-collapse-input.tsv");
            let groups = temp_path("column-collapse-groups.tsv");
            let output = temp_path("column-collapse-output.tsv");
            std::fs::write(&input, "Gene\tS1\tS2\tS3\tS4\tS5\nr1\t1\t2\t3\t4\t5\n").unwrap();
            std::fs::write(&groups, "S1\tA\nS2\tA\nS5\tA\nS3\tB\nS4\tB\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let group_entry: gtk::Entry = loaded.builder.object("group_entry").unwrap();
            group_entry.set_text(&groups.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let type_dropdown: gtk::DropDown = loaded.builder.object("type_dropdown").unwrap();
            type_dropdown.set_selected(1);
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Column Collapse\nOutput: {}\n\n\tA\tB\nr1\t8.0\t7.0\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "\tA\tB\nr1\t8.0\t7.0\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[ColCollapse] Collapsing {} by Sum ...",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ColCollapse] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ColCollapse] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(groups);
            let _ = std::fs::remove_file(output);
        }

        // Trans Value Sum: transcript matrix plus transcript-to-gene map,
        // including the no-hit transcript warning and output summary.
        {
            let loaded = load_page("Trans Value Sum");
            super::setup(&loaded.builder, &window, "Trans Value Sum")
                .expect("Trans Value Sum setup should find all widgets");
            let matrix = temp_path("trans-value-matrix.tsv");
            let map = temp_path("trans-value-map.tsv");
            let output = temp_path("trans-value-output.tsv");
            std::fs::write(&matrix, "Transcript\tT1\tT2\nTX1\t1\t2\nTX2\t3\t4\n").unwrap();
            std::fs::write(&map, "TX1\tG1\nTX2\tG1\nTX3\tG2\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&matrix.to_string_lossy());
            let map_entry: gtk::Entry = loaded.builder.object("map_entry").unwrap();
            map_entry.set_text(&map.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Trans Value Sum\nOutput: {}\n\nTranscript\tT1\tT2\nG1\t4.0\t6.0\nG2\t0.0\t0.0\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "Transcript\tT1\tT2\nG1\t4.0\t6.0\nG2\t0.0\t0.0\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[TransSum] Summing {} ...", matrix.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[TransSum] Warning: Expression Matrix do not cover transcript:[TX3]"),
                "{log:?}"
            );
            assert!(
                log.contains("[TransSum] 1 transcripts are not detected."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[TransSum] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[TransSum] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(matrix);
            let _ = std::fs::remove_file(map);
            let _ = std::fs::remove_file(output);
        }

        // Table Column(Simple) Manipulate: header-name selection and
        // output file, then no-header index selection with the comma separator.
        {
            let loaded = load_page("Table Column(Simple) Manipulate");
            super::setup(&loaded.builder, &window, "Table Column(Simple) Manipulate")
                .expect("Table Column(Simple) Manipulate setup should find all widgets");
            let input = temp_path("select-input.tsv");
            let second_input = temp_path("select-comma.tsv");
            let output = temp_path("select-output.tsv");
            std::fs::write(
                &input,
                "#comment\nA\tB\tC\nx\t1\tp\ny\t2\tq\nz\t3\nshort\tx\n\n#comment\trow\n",
            )
            .unwrap();
            std::fs::write(&second_input, "a,b,c\n1,2,3\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
            header_check.set_active(true);
            let sep_dropdown: gtk::DropDown = loaded.builder.object("sep_dropdown").unwrap();
            sep_dropdown.set_selected(0);
            let comment_entry: gtk::Entry = loaded.builder.object("comment_entry").unwrap();
            comment_entry.set_text("#");
            let columns_textview: gtk::TextView =
                loaded.builder.object("columns_textview").unwrap();
            columns_textview.buffer().set_text("B\nA\n");
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Column(Simple) Manipulate\nOutput: {}\n\nB\tA\n1\tx\n2\ty\n3\tz\nx\tshort\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "B\tA\n1\tx\n2\ty\n3\tz\nx\tshort\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[ColumnSelect] Keeping 2 column(s) of {} ...",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ColumnSelect] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ColumnSelect] Done."), "{log:?}");

            result_view.buffer().set_text("");
            input_entry.set_text(&second_input.to_string_lossy());
            output_entry.set_text("");
            header_check.set_active(false);
            sep_dropdown.set_selected(1);
            columns_textview.buffer().set_text("Column 2\nColumn 0\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, "# Table Column(Simple) Manipulate\nc\ta\n3\t1\n");
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[ColumnSelect] Keeping 2 column(s) of {} ...",
                    second_input.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[ColumnSelect] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(second_input);
            let _ = std::fs::remove_file(output);
        }

        // Table Column(Batch) Manipulate: pattern-order selection with an
        // output file, then Contain mode with input-order sorting.
        {
            let loaded = load_page("Table Column(Batch) Manipulate");
            super::setup(&loaded.builder, &window, "Table Column(Batch) Manipulate")
                .expect("Table Column(Batch) Manipulate setup should find all widgets");
            let input = temp_path("batch-input.tsv");
            let output = temp_path("batch-output.tsv");
            std::fs::write(&input, "A\tB\tC\tD\n1\t2\t3\t4\n5\t6\t7\t8\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let sep_dropdown: gtk::DropDown = loaded.builder.object("sep_dropdown").unwrap();
            sep_dropdown.set_selected(0);
            let match_dropdown: gtk::DropDown = loaded.builder.object("match_dropdown").unwrap();
            match_dropdown.set_selected(0);
            let case_check: gtk::CheckButton = loaded.builder.object("case_check").unwrap();
            case_check.set_active(false);
            let sort_check: gtk::CheckButton = loaded.builder.object("sort_check").unwrap();
            sort_check.set_active(true);
            let patterns_textview: gtk::TextView =
                loaded.builder.object("patterns_textview").unwrap();
            patterns_textview.buffer().set_text("C\nA\n");
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Column(Batch) Manipulate\nOutput: {}\n\nC\tA\n3\t1\n7\t5\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "C\tA\n3\t1\n7\t5\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[ColBatch] Selecting columns with 2 pattern(s) ..."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ColBatch] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ColBatch] Done."), "{log:?}");

            result_view.buffer().set_text("");
            output_entry.set_text("");
            match_dropdown.set_selected(1);
            case_check.set_active(true);
            sort_check.set_active(false);
            patterns_textview.buffer().set_text("B\nA\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                "# Table Column(Batch) Manipulate\nA\tB\n1\t2\n5\t6\n"
            );
            let log = read_view(&log_view);
            assert!(log.contains("[ColBatch] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Table Row Manipulate: sorted Match/Extract with an output file, then
        // numeric Bigger/Filter without an output file.
        {
            let loaded = load_page("Table Row Manipulate");
            super::setup(&loaded.builder, &window, "Table Row Manipulate")
                .expect("Table Row Manipulate setup should find all widgets");
            let input = temp_path("rowmanip-input.tsv");
            let output = temp_path("rowmanip-output.tsv");
            std::fs::write(
                &input,
                "#comment\nID\tName\tScore\na\tAlpha\t1\nb\tBeta\t2\nc\tAlpha\t3\nd\tDelta\t4\ne\tEps\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let column_entry: gtk::Entry = loaded.builder.object("column_entry").unwrap();
            column_entry.set_text("ID");
            let sep_dropdown: gtk::DropDown = loaded.builder.object("sep_dropdown").unwrap();
            sep_dropdown.set_selected(0);
            let cond_dropdown: gtk::DropDown = loaded.builder.object("cond_dropdown").unwrap();
            cond_dropdown.set_selected(0);
            let mode_dropdown: gtk::DropDown = loaded.builder.object("mode_dropdown").unwrap();
            mode_dropdown.set_selected(0);
            let comment_entry: gtk::Entry = loaded.builder.object("comment_entry").unwrap();
            comment_entry.set_text("#");
            let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
            header_check.set_active(true);
            let case_check: gtk::CheckButton = loaded.builder.object("case_check").unwrap();
            case_check.set_active(true);
            let regex_check: gtk::CheckButton = loaded.builder.object("regex_check").unwrap();
            regex_check.set_active(false);
            let sort_check: gtk::CheckButton = loaded.builder.object("sort_check").unwrap();
            sort_check.set_active(true);
            let ids_textview: gtk::TextView = loaded.builder.object("ids_textview").unwrap();
            ids_textview.buffer().set_text("c\na\n");
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Table Row Manipulate\nOutput: {}\n\nID\tName\tScore\nc\tAlpha\t3\na\tAlpha\t1\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "ID\tName\tScore\nc\tAlpha\t3\na\tAlpha\t1\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[RowManipulate] Extract rows by Match on ID ..."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[RowManipulate] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[RowManipulate] Done."), "{log:?}");

            result_view.buffer().set_text("");
            output_entry.set_text("");
            column_entry.set_text("Score");
            ids_textview.buffer().set_text("2");
            cond_dropdown.set_selected(3);
            mode_dropdown.set_selected(1);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                "# Table Row Manipulate\nID\tName\tScore\na\tAlpha\t1\nb\tBeta\t2\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[RowManipulate] Filter rows by Bigger on Score ..."),
                "{log:?}"
            );
            assert!(
                log.contains("[RowManipulate] Skip short line: 'e\\tEps'"),
                "{log:?}"
            );
            assert!(log.contains("[RowManipulate] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // TAU Calc: file input, optional output file and Java double output.
        {
            let loaded = load_page_in(
                &["Others", "Gene Expression"],
                "Tissue Specificity Index (TAU) Calc",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Tissue Specificity Index (TAU) Calc",
            )
            .expect("TAU Calc setup should find all widgets");
            let input = temp_path("tau-input.tsv");
            let output = temp_path("tau-output.tsv");
            std::fs::write(
                &input,
                "Gene\tS1\tS2\tS3\nG1\t1\t3\t2\nG2\t0\t0\t0\nG3\t2\t2\t2\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = "Preferred Sample\tTAU Index\tGene\tS1\tS2\tS3\nS2\t0.5\tG1\t1\t3\t2\nS1\t0.0\tG2\t0\t0\t0\nS1\t0.0\tG3\t2\t2\t2\n";
            assert_eq!(
                result,
                format!("# TAU Calc\nOutput: {}\n\n{expected}", output.display())
            );
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[TAU] Computing TAU for {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[TAU] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[TAU] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Genbank Info. Extract: a GenBank file and optional output file.
        {
            let loaded = load_page("Genbank Info. Extract");
            super::setup(&loaded.builder, &window, "Genbank Info. Extract")
                .expect("Genbank Info. Extract setup should find all widgets");
            let input = temp_path("genbank-input.gb");
            let output = temp_path("genbank-output.tsv");
            std::fs::write(
                &input,
                "LOCUS       seq1 4 bp DNA linear\nDEFINITION  First record\nACCESSION   ABC123\nFEATURES             Location/Qualifiers\n     source          1..4\n                     /organism=\"Escherichia coli\"\n                     /mol_type=\"genomic DNA\"\n//\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = "locus\tdefinition\taccession\tversion\tkeyword\tsource\tsource_organism\tfeature_source_organism\tfeature_source_mol_type\tfeature_source_strain\tfeature_source_isolate\tfeature_source_isolation_source\tfeature_source_db_xerf\tfeature_source_lab_host\tfeature_source_country\tfeature_source_collection_date\tfeature_source_collected_by\tfeature_source_identified_by\nseq1\tFirst record\tABC123\t\t\t\t\tEscherichia coli\tgenomic DNA\t\t\t\t\t\t\t\t\t\t\n";
            assert_eq!(
                result,
                format!(
                    "# Genbank Info. Extract\nOutput: {}\n\n{expected}",
                    output.display()
                )
            );
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[GenbankInfo] Parsing {} ...", input.display())),
                "{log:?}"
            );
            assert!(log.contains("[GenbankInfo] seq1"), "{log:?}");
            assert!(
                log.contains(&format!("[GenbankInfo] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[GenbankInfo] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Table Transposition: comma separators and a directory output
        // fallback deriving <input_stem>.transposed.xls.
        {
            let loaded = load_page("Table Transposition");
            super::setup(&loaded.builder, &window, "Table Transposition")
                .expect("Table Transposition setup should find all widgets");
            let input = temp_path("transpose-input.tsv");
            let output_dir = temp_path("transpose-output-dir");
            std::fs::create_dir_all(&output_dir).unwrap();
            std::fs::write(&input, "a,b\nc,d\n").unwrap();
            let in_sep_entry: gtk::Entry = loaded.builder.object("in_sep_entry").unwrap();
            in_sep_entry.set_text(",");
            let out_sep_entry: gtk::Entry = loaded.builder.object("out_sep_entry").unwrap();
            out_sep_entry.set_text(",");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output_dir.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let stem = input.file_stem().unwrap().to_string_lossy();
            let derived = output_dir.join(format!("{stem}.transposed.xls"));
            let expected = "a,c\nb,d\n";
            assert_eq!(
                result,
                format!(
                    "# Table Transposition\nOutput: {}\n\n{expected}",
                    derived.display()
                )
            );
            assert_eq!(std::fs::read_to_string(&derived).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Transpose] Input {} (separator ',') ...",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Transpose] Wrote 2 row(s) to {}",
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Transpose] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_dir_all(output_dir);
        }

        // Table Merge: explicit output with NA filling, then default output
        // next to the first input and duplicate-key auto-collapse.
        {
            let loaded = load_page("Table Merge");
            super::setup(&loaded.builder, &window, "Table Merge")
                .expect("Table Merge setup should find all widgets");
            let work_dir = temp_path("merge-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let a = work_dir.join("a.tsv");
            let b = work_dir.join("b.tsv");
            let d = work_dir.join("d.tsv");
            let e = work_dir.join("e.tsv");
            let explicit = temp_path("merge-explicit.tsv");
            std::fs::write(&a, "Key\tA1\tA2\nK1\t1\t2\nK2\t3\t4\nK4\t9\t9\n").unwrap();
            std::fs::write(&b, "Key\tB1\nK1\t5\nK3\t6\n").unwrap();
            std::fs::write(&d, "Key\tV1\tV2\nK1\ta;b\t1\nK1\tc\t2\nK2\tx\t3\n").unwrap();
            std::fs::write(&e, "Key\tW\nK1\tz\n").unwrap();

            let files_textview: gtk::TextView = loaded.builder.object("files_textview").unwrap();
            let key_spin: gtk::SpinButton = loaded.builder.object("key_spin").unwrap();
            key_spin.set_value(0.0);
            let sep_dropdown: gtk::DropDown = loaded.builder.object("sep_dropdown").unwrap();
            sep_dropdown.set_selected(0);
            let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
            header_check.set_active(true);
            let comment_entry: gtk::Entry = loaded.builder.object("comment_entry").unwrap();
            comment_entry.set_text("#");
            let na_entry: gtk::Entry = loaded.builder.object("na_entry").unwrap();
            na_entry.set_text("NA");
            let filename_check: gtk::CheckButton = loaded.builder.object("filename_check").unwrap();
            filename_check.set_active(true);
            let mergekey_check: gtk::CheckButton = loaded.builder.object("mergekey_check").unwrap();
            mergekey_check.set_active(true);
            let rmkey_check: gtk::CheckButton = loaded.builder.object("rmkey_check").unwrap();
            rmkey_check.set_active(true);
            let appendonly_check: gtk::CheckButton =
                loaded.builder.object("appendonly_check").unwrap();
            appendonly_check.set_active(false);
            let collapse_check: gtk::CheckButton = loaded.builder.object("collapse_check").unwrap();
            collapse_check.set_active(true);
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&explicit.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            files_textview
                .buffer()
                .set_text(&format!("{}\n{}\n", a.display(), b.display()));
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains(&explicit.to_string_lossy().into_owned())
            });
            assert_eq!(
                result,
                format!(
                    "# Table Merge\nTables: 2\nKey column: 0\nSeparator: tab\nOutput: {}\n",
                    explicit.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&explicit).unwrap(),
                "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nMergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\tNA\nK4\t9\t9\tNA\nK3\tNA\tNA\t6\n"
            );
            let log = read_view(&log_view);
            assert!(log.contains("[Merge] Merging 2 table(s) ..."), "{log:?}");
            assert!(
                log.contains(&format!("[Merge] Wrote {}", explicit.display())),
                "{log:?}"
            );
            assert!(log.contains("[Merge] Done."), "{log:?}");

            files_textview
                .buffer()
                .set_text(&format!("{}\n{}\n", d.display(), e.display()));
            output_entry.set_text("");
            run_button.emit_clicked();
            let derived = work_dir.join("MergedTable.tsv");
            let result = wait_for_result(&result_view, |text| {
                text.contains(&derived.to_string_lossy().into_owned())
            });
            assert_eq!(
                result,
                format!(
                    "# Table Merge\nTables: 2\nKey column: 0\nSeparator: tab\nOutput: {}\n",
                    derived.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&derived).unwrap(),
                "MergedKey\td.tsv.V1\td.tsv.V2\te.tsv.V1\nMergedKey\tV1\tV2\tW\nK1\ta;b;c\t1;2\tz\nK2\tx\t3\tNA\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[Merge] Collapsed duplicate keys in d.tsv"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Merge] Wrote {}", derived.display())),
                "{log:?}"
            );
            assert_eq!(log.matches("[Merge] Done.").count(), 2, "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(explicit);
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Pretty Table: file input with a comma separator and output file,
        // then pasted input with limit/from-last and a custom output separator.
        {
            let loaded = load_page("Pretty Table");
            super::setup(&loaded.builder, &window, "Pretty Table")
                .expect("Pretty Table setup should find all widgets");
            let input = temp_path("pretty-input.txt");
            let output = temp_path("pretty-output.txt");
            std::fs::write(&input, "a,b\nc,d\n").unwrap();
            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let in_sep_entry: gtk::Entry = loaded.builder.object("in_sep_entry").unwrap();
            in_sep_entry.set_text(",");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = "a\tb\nc\td\n";
            assert_eq!(
                result,
                format!("# Pretty Table\nOutput: {}\n\n{expected}", output.display())
            );
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[PrettyTable] {} (split ',', limit 0) ...",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[PrettyTable] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[PrettyTable] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            input_notebook.set_current_page(Some(1));
            let paste_textview: gtk::TextView = loaded.builder.object("paste_textview").unwrap();
            paste_textview.buffer().set_text("a,b,c,d\ne,f\n");
            let limit_spin: gtk::SpinButton = loaded.builder.object("limit_spin").unwrap();
            limit_spin.set_value(2.0);
            let from_last_check: gtk::CheckButton =
                loaded.builder.object("from_last_check").unwrap();
            from_last_check.set_active(true);
            let out_sep_entry: gtk::Entry = loaded.builder.object("out_sep_entry").unwrap();
            out_sep_entry.set_text("::");
            output_entry.set_text("");
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, "# Pretty Table\nabc::d:\ne::f:\n");
            let log = read_view(&log_view);
            assert!(
                log.contains("[PrettyTable] Pasted text (split ',', limit 2) ..."),
                "{log:?}"
            );
            assert!(log.contains("[PrettyTable] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Batch String Replace: file/map input with an output file, then the
        // same files with full-word matching disabled.
        {
            let loaded = load_page("Batch String Replace");
            super::setup(&loaded.builder, &window, "Batch String Replace")
                .expect("Batch String Replace setup should find all widgets");
            let input = temp_path("replace-input.txt");
            let map = temp_path("replace-map.txt");
            let output = temp_path("replace-output.txt");
            std::fs::write(&input, "abc ab a\n").unwrap();
            std::fs::write(&map, "a\tX\nab\tY\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let map_entry: gtk::Entry = loaded.builder.object("map_entry").unwrap();
            map_entry.set_text(&map.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Batch String Replace\nOutput: {}\n\nabc Y X\n",
                    output.display()
                )
            );
            assert_eq!(std::fs::read_to_string(&output).unwrap(), "abc Y X\n");
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Replace] {} with map {} (full word: True) ...",
                    input.display(),
                    map.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Replace] 2 replacement rule(s)."), "{log:?}");
            assert!(
                log.contains(&format!(
                    "[Replace] Wrote 1 line(s) to {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Replace] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            let fullword_check: gtk::CheckButton = loaded.builder.object("fullword_check").unwrap();
            fullword_check.set_active(false);
            output_entry.set_text("");
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, "# Batch String Replace\nXbc Xb X\n");
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Replace] {} with map {} (full word: False) ...",
                    input.display(),
                    map.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Replace] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(map);
            let _ = std::fs::remove_file(output);
        }

        // Zip Utils: default archive next to the packed directory, then
        // unpacking into an explicit destination directory.
        {
            let loaded = load_page("Zip Utils");
            super::setup(&loaded.builder, &window, "Zip Utils")
                .expect("Zip Utils setup should find all widgets");
            let work_dir = temp_path("zip-work");
            let source = work_dir.join("source");
            std::fs::create_dir_all(source.join("sub")).unwrap();
            std::fs::write(source.join("a.txt"), "A\n").unwrap();
            std::fs::write(source.join("sub").join("b.txt"), "B\n").unwrap();
            let archive = work_dir.join("source.zip");

            let pack_dir_entry: gtk::Entry = loaded.builder.object("pack_dir_entry").unwrap();
            let pack_out_entry: gtk::Entry = loaded.builder.object("pack_out_entry").unwrap();
            let pack_btn: gtk::Button = loaded.builder.object("pack_btn").unwrap();
            let unpack_entry: gtk::Entry = loaded.builder.object("unpack_entry").unwrap();
            let unpack_out_entry: gtk::Entry = loaded.builder.object("unpack_out_entry").unwrap();
            let unpack_run_btn: gtk::Button = loaded.builder.object("unpack_run_btn").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            pack_dir_entry.set_text(&source.to_string_lossy());
            pack_out_entry.set_text("");
            pack_btn.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Packed: 2 file(s)"));
            assert_eq!(
                result,
                format!(
                    "# Zip Utils\n\nPacked: 2 file(s)\nArchive: {}\n",
                    archive.display()
                )
            );
            assert!(archive.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[Zip] Packing {} ...", source.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Zip] Packed 2 file(s) into {}",
                    archive.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Zip] Pack done."), "{log:?}");

            let target = work_dir.join("unpacked");
            unpack_entry.set_text(&archive.to_string_lossy());
            unpack_out_entry.set_text(&target.to_string_lossy());
            unpack_run_btn.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Unpacked: 2 file(s)"));
            assert_eq!(
                result,
                format!(
                    "# Zip Utils\n\nUnpacked: 2 file(s)\nDirectory: {}\n",
                    target.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(target.join("source").join("a.txt")).unwrap(),
                "A\n"
            );
            assert_eq!(
                std::fs::read_to_string(target.join("source").join("sub").join("b.txt")).unwrap(),
                "B\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[Zip] Unpacking {} ...", archive.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Zip] Unpacked 2 file(s) into {}",
                    target.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Zip] Unpack done."), "{log:?}");
            assert!(pack_btn.is_sensitive());
            assert!(unpack_run_btn.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Zip Utils (split volumes): pack into one .001 volume and join/unpack
        // it again through the split-page controls.
        {
            let loaded = load_page("Zip Utils (split volumes)");
            super::setup(&loaded.builder, &window, "Zip Utils (split volumes)")
                .expect("Zip Utils split setup should find all widgets");
            let work_dir = temp_path("zip-split-work");
            let source = work_dir.join("source");
            std::fs::create_dir_all(&source).unwrap();
            std::fs::write(source.join("a.txt"), "A\n").unwrap();

            let pack_dir_entry: gtk::Entry = loaded.builder.object("pack_dir_entry").unwrap();
            let pack_out_entry: gtk::Entry = loaded.builder.object("pack_out_entry").unwrap();
            let volume_spin: gtk::SpinButton = loaded.builder.object("volume_spin").unwrap();
            let pack_btn: gtk::Button = loaded.builder.object("pack_btn").unwrap();
            let unpack_entry: gtk::Entry = loaded.builder.object("unpack_entry").unwrap();
            let unpack_out_entry: gtk::Entry = loaded.builder.object("unpack_out_entry").unwrap();
            let unpack_run_btn: gtk::Button = loaded.builder.object("unpack_run_btn").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            let base = work_dir.join("bundle");
            pack_dir_entry.set_text(&source.to_string_lossy());
            pack_out_entry.set_text(&base.to_string_lossy());
            volume_spin.set_value(1.0);
            pack_btn.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Volumes: 1"));
            assert_eq!(
                result,
                format!(
                    "# Zip Utils (split volumes)\n\nVolumes: 1\nBase: {}.zip\n",
                    base.display()
                )
            );
            let first_volume = work_dir.join("bundle.zip.001");
            assert!(first_volume.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[ZipSplit] Packing {} ...", source.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[Zip] Split into 1 volume(s) of 1 MB"),
                "{log:?}"
            );
            assert!(log.contains("[ZipSplit] Pack done."), "{log:?}");

            let target = work_dir.join("unpacked");
            unpack_entry.set_text(&first_volume.to_string_lossy());
            unpack_out_entry.set_text(&target.to_string_lossy());
            unpack_run_btn.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Files: 1"));
            assert_eq!(
                result,
                format!(
                    "# Zip Utils (split volumes)\n\nVolumes: 1\nFiles: 1\nDirectory: {}\n",
                    target.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(target.join("source").join("a.txt")).unwrap(),
                "A\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[ZipSplit] Joining {} ...",
                    first_volume.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Zip] Joined 1 volume(s),"), "{log:?}");
            assert!(log.contains("[ZipSplit] Unpack done."), "{log:?}");
            assert!(pack_btn.is_sensitive());
            assert!(unpack_run_btn.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // ID Rename: default map text, empty-map rejection, malformed map
        // line, unused/duplicate warnings, and mapped FASTA output.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "ID Rename");
            super::setup(&loaded.builder, &window, "ID Rename")
                .expect("ID Rename setup should find all widgets");
            let work_dir = temp_path("rename-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("output.fa");
            std::fs::write(
                &input,
                ">Old1 desc\nAC GT\n>Old2\nTTTT\n>Old3 desc\nGG\n>Old1 again\nAA\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let map_textview: gtk::TextView = loaded.builder.object("map_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let progress_bar: gtk::ProgressBar = loaded.builder.object("progress_bar").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(
                read_view(&map_textview),
                "# OldName\tNewName\n# Unigene_1\tNewGene_1\n"
            );
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Error: Rename map is empty.")
            });
            assert!(
                log.contains("Error: Rename map is empty. Expected lines: OldName<TAB>NewName"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");

            map_textview
                .buffer()
                .set_text("Old1\tNew1\nOld2\tNew1\nUnused\tX\nbad\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains(">New1 desc"));
            assert_eq!(
                result,
                ">New1 desc\nACGT\n>New1\nTTTT\n>Old3 desc\nGG\n>New1 again\nAA\n"
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">New1 desc\nACGT\n>New1\nTTTT\n>Old3 desc\nGG\n>New1 again\nAA\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[Rename] Line 4: expected OldName<TAB>NewName, got: 'bad'"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Rename] Starting: {} -> {} | 3 map entries",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Rename] Finished: 4 sequence(s); 3 renamed, 1 unchanged.\n[Rename] Warning: 1 rename map entry(ies) did not match any sequence ID.\n[Rename] Warning: 2 duplicate output ID(s) encountered.\n[Rename] Warning: 1 malformed map line(s).\n[Rename] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Fasta to Table Convert: FASTA file to table, direction mismatch,
        // then pasted table to FASTA with a malformed row and directory output.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "Fasta Tools"],
                "Fasta to Table Convert",
            );
            super::setup(&loaded.builder, &window, "Fasta to Table Convert")
                .expect("Fasta to Table Convert setup should find all widgets");
            let work_dir = temp_path("convert-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let table_input = work_dir.join("table.tsv");
            let output = work_dir.join("output.tsv");
            std::fs::write(&input, ">Gene1 desc\nAC GT\n>Gene2\nTTTT\n").unwrap();
            std::fs::write(&table_input, "A\tAC\n").unwrap();

            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let input_textview: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let f2t_check: gtk::CheckButton = loaded.builder.object("f2t_check").unwrap();
            let t2f_check: gtk::CheckButton = loaded.builder.object("t2f_check").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

            assert!(f2t_check.is_active());
            assert!(!t2f_check.is_active());
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, "Gene1 desc\tACGT\nGene2\tTTTT\n");
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "Gene1 desc\tACGT\nGene2\tTTTT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Convert] Starting: {} (Fasta to Table) -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Convert] Finished: 2 record(s) (Fasta to Table).\n[Convert] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text(&table_input.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "Error: Input does not look like a FASTA file. Use Table to Fasta for a table, or check the input."
                ),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");

            input_notebook.set_current_page(Some(1));
            input_textview.buffer().set_text("A\tAC GT\nBAD\nB\tTTTT\n");
            t2f_check.set_active(true);
            output_entry.set_text(&work_dir.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let derived = work_dir.join("converted_from_table.fasta");
            assert_eq!(
                output_entry.text().to_string(),
                derived.to_string_lossy().into_owned()
            );
            assert_eq!(result, ">A\nACGT\n>B\nTTTT\n");
            assert_eq!(
                std::fs::read_to_string(&derived).unwrap(),
                ">A\nACGT\n>B\nTTTT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Convert] Starting: Seq Input (Table to Fasta) -> {}",
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[Convert] Line 2: table row needs at least 2 columns (ID ... sequence), got: 'BAD'"
                ),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Convert] Finished: 2 record(s) (Table to Fasta).\n[Convert] Warning: 1 malformed table row(s) skipped.\n[Convert] Output written to: {}",
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Merge and Split: merge multiple FASTA files (including an empty
        // one), reject a missing path, then split records into files.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "Merge and Split");
            super::setup(&loaded.builder, &window, "Merge and Split")
                .expect("Merge and Split setup should find all widgets");
            let work_dir = temp_path("merge-split-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let first = work_dir.join("a.fa");
            let second = work_dir.join("b.fa");
            let empty = work_dir.join("empty.fa");
            let merged_output = work_dir.join("merged.fa");
            let missing = work_dir.join("missing.fa");
            let split_source = work_dir.join("split.fa");
            std::fs::write(&first, ">A desc\nAC GT\n>B\nTTTT\n").unwrap();
            std::fs::write(&second, ">C\nGG\n").unwrap();
            std::fs::write(&empty, "").unwrap();
            let split_text: String = (1..=5)
                .map(|index| format!(">S{index} desc\n{}\n", "ACGT".repeat((index % 3) + 1)))
                .collect();
            std::fs::write(&split_source, split_text).unwrap();

            let merge_list_textview: gtk::TextView =
                loaded.builder.object("merge_input_list_textview").unwrap();
            let merge_output_entry: gtk::Entry =
                loaded.builder.object("merge_output_entry").unwrap();
            let merge_run_button: gtk::Button = loaded.builder.object("merge_run_button").unwrap();
            let split_input_entry: gtk::Entry = loaded.builder.object("split_input_entry").unwrap();
            let split_prefix_entry: gtk::Entry =
                loaded.builder.object("split_prefix_entry").unwrap();
            let split_count_entry: gtk::Entry = loaded.builder.object("split_count_entry").unwrap();
            let split_mode_dropdown: gtk::DropDown =
                loaded.builder.object("split_mode_dropdown").unwrap();
            let split_run_button: gtk::Button = loaded.builder.object("split_run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            merge_list_textview.buffer().set_text(&format!(
                "{}\n{}\n{}\n",
                first.display(),
                second.display(),
                empty.display()
            ));
            merge_output_entry.set_text(&merged_output.to_string_lossy());
            merge_run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, ">A desc\nACGT\n>B\nTTTT\n>C\nGG\n");
            assert_eq!(
                std::fs::read_to_string(&merged_output).unwrap(),
                ">A desc\nACGT\n>B\nTTTT\n>C\nGG\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Merge] Starting: 3 file(s) -> {}",
                    merged_output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Merge] Finished: merged 3 file(s), 3 record(s).\n[Merge] Warning: 1 input file(s) contained no FASTA records.\n[Merge] Output written to: {}",
                    merged_output.display()
                )),
                "{log:?}"
            );
            assert!(merge_run_button.is_sensitive());
            assert!(split_run_button.is_sensitive());

            merge_list_textview
                .buffer()
                .set_text(&missing.to_string_lossy());
            merge_run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Merge] Error: line 1 is not a file: {}",
                    missing.display()
                )),
                "{log:?}"
            );

            split_input_entry.set_text(&split_source.to_string_lossy());
            let split_prefix = work_dir.join("piece");
            let prefix_text = split_prefix.to_string_lossy().into_owned();
            let first_piece = format!("{prefix_text}_1.fasta");
            let second_piece = format!("{prefix_text}_2.fasta");
            let third_piece = format!("{prefix_text}_3.fasta");
            split_prefix_entry.set_text(&prefix_text);
            split_count_entry.set_text("2");
            split_mode_dropdown.set_selected(0);
            result_view.buffer().set_text("");
            split_run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Split mode:"));
            assert_eq!(
                result,
                format!(
                    "Split mode: Record Per file\nInput: {}\nRecords split: 5\nFiles created: 3\n\n{first_piece}: 2 record(s)\n{second_piece}: 2 record(s)\n{third_piece}: 1 record(s)\n",
                    split_source.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&first_piece).unwrap(),
                ">S1 desc\nACGTACGT\n>S2 desc\nACGTACGTACGT\n"
            );
            assert_eq!(
                std::fs::read_to_string(&third_piece).unwrap(),
                ">S5 desc\nACGTACGTACGT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Split] Starting: {} | mode=Record Per file, value=2, prefix='{}'",
                    split_source.display(),
                    prefix_text
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Split] Finished: 5 record(s) -> 3 file(s).\n[Split] First file: {first_piece}"
                )),
                "{log:?}"
            );
            assert!(merge_run_button.is_sensitive());
            assert!(split_run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Fasta Get Representative: default capture-group pattern, longest
        // per group, unmatched warning, then invalid-pattern validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "Fasta Tools"],
                "Fasta Get Representative",
            );
            super::setup(&loaded.builder, &window, "Fasta Get Representative")
                .expect("Fasta Get Representative setup should find all widgets");
            let work_dir = temp_path("representative-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("representative.fa");
            std::fs::write(
                &input,
                ">AT1.1 desc\nAC\n>AT1.2\nACGT\n>AT2.1\nGG\n>AT1.3\nTTTTTT\n>NoMatch\nAAA\n>AT3.1\nCCCC\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let pattern_entry: gtk::Entry = loaded.builder.object("group_pattern_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            let default_pattern = r"(\w+?)\.";
            assert_eq!(pattern_entry.text().to_string(), default_pattern);
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = ">AT1.3\nTTTTTT\n>AT2.1\nGG\n>AT3.1\nCCCC\n";
            assert_eq!(result, expected);
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Representative] Starting: {} | pattern={} -> {}",
                    input.display(),
                    super::table_cast::python_repr(default_pattern),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Representative] Finished: 6 input sequence(s), 3 representative(s) written.\n[Representative] Warning: 1 sequence(s) did not match the pattern and were skipped.\n[Representative] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            pattern_entry.set_text("(");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("Error: Invalid ID Grouping Pattern '(': "),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Sequence Pattern Locate: default overlap/ignore-case options, TSV
        // output and starting log, then invalid max-pattern validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "Fasta Tools"],
                "Sequence Pattern Locate",
            );
            super::setup(&loaded.builder, &window, "Sequence Pattern Locate")
                .expect("Sequence Pattern Locate setup should find all widgets");
            let work_dir = temp_path("pattern-locate-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("matches.tsv");
            std::fs::write(&input, ">Seq1 desc\nATATAT\n>Seq2\nGGATCCGG\n>Seq3\nATAT\n").unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let pattern_entry: gtk::Entry = loaded.builder.object("pattern_entry").unwrap();
            let overlap_check: gtk::CheckButton = loaded.builder.object("overlap_check").unwrap();
            let ignore_case_check: gtk::CheckButton =
                loaded.builder.object("ignore_case_check").unwrap();
            let max_pattern_entry: gtk::Entry = loaded.builder.object("max_pattern_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(overlap_check.is_active());
            assert!(ignore_case_check.is_active());
            let expected = "Seq1\t1\t2\tAT\nSeq1\t3\t4\tAT\nSeq1\t5\t6\tAT\nSeq2\t3\t4\tAT\nSeq3\t1\t2\tAT\nSeq3\t3\t4\tAT\n";
            input_entry.set_text(&input.to_string_lossy());
            pattern_entry.set_text("AT");
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, expected);
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[PatternLocate] Starting: {} | pattern='AT', overlap=True, ignore_case=True, max_pattern=2.0 kb -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[PatternLocate] Finished: 6 match(es) in 3 sequence(s).\n[PatternLocate] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            max_pattern_entry.set_text("0");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("Error: Max Sequence Pattern(kb) must be a positive number, got '0'."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // SSRminer: file input with mined SSR rows, malformed pattern
        // validation, then pasted input with a Result-only run.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "SSRminer");
            super::setup(&loaded.builder, &window, "SSRminer")
                .expect("SSRminer setup should find all widgets");
            let work_dir = temp_path("ssr-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("ssr.txt");
            std::fs::write(&input, ">Seq1 desc\nATATATGGGGGG\n>Seq2\nAAAAA\n").unwrap();

            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let input_textview: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let pattern_entry: gtk::Entry = loaded.builder.object("ssr_pattern_entry").unwrap();
            let max_entry: gtk::Entry = loaded.builder.object("max_ssr_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(pattern_entry.text().to_string(), "1-10;2-6;3-5;4-5;5-5;6-5");
            assert_eq!(max_entry.text().to_string(), "2");
            input_entry.set_text(&input.to_string_lossy());
            pattern_entry.set_text("1-3;2-3");
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = "Seq1\t1\t6\tAT\t2\t3\nSeq1\t7\t12\tG\t1\t6\nSeq2\t1\t5\tA\t1\t5\n";
            assert_eq!(result, expected);
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[SSR] Starting: {} | pattern='1-3;2-3', max_length=2.0 kb -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[SSR] Finished: 3 SSR(s) in 2 sequence(s).\n[SSR] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            pattern_entry.set_text("x");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[SSR] Error: Malformed SSR pattern token 'x'; expected unit_length-min_repeats."
                ),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            input_notebook.set_current_page(Some(1));
            input_textview.buffer().set_text(">P\nATATAT\n");
            pattern_entry.set_text("2-3");
            output_entry.set_text("");
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, "P\t1\t6\tAT\t2\t3\n");
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[SSR] Starting: Paste Input | pattern='2-3', max_length=2.0 kb (Result only)"
                ),
                "{log:?}"
            );
            assert!(
                log.contains("[SSR] Finished: 1 SSR(s) in 1 sequence(s)."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Fasta Window Stat: file input, directory-derived prefix and three
        // ratio files, then overlap validation.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "Fasta Window Stat");
            super::setup(&loaded.builder, &window, "Fasta Window Stat")
                .expect("Fasta Window Stat setup should find all widgets");
            let work_dir = temp_path("window-stat-work");
            let output_dir = work_dir.join("out");
            std::fs::create_dir_all(&output_dir).unwrap();
            let input = work_dir.join("input.fa");
            std::fs::write(&input, ">Seq1 desc\nACGTNACGTN\n>Seq2\nACG\n>Seq3\n\n").unwrap();
            let prefix = output_dir.join("input.Window.Stat");

            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let window_size_entry: gtk::Entry = loaded.builder.object("window_size_entry").unwrap();
            let overlap_entry: gtk::Entry = loaded.builder.object("window_overlap_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(window_size_entry.text().to_string(), "10000");
            assert_eq!(overlap_entry.text().to_string(), "1000");
            input_entry.set_text(&input.to_string_lossy());
            window_size_entry.set_text("5");
            overlap_entry.set_text("2");
            output_entry.set_text(&output_dir.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("# Window size: 5"));
            let expected = "# Window size: 5, overlap: 2, step: 3; coordinates are 0-based and end-exclusive\n#SeqID\tStart\tEnd\tGCratio\tGCskew\tNratio\nSeq1\t0\t5\t0.5000\t0.0000\t0.2000\nSeq1\t3\t8\t0.5000\t0.0000\t0.2000\nSeq1\t6\t10\t0.6667\t0.0000\t0.2500\nSeq2\t0\t3\t0.6667\t0.0000\t0.0000\n";
            assert_eq!(result, expected);
            assert_eq!(
                output_entry.text().to_string(),
                prefix.to_string_lossy().into_owned()
            );
            let prefix_text = prefix.to_string_lossy().into_owned();
            assert_eq!(
                std::fs::read_to_string(format!("{prefix_text}.GCratio")).unwrap(),
                "Seq1\t0\t5\t0.5000\nSeq1\t3\t8\t0.5000\nSeq1\t6\t10\t0.6667\nSeq2\t0\t3\t0.6667\n"
            );
            assert_eq!(
                std::fs::read_to_string(format!("{prefix_text}.Nratio")).unwrap(),
                "Seq1\t0\t5\t0.2000\nSeq1\t3\t8\t0.2000\nSeq1\t6\t10\t0.2500\nSeq2\t0\t3\t0.0000\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[WindowStat] Starting: {} | window=5, overlap=2 -> prefix {prefix_text}",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[WindowStat] Finished: 4 window(s) from 3 sequence(s).\n[WindowStat] Output files:\n  {prefix_text}.GCratio\n  {prefix_text}.GCskew\n  {prefix_text}.Nratio"
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            overlap_entry.set_text("5");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("Error: Window Overlap must be smaller than Window Size."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Fasta Extract: defaults, missing-form/ID validation, then the
        // in-process mmft-backed extraction.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "Fasta Tools"],
                "Fasta Extract (Recommended)",
            );
            super::setup(&loaded.builder, &window, "Fasta Extract (Recommended)")
                .expect("Fasta Extract setup should find all widgets");
            let work_dir = temp_path("extract-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("output.fa");
            std::fs::write(&input, ">Seq1 desc\nACGT\n>Seq2\nTTTT\n>Seq3\nGGGG\n").unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_fasta_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_fasta_entry").unwrap();
            let id_textview: gtk::TextView = loaded.builder.object("id_list_textview").unwrap();
            let mode_extract: gtk::CheckButton = loaded.builder.object("mode_extract").unwrap();
            let mode_filter: gtk::CheckButton = loaded.builder.object("mode_filter").unwrap();
            let match_mode: gtk::CheckButton = loaded.builder.object("match_mode").unwrap();
            let contain_mode: gtk::CheckButton = loaded.builder.object("contain_mode").unwrap();
            let opt_full_word: gtk::CheckButton = loaded.builder.object("opt_full_word").unwrap();
            let opt_case_insensitive: gtk::CheckButton =
                loaded.builder.object("opt_case_insensitive").unwrap();
            let opt_show_dialog: gtk::CheckButton =
                loaded.builder.object("opt_show_dialog").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(read_view(&id_textview).starts_with("# One ID per line"));
            assert!(mode_extract.is_active());
            assert!(!mode_filter.is_active());
            assert!(match_mode.is_active());
            assert!(!contain_mode.is_active());
            assert!(opt_full_word.is_active());
            assert!(!opt_case_insensitive.is_active());
            assert!(!opt_show_dialog.is_active());

            run_button.emit_clicked();
            assert_eq!(
                read_view(&log_view),
                "Error: Input Fasta, Output Fasta, or ID list is missing."
            );
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            id_textview.buffer().set_text("# comment only\n");
            run_button.emit_clicked();
            assert_eq!(
                read_view(&log_view),
                "Error: No valid IDs found after parsing."
            );

            id_textview.buffer().set_text("Seq1\nSeq3\n");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Extraction completed successfully.")
                    || text.contains("Error during extraction:")
            });
            assert!(
                log.contains("Extraction completed successfully."),
                "{log:?}"
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">Seq1 desc\nACGT\n>Seq3\nGGGG\n"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF ID Prefix: GFF3 input, default output next to the input, result
        // tab content, then empty-prefix validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF ID Prefix",
            );
            super::setup(&loaded.builder, &window, "GXF ID Prefix")
                .expect("GXF ID Prefix setup should find all widgets");
            let work_dir = temp_path("gxf-id-prefix-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.prefixed.gxf");
            std::fs::write(
                &input,
                "# comment\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t150\t.\t+\t.\tID=e1;Parent=t1\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let prefix_entry: gtk::Entry = loaded.builder.object("prefix_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            prefix_entry.set_text("Sp_");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected_output = "Sp_chr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=Sp_g1;Name=Gene1\nSp_chr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=Sp_t1;Parent=Sp_g1\nSp_chr1\tsrc\texon\t150\t200\t.\t+\t.\tID=Sp_e1;Parent=Sp_t1\n";
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected_output);
            assert_eq!(
                result,
                format!(
                    "# GXF ID Prefix\nInput: {}\nOutput: {}\nFormat: GFF3\nRecords: 3\nPrefix: Sp_\nPrefixed attributes: ID, Parent\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFIDPrefix] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[GXFIDPrefix] Prefix: 'Sp_'"), "{log:?}");
            assert!(
                log.contains("[GXFIDPrefix] Finished: 3 record(s), format GFF3, keys ID, Parent."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFIDPrefix] Output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            prefix_entry.set_text("   ");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFIDPrefix] Error: the prefix is empty."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Rename: pasted map precedence, default output next to the
        // input, malformed-map error result, then missing-map validation.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Rename");
            super::setup(&loaded.builder, &window, "GXF Rename")
                .expect("GXF Rename setup should find all widgets");
            let work_dir = temp_path("gxf-rename-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.renamed.gxf");
            std::fs::write(
                &input,
                "# comment\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1;name=n1\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let map_entry: gtk::Entry = loaded.builder.object("map_file_entry").unwrap();
            let map_textview: gtk::TextView = loaded.builder.object("map_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            map_textview.buffer().set_text("g1\tG1\nt1\tT1\nn1\tN1\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "chr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=G1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=T1;Parent=G1;name=N1\n"
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Rename\nInput: {}\nOutput: {}\nFormat: GFF3\nRecords: 2\nRenamed values: 4\nMap entries: 3\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFRename] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[GXFRename] Rename map: paste"), "{log:?}");
            assert!(
                log.contains(
                    "[GXFRename] Finished: 2 record(s), 4 attribute value(s) renamed, 3 map entr(ies)."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFRename] Output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            map_textview.buffer().set_text("bad\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                "# GXF Rename\n\nError:\nInvalid rename map line (expected OldName<TAB>NewName): 'bad'\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFRename] Error: Invalid rename map line (expected OldName<TAB>NewName): 'bad'"
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            map_textview.buffer().set_text("");
            map_entry.set_text(&work_dir.join("missing.map").to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFRename] Error: rename map neither pasted nor found:"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Select: pasted IDs with GFF3 header output, ID-file fallback,
        // then missing-ID validation.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Select");
            super::setup(&loaded.builder, &window, "GXF Select")
                .expect("GXF Select setup should find all widgets");
            let work_dir = temp_path("gxf-select-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.selected.gxf");
            let ids = work_dir.join("ids.txt");
            std::fs::write(
                &input,
                "# comment\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t150\t200\t.\t+\t.\tID=e1;Parent=t1\nchr2\tsrc\tregion\t1\t10\t.\t-\t.\tName=RegionOnly\n",
            )
            .unwrap();
            std::fs::write(&ids, "t1\n").unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let id_entry: gtk::Entry = loaded.builder.object("id_list_entry").unwrap();
            let id_textview: gtk::TextView = loaded.builder.object("id_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            id_textview.buffer().set_text("g1");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "##gff-version 3\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\n"
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Select\nInput: {}\nOutput: {}\nFormat: GFF3\nID list entries: 1\nRecords kept: 2\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFSelect] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[GXFSelect] ID list: paste"), "{log:?}");
            assert!(
                log.contains("[GXFSelect] Finished: 2 record(s) kept from a 1-ID list (GFF3)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFSelect] Output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            id_textview.buffer().set_text("");
            id_entry.set_text(&ids.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "##gff-version 3\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t150\t200\t.\t+\t.\tID=e1;Parent=t1\n"
            );
            assert!(
                result.contains("ID list entries: 1\nRecords kept: 2\n"),
                "{result:?}"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[GXFSelect] ID list: {}", ids.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            id_entry.set_text(&work_dir.join("missing.ids").to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFSelect] Error: ID list neither pasted nor found:"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Region Overlap: pasted regions, hierarchy-ordered output with a
        // region marker, extend validation, then missing-region validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Region Overlap",
            );
            super::setup(&loaded.builder, &window, "GXF Region Overlap")
                .expect("GXF Region Overlap setup should find all widgets");
            let work_dir = temp_path("gxf-region-overlap-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.overlapping.gxf");
            std::fs::write(
                &input,
                "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tgene\t5000\t6000\t.\t+\t.\tID=g2\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let region_entry: gtk::Entry = loaded.builder.object("region_file_entry").unwrap();
            let region_textview: gtk::TextView = loaded.builder.object("region_textview").unwrap();
            let extend_entry: gtk::Entry = loaded.builder.object("extend_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(extend_entry.text().to_string(), "2000");
            input_entry.set_text(&input.to_string_lossy());
            extend_entry.set_text("0");
            region_textview.buffer().set_text("chr1\t+\t220\t220\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "# chr1\t+\t220\t220\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n"
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Region Overlap\nInput: {}\nOutput: {}\nInput format: GFF3\nRegions: 1 on 1 chromosome(s)\nExtend length: 0\nIgnore strand: False\nRecords written: 3\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFOverlap] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFOverlap] Regions: paste, extend 0, ignore strand: False"),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFOverlap] Finished: 3 record(s) written from 1 region(s) on 1 chromosome(s)."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFOverlap] Output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            extend_entry.set_text("-1");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFOverlap] Error: Extend Length must be a non-negative integer."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            extend_entry.set_text("abc");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFOverlap] Error: Extend Length must be a non-negative integer."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            extend_entry.set_text("0");
            region_textview.buffer().set_text("");
            region_entry.set_text(&work_dir.join("missing.regions").to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFOverlap] Error: region file not found:"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Quick Diagnosis: default short-problem table, UTR toggle,
        // result/log text, then missing-input validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Quick Diagnosis",
            );
            super::setup(&loaded.builder, &window, "GXF Quick Diagnosis")
                .expect("GXF Quick Diagnosis setup should find all widgets");
            let work_dir = temp_path("gxf-quick-diagnosis-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.diagnosis.xls");
            std::fs::write(
                &input,
                "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t1\nchr1\tsrc\tCDS\t1\t100\t.\t+\t0\tParent=t1\nchr1\tsrc\tfive_prime_utr\t1\t25\t.\t+\t.\tParent=t1\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_table_entry").unwrap();
            let check_utr_check: gtk::CheckButton =
                loaded.builder.object("check_utr_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "#Found totally 1 transcripts with potential annotation issues.\nt1\tCDS;\n"
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Quick Diagnosis\nInput: {}\nOutput: {}\nInput format: GFF3\nCheck UTR fractions: False\nTranscripts with issues: 1\nTotal issues: 1\n\nNote: CDS phase and length/UTR checks are included; the optional CPC2 coding-potential check is not available.\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFDiagnosis] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFDiagnosis] Check UTR fractions: False"),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFDiagnosis] Finished: 1 transcript(s) with 1 issue(s)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFDiagnosis] Output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            check_utr_check.set_active(true);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "#Found totally 1 transcripts with potential annotation issues.\nt1\t5'UTR;CDS;\n"
            );
            assert!(
                result.contains(
                    "Check UTR fractions: True\nTranscripts with issues: 1\nTotal issues: 2\n"
                ),
                "{result:?}"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFDiagnosis] Check UTR fractions: True"),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFDiagnosis] Finished: 1 transcript(s) with 2 issue(s)."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFDiagnosis] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF mRNA Feature Re-calc: derived-mRNA output, skipped-record
        // warning, result/log text, then missing-input validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF mRNA Feature Re-calc",
            );
            super::setup(&loaded.builder, &window, "GXF mRNA Feature Re-calc")
                .expect("GXF mRNA Feature Re-calc setup should find all widgets");
            let work_dir = temp_path("gxf-mrna-recalc-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.recalled.gff3");
            std::fs::write(
                &input,
                "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tName=noID\nchr1\tsrc\texon\t20\t30\t.\t+\t.\tID=e1;Name=E1\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "##gff-version 3\nchr1\tsrc\tgene\t1\t100\t.\t+\t.\tName=noID\nchr1\tsrc\texon\t20\t30\t.\t+\t.\tID=e1;Name=E1;Parent=e1-mRNA\nchr1\tRecall\tmRNA\t20\t30\t.\t+\t.\tID=e1-mRNA;Name=E1\n"
            );
            assert_eq!(
                result,
                format!(
                    "# GXF mRNA Feature Re-calc\nInput: {}\nOutput: {}\nInput format: GFF3\nRecords written: 3\nmRNA features derived: 1\nmRNA features appended: 1\nRecords without ID: 1\nOutput format: GFF3\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFRecall] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFRecall] Adding an mRNA feature for every exon-like group that has none."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFRecall] Finished: 1 mRNA feature(s) derived, 1 appended, 3 record(s) written."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFRecall] Output: {}", output.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFRecall] Warning: 1 record(s) without an ID were left unchanged."),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFRecall] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Phase Check: corrected/problematic output, report/summary files,
        // result and log text, then output-directory validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Phase Check",
            );
            super::setup(&loaded.builder, &window, "GXF Phase Check")
                .expect("GXF Phase Check setup should find all widgets");
            let work_dir = temp_path("gxf-phase-check-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let corrected = work_dir.join("input_corrected.gff3");
            let problems = work_dir.join("input_problems.gff3");
            let report = work_dir.join("input_report.txt");
            let summary = work_dir.join("input_problematic_summary.txt");
            std::fs::write(
                &input,
                "chr1\tsrc\tgene\t1\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t1\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tCDS\t1\t98\t.\t+\t0\tID=d1;Parent=t1\nchr1\tsrc\tmRNA\t400\t700\t.\t+\t.\tID=t2;Parent=g1\nchr1\tsrc\texon\t400\t700\t.\t+\t.\tID=e2;Parent=t2\nchr1\tsrc\tCDS\t400\t498\t.\t+\t0\tID=c2;Parent=t2\nchr1\tsrc\tCDS\t499\t597\t.\t+\t1\tID=c3;Parent=t2\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_dir_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&corrected).unwrap(),
                "chr1\tsrc\tgene\t1\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t400\t700\t.\t+\t.\tID=t2;Parent=g1\nchr1\tsrc\texon\t400\t700\t.\t+\t.\tID=e2;Parent=t2\nchr1\tsrc\tCDS\t400\t498\t.\t+\t0\tID=c2;Parent=t2\nchr1\tsrc\tCDS\t499\t597\t.\t+\t0\tID=c3;Parent=t2\n"
            );
            assert_eq!(
                std::fs::read_to_string(&problems).unwrap(),
                "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t1\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tCDS\t1\t98\t.\t+\t0\tID=d1;Parent=t1\n"
            );
            assert_eq!(
                std::fs::read_to_string(&summary).unwrap(),
                "# Problematic Transcript IDs\n# One transcript ID per line\n# Format: TranscriptID\\tProblemDescription\n\nt1\tTotal CDS length (98) is not divisible by 3\n"
            );
            let report_text = std::fs::read_to_string(&report).unwrap();
            assert!(
                report_text.contains("Total Transcripts Processed: 2\nValid Transcripts: 1 (50.00%)\nProblematic Transcripts: 1 (50.00%)\n"),
                "{report_text:?}"
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Phase Check\nInput: {}\nOutput directory: {}\nInput format: GFF3\nTranscripts: 2\nValid: 1\nCorrected: 1\nProblematic: 1\nRecords written to _corrected: 5\nRecords written to _problems: 3\n\nFiles:\n  {}\n  {}\n  {}\n  {}\n",
                    input.display(),
                    work_dir.display(),
                    corrected.display(),
                    problems.display(),
                    report.display(),
                    summary.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFPhase] Starting: {} -> {}",
                    input.display(),
                    work_dir.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFPhase] Corrected CDS phases go to <input>_corrected.gff3; problematic transcripts to <input>_problems.gff3."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFPhase] Finished: 2 transcript(s), 1 valid, 1 problematic, 1 corrected."
                ),
                "{log:?}"
            );
            for path in [&corrected, &problems, &report, &summary] {
                assert!(
                    log.contains(&format!("[GXFPhase] Output: {}", path.display())),
                    "{log:?}"
                );
            }
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            output_entry.set_text(&work_dir.join("missing").to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFPhase] Error: output directory not found:"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            output_entry.set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFPhase] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Fix: full pipeline with phase corrections, dangling output,
        // live stage logs and result-table paths.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Fix");
            super::setup(&loaded.builder, &window, "GXF Fix")
                .expect("GXF Fix setup should find all widgets");
            let work_dir = temp_path("gxf-fix-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.fixed.gff3");
            let corrected = work_dir.join("input.fixed_phase_corrected.gff3");
            let problematic = work_dir.join("input.fixed_phase_problematic.gff3");
            let dangling = work_dir.join("input.fixed.dangling.gff3");
            std::fs::write(
                &input,
                include_str!("../../tests/fixtures/gxf_fix/full.in.gff3"),
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let fix_prefix_check: gtk::CheckButton =
                loaded.builder.object("fix_prefix_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(fix_prefix_check.is_active());
            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                include_str!("../../tests/fixtures/gxf_fix/full.fixed.gff3")
            );
            assert_eq!(
                std::fs::read_to_string(&corrected).unwrap(),
                include_str!("../../tests/fixtures/gxf_fix/full.fixed_phase_corrected.gff3")
            );
            assert_eq!(std::fs::read_to_string(&problematic).unwrap(), "");
            assert_eq!(
                std::fs::read_to_string(&dangling).unwrap(),
                include_str!("../../tests/fixtures/gxf_fix/full.fixed.dangling.gff3")
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Fix\nInput: {}\nOutput (GFF3): {}\nRecords: 6\nRemove repeated ID prefix: True\nDangling mRNAs: 1\nDangling output: {}\nPhase-corrected records: 6\nPhase-problematic records: 0\n\nExtra files:\n  {}\n  {}\n  {}\n",
                    input.display(),
                    output.display(),
                    dangling.display(),
                    corrected.display(),
                    problematic.display(),
                    dangling.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFFix] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFFix] Remove repeated ID prefix: True"),
                "{log:?}"
            );
            assert!(
                log.contains("Check Circulized or Duplicated ID-Parent..."),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "Found 1 dangling mRNA features. Separated to: input.fixed.dangling.gff3"
                ),
                "{log:?}"
            );
            assert!(log.contains("Sorting GFF3 File..."), "{log:?}");
            assert!(
                log.contains("[GXFFix] Finished: 6 record(s) written."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFFix] Output: {}", output.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[GXFFix] Dangling mRNAs (1): {}",
                    dangling.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[GXFFix] Phase extras: {}, {}",
                    corrected.display(),
                    problematic.display()
                )),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFFix] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Stat: default output, Fix stage logs, result table and
        // missing-input validation.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Stat");
            super::setup(&loaded.builder, &window, "GXF Stat")
                .expect("GXF Stat setup should find all widgets");
            let work_dir = temp_path("gxf-stat-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let output = work_dir.join("input.stat.xls");
            std::fs::write(
                &input,
                include_str!("../../tests/fixtures/gxf_fix/stat_single.in.gff3"),
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_table_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                include_str!("../../tests/fixtures/gxf_fix/stat_single.out.xls")
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Stat\nInput: {}\nOutput: {}\nChromosomes: 2\nGenes: 2\nmRNAs: 2\nTable rows: 2\n",
                    input.display(),
                    output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFStat] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFStat] Running GXF Fix first..."),
                "{log:?}"
            );
            assert!(
                log.contains("Check Circulized or Duplicated ID-Parent..."),
                "{log:?}"
            );
            assert!(log.contains("Sorting GFF3 File..."), "{log:?}");
            assert!(
                log.contains("[GXFStat] Finished: 2 gene(s), 2 mRNA(s) on 2 chromosome(s)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFStat] Output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFStat] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Cat: default merged output and conflict prefix, duplicate IDs,
        // conflict diversion, live logs and pre-run validation.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Cat");
            super::setup(&loaded.builder, &window, "GXF Cat")
                .expect("GXF Cat setup should find all widgets");
            let work_dir = temp_path("gxf-cat-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input_0 = work_dir.join("conflict_0.gff3");
            let input_1 = work_dir.join("conflict_1.gff3");
            std::fs::write(
                &input_0,
                include_str!("../../tests/fixtures/gxf_cat/conflict_0.in.gff3"),
            )
            .unwrap();
            std::fs::write(
                &input_1,
                include_str!("../../tests/fixtures/gxf_cat/conflict_1.in.gff3"),
            )
            .unwrap();
            let output = work_dir.join("conflict_0.merged.gff3");
            let conflict_prefix = work_dir.join("conflict_0.merged.conflict");
            let conflict_file = work_dir.join("conflict_0.merged.conflict.chr1.300.400");

            let input_view: gtk::TextView = loaded.builder.object("input_list_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let conflict_entry: gtk::Entry =
                loaded.builder.object("conflict_prefix_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_view.buffer().set_text(&format!(
                "{}\n{}\n",
                input_0.display(),
                input_1.display()
            ));
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                include_str!("../../tests/fixtures/gxf_cat/conflict.merged.gff3")
            );
            assert_eq!(
                std::fs::read_to_string(&conflict_file).unwrap(),
                include_str!("../../tests/fixtures/gxf_cat/conflict.conflict.chr1.300.400")
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Cat\nInput files: 2\nMerged output: {}\nMerged records: 2\nConflict files: 1\nConflict records: 6\n\nConflict region files:\n  {}\n",
                    output.display(),
                    conflict_file.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFCat] Starting: 2 file(s) -> {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[GXFCat] Conflict prefix: {}",
                    conflict_prefix.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFCat] Check and fix conflict_0.gff3"),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFCat] Check and fix conflict_1.gff3"),
                "{log:?}"
            );
            assert!(log.contains("[GXFCat] Merged 2 file(s)."), "{log:?}");
            assert!(
                log.contains("[GXFCat] 1 conflict region file(s) written."),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFCat] Finished: 2 merged record(s), 1 conflict file(s) with 6 record(s)."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GXFCat] Merged output: {}", output.display())),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert_eq!(conflict_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_view.buffer().set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFCat] Error: add at least one input GXF file."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let missing = work_dir.join("missing.gff3");
            input_view.buffer().set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFCat] Error: input file(s) not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Split: default prefix, multiple rolled-over files (including an
        // empty trailing file), live logs, result paths and missing input.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Split");
            super::setup(&loaded.builder, &window, "GXF Split")
                .expect("GXF Split setup should find all widgets");
            let work_dir = temp_path("gxf-split-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            std::fs::write(
                &input,
                include_str!("../../tests/fixtures/gxf_split/gff.in.gff3"),
            )
            .unwrap();
            let prefix = work_dir.join("input.split");
            let files: Vec<PathBuf> = (1..=3)
                .map(|index| work_dir.join(format!("input.split.split.{index}.gxf")))
                .collect();

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_prefix_entry").unwrap();
            let num_spin: gtk::SpinButton = loaded.builder.object("num_files_spin").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            num_spin.set_value(2.0);
            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&files[0]).unwrap(),
                include_str!("../../tests/fixtures/gxf_split/gff.split.1.gxf")
            );
            assert_eq!(
                std::fs::read_to_string(&files[1]).unwrap(),
                include_str!("../../tests/fixtures/gxf_split/gff.split.2.gxf")
            );
            assert_eq!(
                std::fs::read_to_string(&files[2]).unwrap(),
                include_str!("../../tests/fixtures/gxf_split/gff.split.3.gxf")
            );
            assert_eq!(
                result,
                format!(
                    "# GXF Split\nInput: {}\nGenes: 3\nGenes per file: 1\nRecords: 13\n\nOutput files:\n  {}\n  {}\n  {}\n",
                    input.display(),
                    files[0].display(),
                    files[1].display(),
                    files[2].display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFSplit] Starting: {} -> {}.split.*.gxf (2 file(s))",
                    input.display(),
                    prefix.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFSplit] Running GXF Fix first..."),
                "{log:?}"
            );
            assert!(log.contains("[GXFSplit] Total genes: 3"), "{log:?}");
            assert!(log.contains("[GXFSplit] Genes per file: 1"), "{log:?}");
            assert!(log.contains("[GXFSplit] Wrote 3 file(s)."), "{log:?}");
            assert!(
                log.contains("[GXFSplit] Finished: 3 gene(s), 13 record(s), 3 file(s)."),
                "{log:?}"
            );
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFSplit] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let missing = work_dir.join("missing.gff3");
            input_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFSplit] Error: input GXF file not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Patch: identical inputs, default output path, extra output files,
        // worker/UI logs, result text and reference/patch pre-run validation.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "GFF3/GTF Manipulate"], "GXF Patch");
            super::setup(&loaded.builder, &window, "GXF Patch")
                .expect("GXF Patch setup should find all widgets");
            let work_dir = temp_path("gxf-patch-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let ref_path = work_dir.join("ref.gff3");
            let patch_path = work_dir.join("patch.gff3");
            let content = include_str!("../../tests/fixtures/gxf_patch/same.ref.in.gff3");
            std::fs::write(&ref_path, content).unwrap();
            std::fs::write(&patch_path, content).unwrap();
            let output = work_dir.join("ref.patched.gff3");
            let deleted = work_dir.join("ref.patched.gff3.region.deleted.gff3");
            let conflict_patch = work_dir.join("ref.patched.gff3.region.conflict.patch.gff3");
            let conflict_id = work_dir.join("ref.patched.gff3.region.conflict.ID.gff3");

            let ref_entry: gtk::Entry = loaded.builder.object("ref_gxf_entry").unwrap();
            let patch_entry: gtk::Entry = loaded.builder.object("patch_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            ref_entry.set_text(&ref_path.to_string_lossy());
            patch_entry.set_text(&patch_path.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                include_str!("../../tests/fixtures/gxf_patch/same.out.gff3")
            );
            assert_eq!(std::fs::read_to_string(&deleted).unwrap(), "");
            assert_eq!(std::fs::read_to_string(&conflict_patch).unwrap(), "");
            assert_eq!(std::fs::read_to_string(&conflict_id).unwrap(), "");
            assert_eq!(
                result,
                format!(
                    "# GXF Patch\nReference: {}\nPatch: {}\nOutput: {}\nRecords: 3\nDeleted records: 0\nConflict patch lines: 0\nConflict-ID records: 0\n\nExtra files:\n  {}\n  {}\n  {}\n",
                    ref_path.display(),
                    patch_path.display(),
                    output.display(),
                    deleted.display(),
                    conflict_patch.display(),
                    conflict_id.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFPatch] Starting: {} + {} -> {}",
                    ref_path.display(),
                    patch_path.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFPatch] Running GXF Fix on both inputs..."),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFPatch] Finished: 3 record(s) written."),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFPatch] Finished: 3 record(s), 0 deleted, 0 conflict-ID record(s)."
                ),
                "{log:?}"
            );
            for path in [&deleted, &conflict_patch, &conflict_id] {
                assert!(
                    log.contains(&format!("[GXFPatch] Output: {}", path.display())),
                    "{log:?}"
                );
            }
            assert_eq!(output_entry.text().to_string(), "");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            ref_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFPatch] Error: reference GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let missing = work_dir.join("missing.gff3");
            ref_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFPatch] Error: reference GXF file not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            ref_entry.set_text(&ref_path.to_string_lossy());
            patch_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFPatch] Error: patch GXF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            patch_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFPatch] Error: patch GXF file not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Genome Match Test: file inputs, auto-swapped fields, paste
        // inputs, detection failure and missing/empty input validation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Genome Match Test",
            );
            super::setup(&loaded.builder, &window, "GXF Genome Match Test")
                .expect("GXF Genome Match Test setup should find all widgets");
            let work_dir = temp_path("gxf-genome-match-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let gxf_path = work_dir.join("input.gxf");
            let genome_path = work_dir.join("input.fa");
            let gxf_text = include_str!("../../tests/fixtures/gxf_genome_match/match.gxf.txt");
            let genome_text =
                include_str!("../../tests/fixtures/gxf_genome_match/match.genome.txt");
            std::fs::write(&gxf_path, gxf_text).unwrap();
            std::fs::write(&genome_path, genome_text).unwrap();
            let base_report =
                include_str!("../../tests/fixtures/gxf_genome_match/match.report.txt");
            let summary =
                include_str!("../../tests/fixtures/gxf_genome_match/match.summary.txt").trim_end();

            let gxf_notebook: gtk::Notebook = loaded.builder.object("gxf_notebook").unwrap();
            let gxf_entry: gtk::Entry = loaded.builder.object("gxf_entry").unwrap();
            let gxf_textview: gtk::TextView = loaded.builder.object("gxf_textview").unwrap();
            let genome_notebook: gtk::Notebook = loaded.builder.object("genome_notebook").unwrap();
            let genome_entry: gtk::Entry = loaded.builder.object("genome_entry").unwrap();
            let genome_textview: gtk::TextView = loaded.builder.object("genome_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            gxf_notebook.set_current_page(Some(0));
            genome_notebook.set_current_page(Some(0));
            gxf_entry.set_text(&gxf_path.to_string_lossy());
            genome_entry.set_text(&genome_path.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = base_report
                .replace(
                    "GXF input: pasted text (field 1)",
                    &format!("GXF input: file: {} (field 1)", gxf_path.display()),
                )
                .replace(
                    "Genome input: pasted text (field 2)",
                    &format!("Genome input: file: {} (field 2)", genome_path.display()),
                );
            assert_eq!(result, expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFMatch] Starting: GXF=file: {} (field 1), genome=file: {} (field 2)",
                    gxf_path.display(),
                    genome_path.display()
                )),
                "{log:?}"
            );
            assert!(log.contains(summary), "{log:?}");
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            gxf_entry.set_text(&genome_path.to_string_lossy());
            genome_entry.set_text(&gxf_path.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = base_report
                .replace(
                    "GXF input: pasted text (field 1)",
                    &format!("GXF input: file: {} (field 2)", gxf_path.display()),
                )
                .replace(
                    "Genome input: pasted text (field 2)",
                    &format!("Genome input: file: {} (field 1)", genome_path.display()),
                );
            assert_eq!(result, expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFMatch] Starting: GXF=file: {} (field 2), genome=file: {} (field 1) [field order auto-detected/swapped]",
                    gxf_path.display(),
                    genome_path.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            gxf_notebook.set_current_page(Some(1));
            genome_notebook.set_current_page(Some(1));
            gxf_textview.buffer().set_text(gxf_text);
            genome_textview.buffer().set_text(genome_text);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, base_report);
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFMatch] Starting: GXF=pasted text (field 1), genome=pasted text (field 2)"
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            gxf_notebook.set_current_page(Some(0));
            genome_notebook.set_current_page(Some(0));
            gxf_entry.set_text(&gxf_path.to_string_lossy());
            genome_entry.set_text(&gxf_path.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFMatch] Error: could not detect one GXF and one genome FASTA input (field 1=gxf, field 2=gxf)."
                ),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            gxf_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFMatch] Error: GXF input file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            gxf_notebook.set_current_page(Some(1));
            gxf_textview.buffer().set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFMatch] Error: GXF input Paste Input is empty."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Gene Position & Info. Extract: default target, fallback/warning
        // logs, directory-derived output files, no-target note and output
        // validation errors.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Gene Position & Info. Extract",
            );
            super::setup(
                &loaded.builder,
                &window,
                "GXF Gene Position & Info. Extract",
            )
            .expect("GXF Gene Position setup should find all widgets");
            let work_dir = temp_path("gxf-gene-pos-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            std::fs::write(
                &input,
                include_str!("../../tests/fixtures/gxf_gene_pos/gff.in.gff3"),
            )
            .unwrap();
            let gff_preview = include_str!("../../tests/fixtures/gxf_gene_pos/gff.preview.txt");
            let nomatch_preview =
                include_str!("../../tests/fixtures/gxf_gene_pos/nomatch.preview.txt");

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let gene_entry: gtk::Entry = loaded.builder.object("output_gene_pos_entry").unwrap();
            let chr_entry: gtk::Entry = loaded.builder.object("output_chr_len_entry").unwrap();
            let target_entry: gtk::Entry = loaded.builder.object("target_feature_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(target_entry.text().to_string(), "cds");
            input_entry.set_text(&input.to_string_lossy());
            gene_entry.set_text("");
            chr_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, gff_preview);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFGenePos] Starting: input={}, target_feature='cds', genePos=(Result), chrLen=(none)",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFGenePos] Finished: 4 gene-position row(s) (3 mRNA/transcript, 1 target-feature parent fallback), 2 chromosome row(s); target-feature matches=5."
                ),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFGenePos] Fixed CDS to Parent Info. Automately."),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFGenePos] Warning: 1 target feature record(s) had no Parent attribute and were skipped."
                ),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFGenePos] Warning: 1 mRNA/transcript record(s) had no ID attribute and were skipped."
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            let derived_gene = work_dir.join("input.genePos.txt");
            let derived_chr = work_dir.join("input.chrLenInfo.txt");
            gene_entry.set_text(&work_dir.to_string_lossy());
            chr_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, gff_preview);
            assert_eq!(
                gene_entry.text().to_string(),
                derived_gene.to_string_lossy()
            );
            assert_eq!(chr_entry.text().to_string(), derived_chr.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&derived_gene).unwrap(),
                include_str!("../../tests/fixtures/gxf_gene_pos/gff.genePos.txt")
            );
            assert_eq!(
                std::fs::read_to_string(&derived_chr).unwrap(),
                include_str!("../../tests/fixtures/gxf_gene_pos/gff.chrLenInfo.txt")
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFGenePos] Gene Position written to: {}",
                    derived_gene.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[GXFGenePos] Chr Length Info written to: {}",
                    derived_chr.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            gene_entry.set_text("");
            chr_entry.set_text("");
            target_entry.set_text("no_such_feature");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, nomatch_preview);
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFGenePos] Note: no feature matched Target Feature; only mRNA/transcript rows were produced."
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFGenePos] Error: Input GFF3/GTF file not found: (not set)"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            input_entry.set_text(&input.to_string_lossy());
            target_entry.set_text("[");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFGenePos] Error: invalid Target Feature regex '[':"),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            target_entry.set_text("cds");
            let missing_dir = work_dir.join("missing");
            gene_entry.set_text(&missing_dir.join("out.txt").to_string_lossy());
            chr_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFGenePos] Error: Gene Position output directory does not exist: {}",
                    missing_dir.display()
                )),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            gene_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFGenePos] Error: Gene Position output must not overwrite the input file."
                ),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let same_output = work_dir.join("same.txt");
            gene_entry.set_text(&same_output.to_string_lossy());
            chr_entry.set_text(&same_output.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFGenePos] Error: Gene Position and Chr Length outputs must be different files."
                ),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Sequences Extract: Initialize populates the feature dropdowns,
        // output-directory derivation, count filters, retain-only and numeric
        // validation, missing-genome/output errors and annotation invalidation.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Sequences Extract",
            );
            super::setup(&loaded.builder, &window, "GXF Sequences Extract")
                .expect("GXF Sequences Extract setup should find all widgets");
            let work_dir = temp_path("gxf-sequences-extract-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.gff3");
            let genome = work_dir.join("genome.fa");
            std::fs::write(
                &input,
                include_str!("../../tests/fixtures/gxf_sequences_extract/input.gff3"),
            )
            .unwrap();
            std::fs::write(
                &genome,
                include_str!("../../tests/fixtures/gxf_sequences_extract/genome.fa"),
            )
            .unwrap();
            let basic_result =
                include_str!("../../tests/fixtures/gxf_sequences_extract/basic.result.txt");
            let basic_fasta =
                include_str!("../../tests/fixtures/gxf_sequences_extract/basic.fasta");
            let filters_result =
                include_str!("../../tests/fixtures/gxf_sequences_extract/filters.result.txt");
            let filters_fasta =
                include_str!("../../tests/fixtures/gxf_sequences_extract/filters.fasta");

            let gff_entry: gtk::Entry = loaded.builder.object("input_gff_entry").unwrap();
            let genome_entry: gtk::Entry = loaded.builder.object("input_genome_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let initialize_button: gtk::Button =
                loaded.builder.object("initialize_button").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let tag_dropdown: gtk::DropDown =
                loaded.builder.object("feature_tag_dropdown").unwrap();
            let id_dropdown: gtk::DropDown = loaded.builder.object("feature_id_dropdown").unwrap();
            let max_entry: gtk::Entry = loaded.builder.object("max_counts_entry").unwrap();
            let min_entry: gtk::Entry = loaded.builder.object("min_counts_entry").unwrap();
            let upstream_entry: gtk::Entry = loaded.builder.object("upstream_entry").unwrap();
            let downstream_entry: gtk::Entry = loaded.builder.object("downstream_entry").unwrap();
            let retain_attrs: gtk::CheckButton =
                loaded.builder.object("retain_attrs_check").unwrap();
            let retain_only: gtk::CheckButton = loaded.builder.object("retain_only_check").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            gff_entry.set_text(&input.to_string_lossy());
            genome_entry.set_text(&genome.to_string_lossy());
            output_entry.set_text(&work_dir.to_string_lossy());
            initialize_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFExtract] Initialization finished (GFF3, 10 record(s)). Feature tags: CDS",
                )
            });
            assert!(
                log.contains("[GXFExtract] Initializing annotation: "),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GXFExtract] Initialization finished (GFF3, 10 record(s)). Feature tags: CDS"
                ),
                "{log:?}"
            );
            let tag_model = tag_dropdown.model().unwrap();
            let tag_list = tag_model.downcast::<gtk::StringList>().unwrap();
            assert_eq!(
                tag_list.string(tag_dropdown.selected()).unwrap().as_str(),
                "CDS"
            );
            let id_model = id_dropdown.model().unwrap();
            let id_list = id_model.downcast::<gtk::StringList>().unwrap();
            assert_eq!(
                id_list.string(id_dropdown.selected()).unwrap().as_str(),
                "ID"
            );
            id_dropdown.set_selected(1);
            assert_eq!(
                id_list.string(id_dropdown.selected()).unwrap().as_str(),
                "Parent"
            );
            assert!(tag_dropdown.is_sensitive());
            assert!(id_dropdown.is_sensitive());
            assert!(run_button.is_sensitive());

            upstream_entry.set_text("3");
            downstream_entry.set_text("4");
            retain_attrs.set_active(true);
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GXFExtract] Finished: 3 sequence(s) extracted from 5 group(s)")
            });
            assert!(
                log.contains("[GXFExtract] Starting: feature=CDS, id=Parent, genome="),
                "{log:?}"
            );
            assert!(
                log.contains("retain_attrs=True, retain_only=False"),
                "{log:?}"
            );
            let derived = work_dir.join("input_CDS.fasta");
            assert_eq!(output_entry.text().as_str(), derived.to_string_lossy());
            assert_eq!(std::fs::read_to_string(&derived).unwrap(), basic_fasta);
            assert_eq!(read_view(&result_view), basic_result);
            assert!(run_button.is_sensitive());

            max_entry.set_text("2");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFExtract] Finished: 2 sequence(s) extracted from 5 group(s); 1 group(s) filtered",
                )
            });
            assert!(
                log.contains("1 group(s) filtered by feature counts"),
                "{log:?}"
            );
            assert_eq!(std::fs::read_to_string(&derived).unwrap(), filters_fasta);
            assert_eq!(read_view(&result_view), filters_result);

            max_entry.set_text("-1");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFExtract] Error: Max Feature Counts must be a non-negative integer, got '-1'."
                ),
                "{log:?}"
            );
            max_entry.set_text("");
            min_entry.set_text("abc");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFExtract] Error: Min Feature Counts must be a non-negative integer, got 'abc'."
                ),
                "{log:?}"
            );
            min_entry.set_text("");
            upstream_entry.set_text("x");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFExtract] Error: Up Stream Bases must be a non-negative integer, got 'x'."
                ),
                "{log:?}"
            );
            upstream_entry.set_text("0");
            downstream_entry.set_text("-2");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFExtract] Error: Down Stream Bases must be a non-negative integer, got '-2'."
                ),
                "{log:?}"
            );
            downstream_entry.set_text("0");
            retain_only.set_active(true);
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[GXFExtract] Error: Retain Only requires Up Stream Bases or Down Stream Bases to be greater than 0."
                ),
                "{log:?}"
            );
            retain_only.set_active(false);
            upstream_entry.set_text("3");
            downstream_entry.set_text("4");

            genome_entry.set_text(&work_dir.join("missing.fa").to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFExtract] Error: Genome FASTA file not found: {}",
                    work_dir.join("missing.fa").display()
                )),
                "{log:?}"
            );
            genome_entry.set_text(&genome.to_string_lossy());

            output_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFExtract] Error: Output file must not overwrite an input file."),
                "{log:?}"
            );
            let missing_output = work_dir.join("missing").join("out.fasta");
            output_entry.set_text(&missing_output.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFExtract] Error: Output directory does not exist: {}",
                    work_dir.join("missing").display()
                )),
                "{log:?}"
            );
            output_entry.set_text(&work_dir.to_string_lossy());

            gff_entry.set_text("");
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFExtract] Input annotation changed; click Initialize again."),
                "{log:?}"
            );
            assert!(!run_button.is_sensitive());
            assert_eq!(read_view(&result_view), filters_result);
            gff_entry.set_text(&input.to_string_lossy());
            assert!(!run_button.is_sensitive());
            initialize_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.matches("[GXFExtract] Initialization finished").count() >= 2
            });
            assert!(run_button.is_sensitive(), "{log:?}");
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Re-build from Sequences: LOSAT-backed reconstruction with
        // validation, inline results, explicit output files and
        // directory-derived output names.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Re-build from Sequences",
            );
            super::setup(&loaded.builder, &window, "GXF Re-build from Sequences")
                .expect("GXF Re-build setup should find all widgets");
            let work_dir = temp_path("gxf-rebuild-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let mrna = work_dir.join("mrna.fa");
            let genome = work_dir.join("genome.fa");
            std::fs::write(
                &mrna,
                include_str!("../../tests/fixtures/gxf_rebuild/mrna.fa"),
            )
            .unwrap();
            std::fs::write(
                &genome,
                include_str!("../../tests/fixtures/gxf_rebuild/genome.fa"),
            )
            .unwrap();
            let gff3_fixture = include_str!("../../tests/fixtures/gxf_rebuild/result.gff3");
            let nogood_fixture =
                include_str!("../../tests/fixtures/gxf_rebuild/result.noGoodIDs.txt");
            let inline_fixture = include_str!("../../tests/fixtures/gxf_rebuild/result.inline.txt");
            let files_fixture = include_str!("../../tests/fixtures/gxf_rebuild/result.files.txt");

            let mrna_entry: gtk::Entry = loaded.builder.object("mrna_entry").unwrap();
            let dna_entry: gtk::Entry = loaded.builder.object("dna_entry").unwrap();
            let gff3_entry: gtk::Entry = loaded.builder.object("output_gff3_entry").unwrap();
            let nogood_entry: gtk::Entry = loaded.builder.object("output_nogood_entry").unwrap();
            let search_entry: gtk::Entry = loaded.builder.object("search_range_entry").unwrap();
            let max_hits_entry: gtk::Entry = loaded.builder.object("max_pre_hits_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            mrna_entry.set_text("");
            dna_entry.set_text(&genome.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFReBuild] Error: mRNA FASTA file not found: (not set)"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            mrna_entry.set_text(&mrna.to_string_lossy());
            dna_entry.set_text(&work_dir.join("missing.fa").to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFReBuild] Error: DNA FASTA file not found: {}",
                    work_dir.join("missing.fa").display()
                )),
                "{log:?}"
            );
            dna_entry.set_text(&genome.to_string_lossy());

            search_entry.set_text("0");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFReBuild] Error: Search Range must be a positive integer."),
                "{log:?}"
            );
            search_entry.set_text("20000");
            max_hits_entry.set_text("0");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFReBuild] Error: Max Pre Hits must be a positive integer."),
                "{log:?}"
            );
            max_hits_entry.set_text("500");
            assert!(run_button.is_sensitive());

            gff3_entry.set_text("");
            nogood_entry.set_text("");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFReBuild] Finished: 4 reconstructed, 5 not good, 10 exon record(s).",
                )
            });
            assert!(
                log.contains("[GXFReBuild] Building BLAST database for the genome FASTA..."),
                "{log:?}"
            );
            assert!(
                log.contains("[GXFReBuild] Running blastn (max pre-hits 500, 2 thread(s))..."),
                "{log:?}"
            );
            assert!(log.contains("[GXFReBuild] Reconstructing gene structures..."));
            for event in
                include_str!("../../tests/fixtures/gxf_rebuild/expected_events.txt").lines()
            {
                assert!(log.contains(event), "missing {event:?} in {log:?}");
            }
            let expected_inline = inline_fixture
                .replace(
                    "mRNA input: mrna.fa",
                    &format!("mRNA input: {}", mrna.display()),
                )
                .replace(
                    "Genome input: genome.fa",
                    &format!("Genome input: {}", genome.display()),
                );
            assert_eq!(read_view(&result_view), expected_inline);
            assert!(run_button.is_sensitive());

            let gff3_output = work_dir.join("out.gff3");
            let nogood_output = work_dir.join("out.noGoodIDs.txt");
            gff3_entry.set_text(&gff3_output.to_string_lossy());
            nogood_entry.set_text(&nogood_output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFReBuild] GFF3 written to: {}",
                    gff3_output.display()
                ))
            });
            assert!(log.contains(&format!(
                "[GXFReBuild] Not good IDs written to: {}",
                nogood_output.display()
            )));
            assert_eq!(std::fs::read_to_string(&gff3_output).unwrap(), gff3_fixture);
            assert_eq!(
                std::fs::read_to_string(&nogood_output).unwrap(),
                nogood_fixture
            );
            let expected_files = files_fixture
                .replace(
                    "mRNA input: mrna.fa",
                    &format!("mRNA input: {}", mrna.display()),
                )
                .replace(
                    "Genome input: genome.fa",
                    &format!("Genome input: {}", genome.display()),
                )
                .replace(
                    "GFF3 output: out.gff3",
                    &format!("GFF3 output: {}", gff3_output.display()),
                )
                .replace(
                    "Not good ID output: out.noGoodIDs.txt",
                    &format!("Not good ID output: {}", nogood_output.display()),
                );
            assert_eq!(read_view(&result_view), expected_files);
            assert!(run_button.is_sensitive());

            gff3_entry.set_text(&work_dir.to_string_lossy());
            nogood_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let derived_gff3 = work_dir.join("mrna.rebuilt.gff3");
            let derived_nogood = work_dir.join("mrna.noGoodIDs.txt");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFReBuild] GFF3 written to: {}",
                    derived_gff3.display()
                ))
            });
            assert!(log.contains(&format!(
                "[GXFReBuild] Not good IDs written to: {}",
                derived_nogood.display()
            )));
            assert_eq!(
                std::fs::read_to_string(&derived_gff3).unwrap(),
                gff3_fixture
            );
            assert_eq!(
                std::fs::read_to_string(&derived_nogood).unwrap(),
                nogood_fixture
            );
            let expected_derived = files_fixture
                .replace(
                    "mRNA input: mrna.fa",
                    &format!("mRNA input: {}", mrna.display()),
                )
                .replace(
                    "Genome input: genome.fa",
                    &format!("Genome input: {}", genome.display()),
                )
                .replace(
                    "GFF3 output: out.gff3",
                    &format!("GFF3 output: {}", derived_gff3.display()),
                )
                .replace(
                    "Not good ID output: out.noGoodIDs.txt",
                    &format!("Not good ID output: {}", derived_nogood.display()),
                );
            assert_eq!(read_view(&result_view), expected_derived);
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Representative mRNA ID Select: default, directory and explicit
        // outputs, blank-pattern fallback, warnings and worker validation
        // errors.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Representative mRNA ID Select",
            );
            super::setup(
                &loaded.builder,
                &window,
                "GXF Representative mRNA ID Select",
            )
            .expect("GXF Representative mRNA ID Select setup should find all widgets");
            let work_dir = temp_path("gxf-representative-id-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let gff3 = work_dir.join("gff3.input.gff3");
            let gtf = work_dir.join("gtf.input.gtf");
            std::fs::write(
                &gff3,
                include_str!("../../tests/fixtures/gxf_representative_id/gff3.input.gff3"),
            )
            .unwrap();
            std::fs::write(
                &gtf,
                include_str!("../../tests/fixtures/gxf_representative_id/gtf.input.gtf"),
            )
            .unwrap();
            let gff3_output_fixture =
                include_str!("../../tests/fixtures/gxf_representative_id/gff3.output.txt");
            let gtf_output_fixture =
                include_str!("../../tests/fixtures/gxf_representative_id/gtf.output.txt");
            let gff3_result_fixture =
                include_str!("../../tests/fixtures/gxf_representative_id/gff3.result.txt");
            let gtf_result_fixture =
                include_str!("../../tests/fixtures/gxf_representative_id/gtf.result.txt");

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let feature_entry: gtk::Entry = loaded.builder.object("feature_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_table_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text("");
            feature_entry.set_text("CDS");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFRepID] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            let missing = work_dir.join("missing.gff3");
            input_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFRepID] Error: input GXF file not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );

            input_entry.set_text(&gff3.to_string_lossy());
            feature_entry.set_text("");
            output_entry.set_text("");
            run_button.emit_clicked();
            let derived_gff3 = work_dir.join("gff3.input.representativeIDs.txt");
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFRepID] Finished: 7 row(s), 7 gene(s), 10 transcript(s), 1 without a valid parent.",
                )
            });
            assert!(log.contains(&format!(
                "[GXFRepID] Starting: {} -> {}",
                gff3.display(),
                derived_gff3.display()
            )));
            assert!(log.contains("[GXFRepID] Target feature pattern: CDS"));
            assert!(log.contains(
                "[GXFRepID] Warning: Record without a usable parent attribute: chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t5;Parent=t5"
            ));
            assert!(log.contains(&format!("[GXFRepID] Output: {}", derived_gff3.display())));
            assert_eq!(output_entry.text().as_str(), "");
            assert_eq!(
                std::fs::read_to_string(&derived_gff3).unwrap(),
                gff3_output_fixture
            );
            let expected_gff3_result = gff3_result_fixture
                .replace(
                    "Input: gff3.input.gff3",
                    &format!("Input: {}", gff3.display()),
                )
                .replace(
                    "Output: out.txt",
                    &format!("Output: {}", derived_gff3.display()),
                );
            assert_eq!(read_view(&result_view), expected_gff3_result);
            assert!(run_button.is_sensitive());

            input_entry.set_text(&gtf.to_string_lossy());
            feature_entry.set_text("CDS");
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let derived_gtf = work_dir.join("gtf.input.representativeIDs.txt");
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFRepID] Finished: 4 row(s), 3 gene(s), 6 transcript(s), 1 without a valid parent.",
                )
            });
            assert!(log.contains(&format!(
                "[GXFRepID] Starting: {} -> {}",
                gtf.display(),
                derived_gtf.display()
            )));
            assert!(log.contains(
                "[GXFRepID] Warning: Record without a usable parent attribute: chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\ttranscript_id \"t3\";"
            ));
            assert_eq!(output_entry.text().as_str(), work_dir.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&derived_gtf).unwrap(),
                gtf_output_fixture
            );
            let expected_gtf_result = gtf_result_fixture
                .replace("Input: gtf.input.gtf", &format!("Input: {}", gtf.display()))
                .replace(
                    "Output: out.txt",
                    &format!("Output: {}", derived_gtf.display()),
                );
            assert_eq!(read_view(&result_view), expected_gtf_result);
            assert!(run_button.is_sensitive());

            let explicit_output = work_dir.join("explicit.txt");
            input_entry.set_text(&gff3.to_string_lossy());
            feature_entry.set_text("cds");
            output_entry.set_text(&explicit_output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!("[GXFRepID] Output: {}", explicit_output.display()))
            });
            assert!(log.contains("[GXFRepID] Target feature pattern: cds"));
            assert_eq!(
                std::fs::read_to_string(&explicit_output).unwrap(),
                gff3_output_fixture
            );
            assert!(run_button.is_sensitive());

            feature_entry.set_text("(");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GXFRepID] Error: Invalid feature pattern:")
            });
            assert!(log.contains("[GXFRepID] Error: Invalid feature pattern:"));
            let result = read_view(&result_view);
            assert!(
                result.starts_with(
                    "# GXF Representative mRNA ID Select\n\nError:\nInvalid feature pattern:"
                ),
                "{result:?}"
            );
            assert!(run_button.is_sensitive());

            let comments = work_dir.join("comments.gff3");
            std::fs::write(&comments, "##gff-version 3\n# no records\n").unwrap();
            feature_entry.set_text("CDS");
            input_entry.set_text(&comments.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFRepID] Error: Cannot decide whether the input file is GFF3 or GTF format.",
                )
            });
            assert!(log.contains(
                "[GXFRepID] Error: Cannot decide whether the input file is GFF3 or GTF format."
            ));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Representative GXF Obtain: default, directory and explicit outputs,
        // attach-pattern disabling, and target/attach/type validation errors.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "Representative GXF Obtain",
            );
            super::setup(&loaded.builder, &window, "Representative GXF Obtain")
                .expect("Representative GXF Obtain setup should find all widgets");
            let work_dir = temp_path("gxf-representative-gxf-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let gff3 = work_dir.join("gff3.input.gff3");
            let gtf = work_dir.join("gtf.input.gtf");
            std::fs::write(
                &gff3,
                include_str!("../../tests/fixtures/gxf_representative_gxf/gff3.input.gff3"),
            )
            .unwrap();
            std::fs::write(
                &gtf,
                include_str!("../../tests/fixtures/gxf_representative_gxf/gtf.input.gtf"),
            )
            .unwrap();
            let gff3_fixture =
                include_str!("../../tests/fixtures/gxf_representative_gxf/gff3.representative.gxf");
            let gtf_fixture =
                include_str!("../../tests/fixtures/gxf_representative_gxf/gtf.representative.gxf");
            let gff3_result =
                include_str!("../../tests/fixtures/gxf_representative_gxf/gff3.result.txt");
            let gtf_result =
                include_str!("../../tests/fixtures/gxf_representative_gxf/gtf.result.txt");
            let blank_attach_result = include_str!(
                "../../tests/fixtures/gxf_representative_gxf/gff3.blankattach.result.txt"
            );
            let blank_attach_output =
                include_str!("../../tests/fixtures/gxf_representative_gxf/gff3.blankattach.gxf");
            let no_attach_output =
                include_str!("../../tests/fixtures/gxf_representative_gxf/gff3.noattach.gxf");
            const DEFAULT_ATTACH: &str = "(.*exon.*)|(.*UTR.*)";

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let feature_entry: gtk::Entry = loaded.builder.object("feature_entry").unwrap();
            let attach_entry: gtk::Entry = loaded.builder.object("attach_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_gxf_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text("");
            feature_entry.set_text("CDS");
            attach_entry.set_text(DEFAULT_ATTACH);
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFRepGXF] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            let missing = work_dir.join("missing.gff3");
            input_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFRepGXF] Error: input GXF file not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );

            input_entry.set_text(&gff3.to_string_lossy());
            attach_entry.set_text(DEFAULT_ATTACH);
            output_entry.set_text("");
            run_button.emit_clicked();
            let derived_gff3 = work_dir.join("gff3.input.representative.gxf");
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFRepGXF] Finished: 22 of 37 record(s) kept for 7 representative transcript(s) in 7 gene(s).",
                )
            });
            assert!(log.contains(&format!(
                "[GXFRepGXF] Starting: {} -> {}",
                gff3.display(),
                derived_gff3.display()
            )));
            assert!(log.contains(&format!(
                "[GXFRepGXF] Target feature: 'CDS', attaching feature: '{DEFAULT_ATTACH}'"
            )));
            assert!(log.contains(&format!("[GXFRepGXF] Output: {}", derived_gff3.display())));
            assert_eq!(output_entry.text().as_str(), "");
            assert_eq!(
                std::fs::read_to_string(&derived_gff3).unwrap(),
                gff3_fixture
            );
            let expected_gff3_result = gff3_result
                .replace(
                    "Input: gff3.input.gff3",
                    &format!("Input: {}", gff3.display()),
                )
                .replace(
                    "Output: out.gxf",
                    &format!("Output: {}", derived_gff3.display()),
                );
            assert_eq!(read_view(&result_view), expected_gff3_result);
            assert!(run_button.is_sensitive());

            input_entry.set_text(&gtf.to_string_lossy());
            feature_entry.set_text("");
            attach_entry.set_text(DEFAULT_ATTACH);
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let derived_gtf = work_dir.join("gtf.input.representative.gxf");
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFRepGXF] Finished: 15 of 21 record(s) kept for 4 representative transcript(s) in 4 gene(s).",
                )
            });
            assert!(log.contains(&format!(
                "[GXFRepGXF] Starting: {} -> {}",
                gtf.display(),
                derived_gtf.display()
            )));
            assert!(log.contains("[GXFRepGXF] Target feature: 'CDS'"));
            assert_eq!(output_entry.text().as_str(), work_dir.to_string_lossy());
            assert_eq!(std::fs::read_to_string(&derived_gtf).unwrap(), gtf_fixture);
            let expected_gtf_result = gtf_result
                .replace("Input: gtf.input.gtf", &format!("Input: {}", gtf.display()))
                .replace(
                    "Output: out.gxf",
                    &format!("Output: {}", derived_gtf.display()),
                );
            assert_eq!(read_view(&result_view), expected_gtf_result);
            assert!(run_button.is_sensitive());

            let blank_output = work_dir.join("blank.gxf");
            input_entry.set_text(&gff3.to_string_lossy());
            feature_entry.set_text("CDS");
            attach_entry.set_text("");
            output_entry.set_text(&blank_output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!("[GXFRepGXF] Output: {}", blank_output.display()))
            });
            assert!(log.contains("[GXFRepGXF] Target feature: 'CDS', attaching feature: ''"));
            assert!(log.contains(
                "[GXFRepGXF] Finished: 18 of 37 record(s) kept for 7 representative transcript(s) in 7 gene(s)."
            ));
            assert_eq!(
                std::fs::read_to_string(&blank_output).unwrap(),
                blank_attach_output
            );
            let expected_blank_result = blank_attach_result
                .replace(
                    "Input: gff3.input.gff3",
                    &format!("Input: {}", gff3.display()),
                )
                .replace(
                    "Output: out.gxf",
                    &format!("Output: {}", blank_output.display()),
                );
            assert_eq!(read_view(&result_view), expected_blank_result);
            assert!(run_button.is_sensitive());

            let equal_output = work_dir.join("equal.gxf");
            attach_entry.set_text("CDS");
            output_entry.set_text(&equal_output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!("[GXFRepGXF] Output: {}", equal_output.display()))
            });
            assert!(log.contains("[GXFRepGXF] Target feature: 'CDS', attaching feature: 'CDS'"));
            assert_eq!(
                std::fs::read_to_string(&equal_output).unwrap(),
                no_attach_output
            );
            let expected_equal_result = blank_attach_result
                .replace(
                    "Input: gff3.input.gff3",
                    &format!("Input: {}", gff3.display()),
                )
                .replace(
                    "Output: out.gxf",
                    &format!("Output: {}", equal_output.display()),
                )
                .replace("Attaching feature: (disabled)", "Attaching feature: CDS");
            assert_eq!(read_view(&result_view), expected_equal_result);
            assert!(run_button.is_sensitive());

            attach_entry.set_text(DEFAULT_ATTACH);
            feature_entry.set_text("(");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GXFRepGXF] Error: Invalid target feature pattern:")
            });
            assert!(log.contains("[GXFRepGXF] Error: Invalid target feature pattern:"));
            let result = read_view(&result_view);
            assert!(
                result.starts_with(
                    "# Representative GXF Obtain\n\nError:\nInvalid target feature pattern:"
                ),
                "{result:?}"
            );
            assert!(run_button.is_sensitive());

            feature_entry.set_text("CDS");
            attach_entry.set_text("(");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GXFRepGXF] Error: Invalid attaching feature pattern:")
            });
            assert!(log.contains("[GXFRepGXF] Error: Invalid attaching feature pattern:"));
            assert!(run_button.is_sensitive());

            let comments = work_dir.join("comments.gff3");
            std::fs::write(&comments, "##gff-version 3\n# no records\n").unwrap();
            attach_entry.set_text(DEFAULT_ATTACH);
            input_entry.set_text(&comments.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFRepGXF] Error: Cannot decide whether the input file is GFF3 or GTF format.",
                )
            });
            assert!(log.contains(
                "[GXFRepGXF] Error: Cannot decide whether the input file is GFF3 or GTF format."
            ));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Gene Density Profile: validation, default/directory/explicit outputs,
        // optional chromosome length file and worker pattern errors.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "Gene Density Profile",
            );
            super::setup(&loaded.builder, &window, "Gene Density Profile")
                .expect("Gene Density Profile setup should find all widgets");
            let work_dir = temp_path("gxf-gene-density-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let gff3 = work_dir.join("gff3.input.gff3");
            let gtf = work_dir.join("gtf.input.gtf");
            let chr_lengths = work_dir.join("chr_lengths.txt");
            std::fs::write(
                &gff3,
                include_str!("../../tests/fixtures/gxf_gene_density/gff3.input.gff3"),
            )
            .unwrap();
            std::fs::write(
                &gtf,
                include_str!("../../tests/fixtures/gxf_gene_density/gtf.input.gtf"),
            )
            .unwrap();
            std::fs::write(
                &chr_lengths,
                include_str!("../../tests/fixtures/gxf_gene_density/chr_lengths.txt"),
            )
            .unwrap();
            let gff3_output =
                include_str!("../../tests/fixtures/gxf_gene_density/gff3.bins100.tab");
            let gtf_output = include_str!("../../tests/fixtures/gxf_gene_density/gtf.bins100.tab");
            let chrlen_output =
                include_str!("../../tests/fixtures/gxf_gene_density/gff3.chrlen.tab");
            let gff3_result =
                include_str!("../../tests/fixtures/gxf_gene_density/gff3.bins100.result.txt");
            let gtf_result =
                include_str!("../../tests/fixtures/gxf_gene_density/gtf.bins100.result.txt");
            let chrlen_result =
                include_str!("../../tests/fixtures/gxf_gene_density/gff3.chrlen.result.txt");

            let input_entry: gtk::Entry = loaded.builder.object("input_gxf_entry").unwrap();
            let feature_entry: gtk::Entry = loaded.builder.object("feature_entry").unwrap();
            let bin_entry: gtk::Entry = loaded.builder.object("bin_size_entry").unwrap();
            let chr_entry: gtk::Entry = loaded.builder.object("chr_length_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_table_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text("");
            feature_entry.set_text("CDS");
            bin_entry.set_text("100");
            chr_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFDensity] Error: input GXF file not found: (not set)"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            let missing = work_dir.join("missing.gff3");
            input_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFDensity] Error: input GXF file not found: {}",
                    missing.display()
                )),
                "{log:?}"
            );

            input_entry.set_text(&gff3.to_string_lossy());
            bin_entry.set_text("0");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFDensity] Error: Bin Size must be a positive integer."),
                "{log:?}"
            );
            bin_entry.set_text("abc");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains("[GXFDensity] Error: Bin Size must be a positive integer."));
            bin_entry.set_text("100");
            let missing_chr = work_dir.join("missing_lengths.txt");
            chr_entry.set_text(&missing_chr.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GXFDensity] Error: chromosome length file not found: {}",
                    missing_chr.display()
                )),
                "{log:?}"
            );
            chr_entry.set_text("");
            assert!(run_button.is_sensitive());

            output_entry.set_text("");
            run_button.emit_clicked();
            let derived_gff3 = work_dir.join("gff3.input.geneDensity.tab.xls");
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFDensity] Finished: 4 bin(s) for 5 representative gene(s) on 2 chromosome(s).",
                )
            });
            assert!(log.contains(&format!(
                "[GXFDensity] Starting: {} -> {}",
                gff3.display(),
                derived_gff3.display()
            )));
            assert!(log.contains(
                "[GXFDensity] Target feature: 'CDS', bin size: 100, chromosome lengths: (from the GXF)"
            ));
            assert!(log.contains(&format!("[GXFDensity] Output: {}", derived_gff3.display())));
            assert_eq!(output_entry.text().as_str(), "");
            assert_eq!(std::fs::read_to_string(&derived_gff3).unwrap(), gff3_output);
            let expected_gff3_result = gff3_result
                .replace(
                    "Input: gff3.input.gff3",
                    &format!("Input: {}", gff3.display()),
                )
                .replace(
                    "Output: out.tab",
                    &format!("Output: {}", derived_gff3.display()),
                );
            assert_eq!(read_view(&result_view), expected_gff3_result);
            assert!(run_button.is_sensitive());

            input_entry.set_text(&gtf.to_string_lossy());
            feature_entry.set_text("");
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let derived_gtf = work_dir.join("gtf.input.geneDensity.tab.xls");
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFDensity] Finished: 3 bin(s) for 3 representative gene(s) on 2 chromosome(s).",
                )
            });
            assert!(log.contains(&format!(
                "[GXFDensity] Starting: {} -> {}",
                gtf.display(),
                derived_gtf.display()
            )));
            assert!(log.contains(
                "[GXFDensity] Target feature: 'CDS', bin size: 100, chromosome lengths: (from the GXF)"
            ));
            assert_eq!(output_entry.text().as_str(), work_dir.to_string_lossy());
            assert_eq!(std::fs::read_to_string(&derived_gtf).unwrap(), gtf_output);
            let expected_gtf_result = gtf_result
                .replace("Input: gtf.input.gtf", &format!("Input: {}", gtf.display()))
                .replace(
                    "Output: out.tab",
                    &format!("Output: {}", derived_gtf.display()),
                );
            assert_eq!(read_view(&result_view), expected_gtf_result);
            assert!(run_button.is_sensitive());

            let explicit_output = work_dir.join("chr.tab");
            input_entry.set_text(&gff3.to_string_lossy());
            feature_entry.set_text("CDS");
            chr_entry.set_text(&chr_lengths.to_string_lossy());
            output_entry.set_text(&explicit_output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFDensity] Output: {}",
                    explicit_output.display()
                ))
            });
            assert!(log.contains(&format!(
                "[GXFDensity] Target feature: 'CDS', bin size: 100, chromosome lengths: {}",
                chr_lengths.display()
            )));
            assert!(log.contains(
                "[GXFDensity] Finished: 22 bin(s) for 5 representative gene(s) on 3 chromosome(s)."
            ));
            assert_eq!(
                std::fs::read_to_string(&explicit_output).unwrap(),
                chrlen_output
            );
            let expected_chrlen_result = chrlen_result
                .replace(
                    "Input: gff3.input.gff3",
                    &format!("Input: {}", gff3.display()),
                )
                .replace(
                    "Output: out.tab",
                    &format!("Output: {}", explicit_output.display()),
                )
                .replace(
                    "Chromosome length file: chr_lengths.txt",
                    &format!("Chromosome length file: {}", chr_lengths.display()),
                );
            assert_eq!(read_view(&result_view), expected_chrlen_result);
            assert!(run_button.is_sensitive());

            chr_entry.set_text("");
            feature_entry.set_text("(");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GXFDensity] Error: Invalid target feature pattern:")
            });
            assert!(log.contains("[GXFDensity] Error: Invalid target feature pattern:"));
            let result = read_view(&result_view);
            assert!(
                result.starts_with(
                    "# Gene Density Profile\n\nError:\nInvalid target feature pattern:"
                ),
                "{result:?}"
            );
            assert!(run_button.is_sensitive());

            let comments = work_dir.join("comments.gff3");
            std::fs::write(&comments, "##gff-version 3\n# no records\n").unwrap();
            feature_entry.set_text("CDS");
            input_entry.set_text(&comments.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFDensity] Error: Cannot decide whether the input file is GFF3 or GTF format.",
                )
            });
            assert!(log.contains(
                "[GXFDensity] Error: Cannot decide whether the input file is GFF3 or GTF format."
            ));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GXF Struct. Anno. Compare: validation, default/directory outputs,
        // scope and overlap modes, strict thresholds, run-name inference and
        // the common-seqid failure.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "GXF Struct. Anno. Compare",
            );
            super::setup(&loaded.builder, &window, "GXF Struct. Anno. Compare")
                .expect("GXF Struct. Anno. Compare setup should find all widgets");
            let work_dir = temp_path("gxf-struct-compare-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let before = work_dir.join("before.gff3");
            let after = work_dir.join("after.gff3");
            std::fs::write(
                &before,
                include_str!("../../tests/fixtures/gxf_struct_compare/before.gff3"),
            )
            .unwrap();
            std::fs::write(
                &after,
                include_str!("../../tests/fixtures/gxf_struct_compare/after.gff3"),
            )
            .unwrap();
            let sample_before = work_dir.join("sample.before.gff3");
            std::fs::copy(&before, &sample_before).unwrap();
            let fixture_base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/gxf_struct_compare");
            let assert_case = |out: &std::path::Path, prefix: &str, case: &str| {
                let expected_dir = fixture_base.join(case);
                let checks = [
                    (
                        format!("{prefix}_change_summary.csv"),
                        "case_change_summary.csv".to_string(),
                    ),
                    (
                        format!("{prefix}_change_log.csv"),
                        "case_change_log.csv".to_string(),
                    ),
                    (
                        format!("tracks/{prefix}_annotation_changes.bed"),
                        "tracks/case_annotation_changes.bed".to_string(),
                    ),
                    (
                        "curation_summary_table.csv".to_string(),
                        "curation_summary_table.csv".to_string(),
                    ),
                    (
                        "curation_summary_table_columns.csv".to_string(),
                        "curation_summary_table_columns.csv".to_string(),
                    ),
                    (
                        "curation_core_metrics.csv".to_string(),
                        "curation_core_metrics.csv".to_string(),
                    ),
                ];
                for (actual, expected) in checks {
                    let actual_path = out.join(&actual);
                    let expected_text =
                        std::fs::read_to_string(expected_dir.join(&expected)).unwrap();
                    let expected_text =
                        if expected == "curation_core_metrics.csv" && prefix != "case" {
                            expected_text.replacen("case,case,", &format!("{prefix},{prefix},"), 1)
                        } else {
                            expected_text
                        };
                    assert_eq!(
                        std::fs::read_to_string(&actual_path).unwrap(),
                        expected_text,
                        "mismatch for {}",
                        actual_path.display()
                    );
                }
            };

            let before_entry: gtk::Entry = loaded.builder.object("before_gxf_entry").unwrap();
            let after_entry: gtk::Entry = loaded.builder.object("after_gxf_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_dir_entry").unwrap();
            let run_name_entry: gtk::Entry = loaded.builder.object("run_name_entry").unwrap();
            let reciprocal_entry: gtk::Entry = loaded.builder.object("reciprocal_entry").unwrap();
            let boundary_entry: gtk::Entry = loaded.builder.object("boundary_entry").unwrap();
            let cds_entry: gtk::Entry = loaded.builder.object("cds_change_entry").unwrap();
            let utr_entry: gtk::Entry = loaded.builder.object("utr_change_entry").unwrap();
            let scope_combo: gtk::ComboBoxText = loaded.builder.object("gene_scope_combo").unwrap();
            let overlap_combo: gtk::ComboBoxText =
                loaded.builder.object("overlap_mode_combo").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(scope_combo.active_id().as_deref(), Some("mrna"));
            assert_eq!(overlap_combo.active_id().as_deref(), Some("hybrid"));

            before_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFStructCompare] Error: before GFF3 file not found: (not set)"),
                "{log:?}"
            );

            before_entry.set_text(&before.to_string_lossy());
            after_entry.set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[GXFStructCompare] Error: after GFF3 file not found: (not set)"),
                "{log:?}"
            );

            after_entry.set_text(&after.to_string_lossy());
            for (entry, error) in [
                (
                    &reciprocal_entry,
                    "Reciprocal overlap is not a valid number: abc",
                ),
                (
                    &boundary_entry,
                    "Boundary tolerance is not a valid number: abc",
                ),
                (
                    &cds_entry,
                    "CDS change threshold is not a valid number: abc",
                ),
                (
                    &utr_entry,
                    "UTR change threshold is not a valid number: abc",
                ),
            ] {
                entry.set_text("abc");
                run_button.emit_clicked();
                let log = read_view(&log_view);
                assert!(
                    log.contains(&format!("[GXFStructCompare] Error: {error}")),
                    "{log:?}"
                );
                entry.set_text("");
            }

            output_entry.set_text("");
            run_name_entry.set_text("");
            run_button.emit_clicked();
            let derived_dir = work_dir.join("before_structCompare");
            let derived_summary = derived_dir.join("before_change_summary.csv");
            let derived_change_log = derived_dir.join("before_change_log.csv");
            let derived_bed = derived_dir
                .join("tracks")
                .join("before_annotation_changes.bed");
            let derived_curation = derived_dir.join("curation_summary_table.csv");
            let derived_columns = derived_dir.join("curation_summary_table_columns.csv");
            let derived_core = derived_dir.join("curation_core_metrics.csv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    derived_core.display()
                ))
            });
            assert!(log.contains(&format!(
                "[GXFStructCompare] Starting: {} vs {} -> {}",
                before.display(),
                after.display(),
                derived_dir.display()
            )));
            assert!(log.contains("[GXFStructCompare] Finished: 23 change-log entries."));
            assert_case(&derived_dir, "before", "hybrid");
            let expected_result = format!(
                "# GXF Struct. Anno. Compare\nBefore: {}\nAfter: {}\nRun name: before\nGene scope: mrna\nOverlap mode: hybrid\nChange-log entries: 23\n\nOutput files:\n  {}\n  {}\n  {}\n  {}\n  {}\n  {}\n",
                before.display(),
                after.display(),
                derived_summary.display(),
                derived_change_log.display(),
                derived_bed.display(),
                derived_curation.display(),
                derived_columns.display(),
                derived_core.display()
            );
            assert_eq!(read_view(&result_view), expected_result);
            assert!(run_button.is_sensitive());

            let hybrid_dir = work_dir.join("hybrid");
            output_entry.set_text(&hybrid_dir.to_string_lossy());
            run_name_entry.set_text("case");
            run_button.emit_clicked();
            let hybrid_core = hybrid_dir.join("curation_core_metrics.csv");
            wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    hybrid_core.display()
                ))
            });
            assert_case(&hybrid_dir, "case", "hybrid");

            let coding_dir = work_dir.join("coding");
            output_entry.set_text(&coding_dir.to_string_lossy());
            scope_combo.set_active_id(Some("coding"));
            run_button.emit_clicked();
            let coding_core = coding_dir.join("curation_core_metrics.csv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    coding_core.display()
                ))
            });
            assert!(log.contains("[GXFStructCompare] Finished: 22 change-log entries."));
            assert_case(&coding_dir, "case", "coding");

            let containment_dir = work_dir.join("containment");
            output_entry.set_text(&containment_dir.to_string_lossy());
            scope_combo.set_active_id(Some("mrna"));
            overlap_combo.set_active_id(Some("containment"));
            run_button.emit_clicked();
            let containment_core = containment_dir.join("curation_core_metrics.csv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    containment_core.display()
                ))
            });
            assert!(log.contains("[GXFStructCompare] Finished: 25 change-log entries."));
            assert_case(&containment_dir, "case", "containment");

            let reciprocal_dir = work_dir.join("reciprocal");
            output_entry.set_text(&reciprocal_dir.to_string_lossy());
            overlap_combo.set_active_id(Some("reciprocal"));
            run_button.emit_clicked();
            let reciprocal_core = reciprocal_dir.join("curation_core_metrics.csv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    reciprocal_core.display()
                ))
            });
            assert!(log.contains("[GXFStructCompare] Finished: 24 change-log entries."));
            assert_case(&reciprocal_dir, "case", "reciprocal");

            let strict_dir = work_dir.join("strict");
            output_entry.set_text(&strict_dir.to_string_lossy());
            scope_combo.set_active_id(Some("all"));
            overlap_combo.set_active_id(Some("hybrid"));
            reciprocal_entry.set_text("0.75");
            boundary_entry.set_text("0");
            cds_entry.set_text("0.5");
            utr_entry.set_text("0.5");
            run_button.emit_clicked();
            let strict_core = strict_dir.join("curation_core_metrics.csv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    strict_core.display()
                ))
            });
            assert!(log.contains("[GXFStructCompare] Finished: 23 change-log entries."));
            assert_case(&strict_dir, "case", "strict");
            assert!(run_button.is_sensitive());

            before_entry.set_text(&sample_before.to_string_lossy());
            after_entry.set_text(&after.to_string_lossy());
            output_entry.set_text("");
            run_name_entry.set_text("");
            scope_combo.set_active_id(Some("mrna"));
            overlap_combo.set_active_id(Some("hybrid"));
            reciprocal_entry.set_text("");
            boundary_entry.set_text("");
            cds_entry.set_text("");
            utr_entry.set_text("");
            run_button.emit_clicked();
            let sample_dir = work_dir.join("sample.before_structCompare");
            let sample_core = sample_dir.join("curation_core_metrics.csv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GXFStructCompare] Output: {}",
                    sample_core.display()
                ))
            });
            assert!(log.contains("[GXFStructCompare] Finished: 23 change-log entries."));
            assert!(sample_dir.join("sample_change_summary.csv").is_file());
            assert!(read_view(&result_view).contains("Run name: sample\n"));

            let chr_a = work_dir.join("chrA.gff3");
            let chr_b = work_dir.join("chrB.gff3");
            std::fs::write(
                &chr_a,
                "chrA\tsrc\tgene\t1\t100\t.\t+\t.\tID=gA\nchrA\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=mA;Parent=gA\nchrA\tsrc\texon\t1\t100\t.\t+\t.\tID=eA;Parent=mA\n",
            )
            .unwrap();
            std::fs::write(
                &chr_b,
                "chrB\tsrc\tgene\t1\t100\t.\t+\t.\tID=gB\nchrB\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=mB;Parent=gB\nchrB\tsrc\texon\t1\t100\t.\t+\t.\tID=eB;Parent=mB\n",
            )
            .unwrap();
            before_entry.set_text(&chr_a.to_string_lossy());
            after_entry.set_text(&chr_b.to_string_lossy());
            output_entry.set_text(&work_dir.join("no_common").to_string_lossy());
            run_name_entry.set_text("case");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[GXFStructCompare] Error: No common seqids between before and after annotation files.",
                )
            });
            assert!(log.contains(
                "[GXFStructCompare] Error: No common seqids between before and after annotation files."
            ));
            assert_eq!(
                read_view(&result_view),
                "# GXF Struct. Anno. Compare\n\nError:\nNo common seqids between before and after annotation files.\n"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // BLAST Query vs Subject: detection, output naming and suffix
        // handling, in-process LOSAT searches, paste/FastQ inputs, format
        // conversion, program mappings and validation failures.
        {
            let loaded = load_page_in(&["BLAST", "BLAST GUI Wrapper"], "BLAST Query vs Subject");
            super::setup(&loaded.builder, &window, "BLAST Query vs Subject")
                .expect("BLAST Query vs Subject setup should find all widgets");
            let work_dir = temp_path("blast-query-vs-subject-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blast_query_vs_subject");
            let query = work_dir.join("dna_query.fa");
            let subject = work_dir.join("dna_subject.fa");
            let query_fastq = work_dir.join("dna_query.fastq");
            let subject_fastq = work_dir.join("dna_subject.fastq");
            let prot_query = work_dir.join("prot_query.fa");
            let prot_subject = work_dir.join("prot_subject.fa");
            std::fs::copy(fixture_dir.join("dna_query.fa"), &query).unwrap();
            std::fs::copy(fixture_dir.join("dna_subject.fa"), &subject).unwrap();
            std::fs::copy(fixture_dir.join("dna_query.fastq"), &query_fastq).unwrap();
            std::fs::copy(fixture_dir.join("dna_subject.fastq"), &subject_fastq).unwrap();
            std::fs::copy(fixture_dir.join("prot_query.fa"), &prot_query).unwrap();
            std::fs::copy(fixture_dir.join("prot_subject.fa"), &prot_subject).unwrap();
            let dna_query_text = std::fs::read_to_string(&query).unwrap();
            let dna_subject_text = std::fs::read_to_string(&subject).unwrap();
            let dna_expected = std::fs::read_to_string(fixture_dir.join("dna.tsv")).unwrap();
            let prot_expected = std::fs::read_to_string(fixture_dir.join("prot.tsv")).unwrap();
            let dna_json_expected = std::fs::read_to_string(fixture_dir.join("dna.json")).unwrap();

            let query_notebook: gtk::Notebook = loaded.builder.object("query_notebook").unwrap();
            let query_entry: gtk::Entry = loaded.builder.object("query_fasta_entry").unwrap();
            let query_view: gtk::TextView = loaded.builder.object("query_set_textview").unwrap();
            let subject_notebook: gtk::Notebook =
                loaded.builder.object("subject_notebook").unwrap();
            let subject_entry: gtk::Entry = loaded.builder.object("subject_fasta_entry").unwrap();
            let subject_view: gtk::TextView =
                loaded.builder.object("subject_set_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_blast_entry").unwrap();
            let output_suffix_label: gtk::Label =
                loaded.builder.object("output_suffix_label").unwrap();
            let query_type_label: gtk::Label = loaded.builder.object("query_type_label").unwrap();
            let subject_type_label: gtk::Label =
                loaded.builder.object("subject_type_label").unwrap();
            let program_label: gtk::Label = loaded.builder.object("blast_program_label").unwrap();
            let mode_hint_label: gtk::Label = loaded.builder.object("mode_hint_label").unwrap();
            let mode_warning_label: gtk::Label =
                loaded.builder.object("mode_warning_label").unwrap();
            let evalue_entry: gtk::Entry = loaded.builder.object("evalue_entry").unwrap();
            let hits_entry: gtk::Entry = loaded.builder.object("num_hits_entry").unwrap();
            let alignments_entry: gtk::Entry =
                loaded.builder.object("num_alignments_entry").unwrap();
            let tabular_check: gtk::CheckButton =
                loaded.builder.object("outfmt_tabular_check").unwrap();
            let xml_check: gtk::CheckButton = loaded.builder.object("outfmt_xml_check").unwrap();
            let json_check: gtk::CheckButton = loaded.builder.object("outfmt_json_check").unwrap();
            let fasta_check: gtk::CheckButton =
                loaded.builder.object("fasta_extract_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(evalue_entry.text().to_string(), "1 × 10⁻⁵");
            assert_eq!(hits_entry.text().to_string(), "500");
            assert_eq!(alignments_entry.text().to_string(), "250");
            assert_eq!(query_type_label.text().to_string(), "Detected type: —");
            assert_eq!(subject_type_label.text().to_string(), "Detected type: —");
            assert_eq!(program_label.text().to_string(), "Auto");
            assert!(!mode_warning_label.is_visible());
            assert!(run_button.is_sensitive());
            assert_eq!(output_suffix_label.text().to_string(), ".tsv .xml");

            query_entry.set_text(&query.to_string_lossy());
            subject_entry.set_text(&subject.to_string_lossy());
            assert_eq!(query_type_label.text().to_string(), "Detected type: DNA");
            assert_eq!(subject_type_label.text().to_string(), "Detected type: DNA");
            assert_eq!(program_label.text().to_string(), "Auto (blastn)");
            assert!(mode_hint_label.text().to_string().contains("→ blastn"));
            assert!(!mode_warning_label.is_visible());
            assert!(run_button.is_sensitive());
            let auto_output = work_dir.join("dna_query_blast_dna_subject");
            assert_eq!(
                output_entry.text().to_string(),
                auto_output.to_string_lossy()
            );

            run_button.emit_clicked();
            let auto_tsv = PathBuf::from(format!("{}.tsv", auto_output.to_string_lossy()));
            let auto_xml = PathBuf::from(format!("{}.xml", auto_output.to_string_lossy()));
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastQueryVsSubject] Output: {}",
                    auto_tsv.display()
                ))
            });
            assert!(log.contains(&format!(
                "[BlastQueryVsSubject] Starting: blastn query={} subject={} -> {}, {}",
                query.display(),
                subject.display(),
                auto_tsv.display(),
                auto_xml.display()
            )));
            assert!(
                log.contains(
                    "[BlastQueryVsSubject] SUCCESS: 2 query sequence(s), 2 hit(s), exit 0."
                )
            );
            assert_eq!(std::fs::read_to_string(&auto_tsv).unwrap(), dna_expected);
            let xml_text = std::fs::read_to_string(&auto_xml).unwrap();
            assert!(xml_text.contains("<BlastOutput_program>blastn</BlastOutput_program>"));
            assert!(xml_text.contains("<Iteration_query-def>q1 query one</Iteration_query-def>"));
            let preview = crate::pages::blast_defaults::head_lines(&auto_tsv, 500);
            let expected_result = format!(
                "# BLAST Query vs Subject\nStatus: SUCCESS\nProgram: blastn\nOutput formats: tabular, xml\nQuery: {}\nSubject: {}\nOutput tabular: {}\nOutput xml: {}\nQuery sequences: 2\nHits: 2\nBLAST exit code: 0\n\nResult preview (first 500 lines):\n{}\n",
                query.display(),
                subject.display(),
                auto_tsv.display(),
                auto_xml.display(),
                preview
            );
            assert_eq!(read_view(&result_view), expected_result);
            assert!(run_button.is_sensitive());

            output_entry.set_text(&work_dir.join("custom.tsv").to_string_lossy());
            tabular_check.set_active(false);
            xml_check.set_active(false);
            json_check.set_active(true);
            fasta_check.set_active(true);
            assert_eq!(output_suffix_label.text().to_string(), ".json .fasta");
            run_button.emit_clicked();
            let custom_json = work_dir.join("custom.json");
            let custom_fasta = work_dir.join("custom.fasta");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastQueryVsSubject] Output: {}",
                    custom_json.display()
                ))
            });
            let expected_json = dna_json_expected.replace(
                "\"version\": \"BLASTN 2.18.0+\"",
                &format!("\"version\": \"BLASTN (LOSAT {})\"", losat::api::VERSION),
            );
            assert_eq!(
                std::fs::read_to_string(&custom_json).unwrap(),
                expected_json
            );
            assert_eq!(
                std::fs::read_to_string(&custom_fasta).unwrap(),
                dna_subject_text
            );
            assert!(log.contains("[BlastXML] JSON result written to"));
            assert!(log.contains("[BlastQueryVsSubject] Subject FASTA written:"));
            assert!(
                log.contains(
                    "[BlastQueryVsSubject] SUCCESS: 2 query sequence(s), 2 hit(s), exit 0."
                )
            );
            let custom_result = read_view(&result_view);
            assert!(custom_result.contains("Output formats: json, fasta"));
            assert!(custom_result.contains(&format!("Output json: {}", custom_json.display())));
            assert!(custom_result.contains(&format!("Output fasta: {}", custom_fasta.display())));

            let out_dir = work_dir.join("outdir");
            std::fs::create_dir_all(&out_dir).unwrap();
            output_entry.set_text(&out_dir.to_string_lossy());
            json_check.set_active(false);
            fasta_check.set_active(false);
            tabular_check.set_active(true);
            xml_check.set_active(false);
            let directory_tsv = out_dir.join("dna_query_blast_dna_subject.tsv");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastQueryVsSubject] Output: {}",
                    directory_tsv.display()
                ))
            });
            assert!(
                log.contains(
                    "[BlastQueryVsSubject] SUCCESS: 2 query sequence(s), 2 hit(s), exit 0."
                )
            );
            assert_eq!(
                std::fs::read_to_string(&directory_tsv).unwrap(),
                dna_expected
            );

            query_entry.set_text(&query_fastq.to_string_lossy());
            subject_entry.set_text(&subject_fastq.to_string_lossy());
            assert_eq!(
                query_type_label.text().to_string(),
                "Detected type: DNA (FastQ)"
            );
            assert_eq!(
                subject_type_label.text().to_string(),
                "Detected type: DNA (FastQ)"
            );
            assert_eq!(program_label.text().to_string(), "Auto (blastn)");
            output_entry.set_text(&work_dir.join("fastq.tsv").to_string_lossy());
            run_button.emit_clicked();
            let fastq_tsv = work_dir.join("fastq.tsv");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastQueryVsSubject] Output: {}",
                    fastq_tsv.display()
                ))
            });
            assert_eq!(std::fs::read_to_string(&fastq_tsv).unwrap(), dna_expected);
            assert!(log.contains(&format!("query=FastQ: {}", query_fastq.display())));
            assert!(
                read_view(&result_view)
                    .contains(&format!("Query: FastQ: {}", query_fastq.display()))
            );

            query_entry.set_text(&prot_query.to_string_lossy());
            subject_entry.set_text(&prot_subject.to_string_lossy());
            assert_eq!(
                query_type_label.text().to_string(),
                "Detected type: Protein"
            );
            assert_eq!(
                subject_type_label.text().to_string(),
                "Detected type: Protein"
            );
            assert_eq!(program_label.text().to_string(), "Auto (blastp)");
            output_entry.set_text(&work_dir.join("prot.tsv").to_string_lossy());
            run_button.emit_clicked();
            let prot_tsv = work_dir.join("prot.tsv");
            wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastQueryVsSubject] Output: {}",
                    prot_tsv.display()
                ))
            });
            assert_eq!(std::fs::read_to_string(&prot_tsv).unwrap(), prot_expected);
            assert!(read_view(&result_view).contains("Program: blastp\n"));

            query_notebook.set_current_page(Some(1));
            subject_notebook.set_current_page(Some(1));
            query_view.buffer().set_text(&dna_query_text);
            subject_view.buffer().set_text(&dna_subject_text);
            assert_eq!(query_type_label.text().to_string(), "Detected type: DNA");
            assert_eq!(subject_type_label.text().to_string(), "Detected type: DNA");
            assert_eq!(program_label.text().to_string(), "Auto (blastn)");
            output_entry.set_text(&work_dir.join("paste.tsv").to_string_lossy());
            run_button.emit_clicked();
            let paste_tsv = work_dir.join("paste.tsv");
            wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastQueryVsSubject] Output: {}",
                    paste_tsv.display()
                ))
            });
            assert_eq!(std::fs::read_to_string(&paste_tsv).unwrap(), dna_expected);
            let paste_result = read_view(&result_view);
            assert!(paste_result.contains("Query: Paste\n"));
            assert!(paste_result.contains("Subject: Paste\n"));

            for (query_text, subject_text, expected_program) in [
                (">d\nACGTACGTACGT\n", ">d\nACGTACGTACGT\n", "blastn"),
                (">p\nEFILPQZX\n", ">p\nEFILPQZX\n", "blastp"),
                (">d\nACGTACGTACGT\n", ">p\nEFILPQZX\n", "blastx"),
                (">p\nEFILPQZX\n", ">d\nACGTACGTACGT\n", "tblastn"),
            ] {
                query_view.buffer().set_text(query_text);
                subject_view.buffer().set_text(subject_text);
                assert_eq!(
                    program_label.text().to_string(),
                    format!("Auto ({expected_program})")
                );
                assert!(!mode_warning_label.is_visible());
                assert!(run_button.is_sensitive());
            }

            query_view.buffer().set_text(">q\nACGT\n>p\nEFIL\n");
            subject_view.buffer().set_text(">d\nACGTACGT\n");
            assert_eq!(query_type_label.text().to_string(), "Detected type: Mixed");
            assert_eq!(program_label.text().to_string(), "Auto");
            assert!(mode_warning_label.is_visible());
            assert_eq!(
                mode_warning_label.text().to_string(),
                "Mixed protein/nucleotide sequences detected; split them into separate inputs."
            );
            assert!(mode_hint_label.text().to_string().contains("Query: Mixed"));
            assert!(!run_button.is_sensitive());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains(
                "[BlastQueryVsSubject] Error: Mixed protein/nucleotide sequences detected; split them into separate inputs."
            ));

            query_notebook.set_current_page(Some(0));
            subject_notebook.set_current_page(Some(0));
            let missing = work_dir.join("missing.fa");
            query_entry.set_text(&missing.to_string_lossy());
            subject_entry.set_text(&subject.to_string_lossy());
            assert_eq!(program_label.text().to_string(), "Auto");
            assert!(run_button.is_sensitive());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains(&format!(
                "[BlastQueryVsSubject] Error: Query file not found: {}",
                missing.display()
            )));

            query_notebook.set_current_page(Some(1));
            query_view.buffer().set_text("");
            subject_notebook.set_current_page(Some(1));
            subject_entry.set_text(&subject.to_string_lossy());
            subject_view.buffer().set_text(&dna_subject_text);
            assert!(run_button.is_sensitive());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains("[BlastQueryVsSubject] Error: Query input is empty"));

            query_notebook.set_current_page(Some(0));
            query_entry.set_text(&query.to_string_lossy());
            subject_notebook.set_current_page(Some(0));
            subject_entry.set_text(&subject.to_string_lossy());
            tabular_check.set_active(false);
            xml_check.set_active(false);
            json_check.set_active(false);
            fasta_check.set_active(false);
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains(
                "[BlastQueryVsSubject] Error: select at least one output format (Tabular, XML, JSON or Fasta extract)."
            ));

            tabular_check.set_active(true);
            evalue_entry.set_text("abc");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# BLAST Query vs Subject\n\nError:\n")
            });
            assert!(result.starts_with("# BLAST Query vs Subject\n\nError:\n"));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // BLASTXML to Table: missing input, automatic output naming,
        // explicit and directory output handling, exact table/result output
        // and malformed-XML worker errors.
        {
            let loaded = load_page_in(&["BLAST"], "BLASTXML to Table");
            super::setup(&loaded.builder, &window, "BLASTXML to Table")
                .expect("BLASTXML to Table setup should find all widgets");
            let work_dir = temp_path("blast-xml-to-table-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blast_query_vs_subject");
            let dna_xml = work_dir.join("dna.xml");
            let prot_xml = work_dir.join("prot.xml");
            std::fs::copy(fixture_dir.join("dna.xml"), &dna_xml).unwrap();
            std::fs::copy(fixture_dir.join("prot.xml"), &prot_xml).unwrap();
            let dna_expected = std::fs::read_to_string(fixture_dir.join("dna.tsv")).unwrap();
            let prot_expected = std::fs::read_to_string(fixture_dir.join("prot.tsv")).unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_xml_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_table_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains("[BlastXmlTable] Error: BLAST XML file not found: (not set)"));

            input_entry.set_text(&dna_xml.to_string_lossy());
            let default_tsv = work_dir.join("dna_blast.tsv");
            assert_eq!(
                output_entry.text().to_string(),
                default_tsv.to_string_lossy()
            );
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastXmlTable] Output: {}",
                    default_tsv.display()
                ))
            });
            assert!(log.contains(&format!(
                "[BlastXmlTable] Starting: {} (Blast+ tabular) -> {}",
                dna_xml.display(),
                default_tsv.display()
            )));
            assert!(log.contains("[BlastXmlTable] Finished: 2 row(s)."));
            assert!(log.contains(&format!(
                "[BlastXML] blast table written to {} (2 rows)",
                default_tsv.display()
            )));
            assert_eq!(std::fs::read_to_string(&default_tsv).unwrap(), dna_expected);
            let preview = crate::pages::blast_defaults::head_lines(&default_tsv, 500);
            assert_eq!(
                read_view(&result_view),
                format!(
                    "# BLASTXML to Table\nInput: {}\nFormat: BLAST tabular (outfmt 6)\nOutput: {}\nRows: 2\n\n{}",
                    dna_xml.display(),
                    default_tsv.display(),
                    preview
                )
            );
            assert!(run_button.is_sensitive());

            let custom_tsv = work_dir.join("custom.tsv");
            output_entry.set_text(&custom_tsv.to_string_lossy());
            input_entry.set_text(&prot_xml.to_string_lossy());
            assert_eq!(
                output_entry.text().to_string(),
                custom_tsv.to_string_lossy()
            );
            run_button.emit_clicked();
            wait_for_result(&log_view, |text| {
                text.contains(&format!("[BlastXmlTable] Output: {}", custom_tsv.display()))
            });
            assert_eq!(std::fs::read_to_string(&custom_tsv).unwrap(), prot_expected);

            let out_dir = work_dir.join("outdir");
            std::fs::create_dir_all(&out_dir).unwrap();
            output_entry.set_text(&out_dir.to_string_lossy());
            let fallback_tsv = work_dir.join("prot_blast.tsv");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BlastXmlTable] Output: {}",
                    fallback_tsv.display()
                ))
            });
            assert!(log.contains(&format!(
                "[BlastXmlTable] Starting: {} (Blast+ tabular) -> {}",
                prot_xml.display(),
                fallback_tsv.display()
            )));
            assert_eq!(
                std::fs::read_to_string(&fallback_tsv).unwrap(),
                prot_expected
            );

            let broken_xml = work_dir.join("broken.xml");
            std::fs::write(&broken_xml, "<BlastOutput><BlastOutput_iterations>").unwrap();
            input_entry.set_text(&broken_xml.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# BLASTXML to Table\n\nError:\n")
            });
            assert!(result.starts_with("# BLASTXML to Table\n\nError:\n"));
            assert!(read_view(&log_view).contains("[BlastXmlTable] Error:"));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Reciprocal BLAST: validation, explicit and default prefixes, exact
        // forward/reverse tables and mapping, and the no-hit failure path.
        {
            let loaded = load_page_in(&["BLAST", "BLAST GUI Wrapper"], "Reciprocal BLAST");
            super::setup(&loaded.builder, &window, "Reciprocal BLAST")
                .expect("Reciprocal BLAST setup should find all widgets");
            let work_dir = temp_path("reciprocal-blast-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/reciprocal_blast");
            let dna_query = work_dir.join("dna_query.fa");
            let dna_subject = work_dir.join("dna_subject.fa");
            let prot_query = work_dir.join("prot_query.fa");
            let prot_subject = work_dir.join("prot_subject.fa");
            std::fs::copy(fixture_dir.join("dna_query.fa"), &dna_query).unwrap();
            std::fs::copy(fixture_dir.join("dna_subject.fa"), &dna_subject).unwrap();
            std::fs::copy(fixture_dir.join("prot_query.fa"), &prot_query).unwrap();
            std::fs::copy(fixture_dir.join("prot_subject.fa"), &prot_subject).unwrap();

            let query_entry: gtk::Entry = loaded.builder.object("query_fasta_entry").unwrap();
            let subject_entry: gtk::Entry = loaded.builder.object("subject_fasta_entry").unwrap();
            let prefix_entry: gtk::Entry = loaded.builder.object("output_prefix_entry").unwrap();
            let evalue_entry: gtk::Entry = loaded.builder.object("evalue_entry").unwrap();
            let identity_entry: gtk::Entry = loaded.builder.object("min_identity_entry").unwrap();
            let coverage_entry: gtk::Entry = loaded.builder.object("min_coverage_entry").unwrap();
            let retain_entry: gtk::Entry = loaded.builder.object("retain_hits_entry").unwrap();
            let diamond_check: gtk::CheckButton =
                loaded.builder.object("use_diamond_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(evalue_entry.text().to_string(), "1 × 10⁻⁵");
            assert_eq!(identity_entry.text().to_string(), "0");
            assert_eq!(coverage_entry.text().to_string(), "0.33");
            assert_eq!(retain_entry.text().to_string(), "1");
            assert!(diamond_check.is_sensitive());
            assert!(!diamond_check.is_active());

            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains("[ReciprocalBlast] Error: query FASTA not found: (not set)"));

            query_entry.set_text(&prot_query.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(log.contains("[ReciprocalBlast] Error: subject FASTA not found: (not set)"));

            subject_entry.set_text(&prot_subject.to_string_lossy());
            let prefix = work_dir.join("case");
            let prefix_text = prefix.to_string_lossy().into_owned();
            prefix_entry.set_text(&prefix_text);
            run_button.emit_clicked();
            let forward_xml = PathBuf::from(format!(
                "{prefix_text}_prot_query.fa_vs_prot_subject.fa.xml"
            ));
            let forward_table = PathBuf::from(format!(
                "{prefix_text}_prot_query.fa_vs_prot_subject.fa.TBtools.table.xls"
            ));
            let reverse_xml = PathBuf::from(format!(
                "{prefix_text}_prot_subject.fa_vs_prot_query.fa.xml"
            ));
            let reverse_table = PathBuf::from(format!(
                "{prefix_text}_prot_subject.fa_vs_prot_query.fa.TBtools.table.xls"
            ));
            let mapping = PathBuf::from(format!(
                "{prefix_text}_prot_query.fa_and_prot_subject.fa.ID.Mapping.Result.xls"
            ));
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!("[ReciprocalBlast] Output: {}", mapping.display()))
            });
            assert!(log.contains(&format!(
                "[ReciprocalBlast] Starting: {} vs {} -> {} (BLAST)",
                prot_query.display(),
                prot_subject.display(),
                prefix_text
            )));
            assert!(
                log.contains("[ReciprocalBlast] SUCCESS: 2 query(s), 2 hit(s), 2 mapping row(s).")
            );
            assert_eq!(
                std::fs::read_to_string(&forward_table).unwrap(),
                std::fs::read_to_string(
                    fixture_dir.join("case_prot_query.fa_vs_prot_subject.fa.TBtools.table.xls")
                )
                .unwrap()
            );
            assert_eq!(
                std::fs::read_to_string(&reverse_table).unwrap(),
                std::fs::read_to_string(
                    fixture_dir.join("case_prot_subject.fa_vs_prot_query.fa.TBtools.table.xls")
                )
                .unwrap()
            );
            assert_eq!(
                std::fs::read_to_string(&mapping).unwrap(),
                std::fs::read_to_string(
                    fixture_dir
                        .join("case_prot_query.fa_and_prot_subject.fa.ID.Mapping.Result.xls")
                )
                .unwrap()
            );
            assert!(forward_xml.is_file());
            assert!(reverse_xml.is_file());
            let preview = crate::pages::blast_defaults::head_lines(&mapping, 500);
            let expected_result = format!(
                "# Reciprocal BLAST\nStatus: SUCCESS\nMode: BLAST\nQuery: {}\nSubject: {}\nOutput prefix: {prefix_text}\nQuery sequences: 2\nReciprocal hits: 2\nMapping rows: 2\n\nOutput files:\n  {}\n  {}\n  {}\n  {}\n  {}\n\nResult preview (first 500 lines of the mapping table):\n{preview}\n",
                prot_query.display(),
                prot_subject.display(),
                forward_xml.display(),
                forward_table.display(),
                reverse_xml.display(),
                reverse_table.display(),
                mapping.display()
            );
            assert_eq!(read_view(&result_view), expected_result);
            assert!(run_button.is_sensitive());

            prefix_entry.set_text("");
            query_entry.set_text(&dna_query.to_string_lossy());
            subject_entry.set_text(&dna_subject.to_string_lossy());
            run_button.emit_clicked();
            let default_prefix = work_dir.join("dna_query.reciprocal");
            let default_prefix_text = default_prefix.to_string_lossy().into_owned();
            let default_mapping = PathBuf::from(format!(
                "{default_prefix_text}_dna_query.fa_and_dna_subject.fa.ID.Mapping.Result.xls"
            ));
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[ReciprocalBlast] Output: {}",
                    default_mapping.display()
                ))
            });
            assert!(log.contains(&format!(
                "[ReciprocalBlast] Starting: {} vs {} -> {} (BLAST)",
                dna_query.display(),
                dna_subject.display(),
                default_prefix_text
            )));
            assert_eq!(
                std::fs::read_to_string(&default_mapping).unwrap(),
                std::fs::read_to_string(
                    fixture_dir.join("case_dna_query.fa_and_dna_subject.fa.ID.Mapping.Result.xls")
                )
                .unwrap()
            );

            query_entry.set_text(&prot_query.to_string_lossy());
            subject_entry.set_text(&prot_subject.to_string_lossy());
            prefix_entry.set_text(&work_dir.join("fail").to_string_lossy());
            identity_entry.set_text("1.1");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[ReciprocalBlast] FAILED: 2 query(s), 0 hit(s), 0 mapping row(s).")
            });
            assert!(
                log.contains("[ReciprocalBlast] FAILED: 2 query(s), 0 hit(s), 0 mapping row(s).")
            );
            let result = read_view(&result_view);
            assert!(result.starts_with("# Reciprocal BLAST\nStatus: FAILED\n"));
            assert!(
                result
                    .contains("No hits with high quality with minIdentity>=1.1 weightedCov>=0.33")
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // The Best ID Converter: validation, disabled DIAMOND mode, exact
        // mapping/ID-converted outputs and result text.
        {
            let loaded = load_page_in(&["BLAST", "BLAST GUI Wrapper"], "The Best ID Converter");
            super::setup(&loaded.builder, &window, "The Best ID Converter")
                .expect("The Best ID Converter setup should find all widgets");
            let work_dir = temp_path("best-id-converter-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/reciprocal_blast");
            let query = work_dir.join("prot_query.fa");
            let subject = work_dir.join("prot_subject.fa");
            std::fs::copy(fixture_dir.join("prot_query.fa"), &query).unwrap();
            std::fs::copy(fixture_dir.join("prot_subject.fa"), &subject).unwrap();

            let query_entry: gtk::Entry = loaded.builder.object("query_fasta_entry").unwrap();
            let subject_entry: gtk::Entry = loaded.builder.object("subject_fasta_entry").unwrap();
            let prefix_entry: gtk::Entry = loaded.builder.object("output_prefix_entry").unwrap();
            let diamond_check: gtk::CheckButton =
                loaded.builder.object("use_diamond_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(diamond_check.is_sensitive());
            assert!(!diamond_check.is_active());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[BestIDConverter] Error: query protein FASTA not found: (not set)")
            );

            query_entry.set_text(&query.to_string_lossy());
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[BestIDConverter] Error: subject protein FASTA not found: (not set)")
            );

            subject_entry.set_text(&subject.to_string_lossy());
            let prefix = work_dir.join("bestid_prot");
            let prefix_text = prefix.to_string_lossy().into_owned();
            prefix_entry.set_text(&prefix_text);
            run_button.emit_clicked();
            let id_converted = PathBuf::from(format!("{prefix_text}.IDconverted.Result.xls"));
            let mapping = PathBuf::from(format!(
                "{prefix_text}_prot_query.fa_and_prot_subject.fa.ID.Mapping.Result.xls"
            ));
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[BestIDConverter] Output: {}",
                    id_converted.display()
                ))
            });
            assert!(log.contains(&format!(
                "[BestIDConverter] Starting: {} vs {} -> {prefix_text}",
                query.display(),
                subject.display()
            )));
            assert!(log.contains("[BestIDConverter] Finished: 2 row(s)."));
            assert_eq!(
                std::fs::read_to_string(&id_converted).unwrap(),
                std::fs::read_to_string(fixture_dir.join("bestid_prot.IDconverted.Result.xls"))
                    .unwrap()
            );
            assert_eq!(
                std::fs::read_to_string(&mapping).unwrap(),
                std::fs::read_to_string(
                    fixture_dir.join(
                        "bestid_prot_prot_query.fa_and_prot_subject.fa.ID.Mapping.Result.xls"
                    )
                )
                .unwrap()
            );
            let preview = crate::pages::blast_defaults::head_lines(&id_converted, 500);
            assert_eq!(
                read_view(&result_view),
                format!(
                    "# The Best ID Converter\nQuery: {}\nSubject: {}\nMode: BLAST\nOutput prefix: {prefix_text}\nReciprocal hits: 2\n\nOutput files:\n  {}\n\nResult preview (first 500 lines):\n{preview}\n  {}\n",
                    query.display(),
                    subject.display(),
                    id_converted.display(),
                    mapping.display()
                )
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Regions Between Two Genomes: validation, default e-value, blastn
        // and tblastx runs, explicit/default output paths, exact result text
        // and worker errors.
        {
            let loaded = load_page_in(
                &["BLAST", "BLAST GUI Wrapper"],
                "Regions Between Two Genomes",
            );
            super::setup(&loaded.builder, &window, "Regions Between Two Genomes")
                .expect("Regions Between Two Genomes setup should find all widgets");
            let work_dir = temp_path("regions-between-two-genomes-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/regions_between_two_genomes");
            let genome_a = work_dir.join("genome_a.fa");
            let genome_b = work_dir.join("genome_b.fa");
            let regions = work_dir.join("regions.tsv");
            std::fs::copy(fixture_dir.join("genome_a.fa"), &genome_a).unwrap();
            std::fs::copy(fixture_dir.join("genome_b.fa"), &genome_b).unwrap();
            std::fs::copy(fixture_dir.join("regions.tsv"), &regions).unwrap();
            let blastn_expected =
                std::fs::read_to_string(fixture_dir.join("regions_blastn.tsv")).unwrap();
            let tblastx_expected =
                std::fs::read_to_string(fixture_dir.join("regions_tblastx.tsv")).unwrap();
            let genome_a_text = genome_a.to_string_lossy().into_owned();
            let genome_b_text = genome_b.to_string_lossy().into_owned();
            let regions_text = regions.to_string_lossy().into_owned();

            let genome_a_entry: gtk::Entry = loaded.builder.object("genome_a_entry").unwrap();
            let genome_b_entry: gtk::Entry = loaded.builder.object("genome_b_entry").unwrap();
            let region_entry: gtk::Entry = loaded.builder.object("region_info_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_tab6_entry").unwrap();
            let blast_combo: gtk::ComboBoxText = loaded.builder.object("blast_type_combo").unwrap();
            let evalue_entry: gtk::Entry = loaded.builder.object("evalue_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(evalue_entry.text().to_string(), "1 × 10⁻⁵");
            assert_eq!(blast_combo.active_id().as_deref(), Some("blastn"));

            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[GenomeRegions] Error: genome A file not found: (not set)")
            );
            genome_a_entry.set_text(&genome_a_text);
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[GenomeRegions] Error: genome B file not found: (not set)")
            );
            genome_b_entry.set_text(&genome_b_text);
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[GenomeRegions] Error: region info file not found: (not set)")
            );

            region_entry.set_text(&regions_text);
            let blastn_out = work_dir.join("regions_blastn.tsv");
            output_entry.set_text(&blastn_out.to_string_lossy());
            run_button.emit_clicked();
            let blastn_result = wait_for_result(&result_view, |text| text.contains("Rows: 3\n"));
            assert_eq!(
                std::fs::read_to_string(&blastn_out).unwrap(),
                blastn_expected
            );
            let blastn_log = read_view(&log_view);
            assert!(blastn_log.contains(&format!(
                "[GenomeRegions] Starting: blastn {genome_a_text} vs {genome_b_text} -> {}",
                blastn_out.display()
            )));
            assert!(blastn_log.contains("[GenomeRegions] Finished: 4 region(s), 3 row(s)."));
            assert!(
                blastn_log.contains(&format!("[GenomeRegions] Output: {}", blastn_out.display()))
            );
            let preview = crate::pages::blast_defaults::head_lines(&blastn_out, 500);
            assert_eq!(
                blastn_result,
                format!(
                    "# Regions Between Two Genomes\nGenome A: {genome_a_text}\nGenome B: {genome_b_text}\nRegion info: {regions_text}\nProgram: blastn\nOutput table: {}\nRegions: 4\nRows: 3\n\nResult preview (first 500 lines):\n{preview}\n",
                    blastn_out.display()
                )
            );
            assert!(run_button.is_sensitive());

            blast_combo.set_active_id(Some("tblastx"));
            output_entry.set_text("");
            run_button.emit_clicked();
            let tblastx_out = work_dir.join("genome_a.regions.blast.txt");
            let tblastx_result = wait_for_result(&result_view, |text| text.contains("Rows: 18\n"));
            assert_eq!(
                std::fs::read_to_string(&tblastx_out).unwrap(),
                tblastx_expected
            );
            let tblastx_log = read_view(&log_view);
            assert!(tblastx_log.contains(&format!(
                "[GenomeRegions] Starting: tblastx {genome_a_text} vs {genome_b_text} -> {}",
                tblastx_out.display()
            )));
            assert!(tblastx_log.contains("[GenomeRegions] Finished: 4 region(s), 18 row(s)."));
            let preview = crate::pages::blast_defaults::head_lines(&tblastx_out, 500);
            assert_eq!(
                tblastx_result,
                format!(
                    "# Regions Between Two Genomes\nGenome A: {genome_a_text}\nGenome B: {genome_b_text}\nRegion info: {regions_text}\nProgram: tblastx\nOutput table: {}\nRegions: 4\nRows: 18\n\nResult preview (first 500 lines):\n{preview}\n",
                    tblastx_out.display()
                )
            );
            assert!(run_button.is_sensitive());

            let bad_regions = work_dir.join("bad.tsv");
            std::fs::write(&bad_regions, "chrX\t0\t10\tchrB1\t0\t10\n").unwrap();
            region_entry.set_text(&bad_regions.to_string_lossy());
            output_entry.set_text(&work_dir.join("bad.tsv.out").to_string_lossy());
            blast_combo.set_active_id(Some("blastn"));
            run_button.emit_clicked();
            let error_result = wait_for_result(&result_view, |text| {
                text.starts_with("# Regions Between Two Genomes\n\nError:\n")
            });
            assert_eq!(
                error_result,
                "# Regions Between Two Genomes\n\nError:\nRegion sequence not found in genome A: chrX 0 10\n"
            );
            assert!(read_view(&log_view).contains(
                "[GenomeRegions] Error: Region sequence not found in genome A: chrX 0 10"
            ));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Quick Protein Anno: validation, default output, summary table,
        // intermediate XML and invalid-hit errors.
        {
            let loaded = load_page_in(&["BLAST", "BLAST GUI Wrapper"], "Quick Protein Anno");
            super::setup(&loaded.builder, &window, "Quick Protein Anno")
                .expect("Quick Protein Anno setup should find all widgets");
            let work_dir = temp_path("quick-protein-anno-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/quick_protein_anno");
            let query = work_dir.join("prot_query.fa");
            let subject = work_dir.join("prot_subject.fa");
            std::fs::copy(fixture_dir.join("prot_query.fa"), &query).unwrap();
            std::fs::copy(fixture_dir.join("prot_subject.fa"), &subject).unwrap();
            let expected = std::fs::read_to_string(fixture_dir.join("quick_protein.tsv")).unwrap();
            let query_text = query.to_string_lossy().into_owned();
            let subject_text = subject.to_string_lossy().into_owned();
            let out = work_dir.join("prot_query.proteinAnno.xls");

            let db_entry: gtk::Entry = loaded.builder.object("db_entry").unwrap();
            let protein_entry: gtk::Entry = loaded.builder.object("protein_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_table_entry").unwrap();
            let hits_spin: gtk::SpinButton = loaded.builder.object("hits_spin").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(hits_spin.value(), 20.0);
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[QuickProteinAnno] Error: database file not found: (not set)")
            );
            db_entry.set_text(&subject_text);
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[QuickProteinAnno] Error: protein file not found: (not set)")
            );
            protein_entry.set_text(&query_text);
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Rows: 2\nHits: 20"));
            assert_eq!(std::fs::read_to_string(&out).unwrap(), expected);
            let xml = work_dir.join("prot_query.proteinAnno.xls.xml");
            assert!(xml.is_file());
            assert!(
                std::fs::read_to_string(&xml)
                    .unwrap()
                    .contains("<BlastOutput_program>blastp</BlastOutput_program>")
            );
            let log = read_view(&log_view);
            assert!(log.contains(&format!(
                "[QuickProteinAnno] Starting: {query_text} vs {subject_text} -> {}",
                out.display()
            )));
            assert!(log.contains("[QuickProteinAnno] Aligning "));
            assert!(log.contains("[QuickProteinAnno] Building the summary table"));
            assert!(log.contains("[QuickProteinAnno] Finished: 2 row(s)."));
            assert!(log.contains(&format!(
                "[BlastXML] summary table written to {} (2 rows)",
                out.display()
            )));
            let preview = crate::pages::blast_defaults::head_lines(&out, 500);
            assert_eq!(
                result,
                format!(
                    "# Quick Protein Anno\nDatabase: {subject_text}\nProtein FASTA: {query_text}\nOutput table: {}\nRows: 2\nHits: 20\n\nResult preview (first 500 lines):\n{preview}",
                    out.display()
                )
            );
            assert!(run_button.is_sensitive());

            hits_spin.set_value(0.0);
            run_button.emit_clicked();
            let error = wait_for_result(&result_view, |text| {
                text.starts_with("# Quick Protein Anno\n\nError:\n")
            });
            assert_eq!(
                error,
                "# Quick Protein Anno\n\nError:\nhits must be greater than 0\n"
            );
            assert!(
                read_view(&log_view)
                    .contains("[QuickProteinAnno] Error: hits must be greater than 0")
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Quick Gene Family Identification: validation, disabled DIAMOND
        // mode, auto-fill, cache files, exact outputs and result text.
        {
            let loaded = load_page_in(
                &["BLAST", "BLAST GUI Wrapper"],
                "Quick Gene Family Identification",
            );
            super::setup(&loaded.builder, &window, "Quick Gene Family Identification")
                .expect("Quick Gene Family Identification setup should find all widgets");
            let work_dir = temp_path("quick-gene-family-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/quick_gene_family");
            let query = work_dir.join("query.fa");
            let db = work_dir.join("db.fa");
            let family = work_dir.join("family_ids.txt");
            std::fs::copy(fixture_dir.join("query.fa"), &query).unwrap();
            std::fs::copy(fixture_dir.join("db.fa"), &db).unwrap();
            std::fs::copy(fixture_dir.join("family_ids.txt"), &family).unwrap();
            let query_text = query.to_string_lossy().into_owned();
            let db_text = db.to_string_lossy().into_owned();
            let family_text = family.to_string_lossy().into_owned();
            let prefix = work_dir.join("query.geneFamily");
            let id_set = work_dir.join("query.geneFamily.final.IDset.txt");
            let seq_file = work_dir.join("query.geneFamily.final.Seq.fasta");
            let q2s = work_dir.join("query.geneFamily.q2s.tab.xls");

            let query_entry: gtk::Entry = loaded.builder.object("query_entry").unwrap();
            let db_entry: gtk::Entry = loaded.builder.object("db_entry").unwrap();
            let family_entry: gtk::Entry = loaded.builder.object("family_ids_entry").unwrap();
            let prefix_entry: gtk::Entry = loaded.builder.object("output_prefix_entry").unwrap();
            let autofill_spin: gtk::SpinButton = loaded.builder.object("autofill_spin").unwrap();
            let diamond_check: gtk::CheckButton =
                loaded.builder.object("use_diamond_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(autofill_spin.value(), 2.0);
            assert!(!diamond_check.is_active());
            assert!(diamond_check.is_sensitive());
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[QuickGeneFamily] Error: query file not found: (not set)")
            );
            query_entry.set_text(&query_text);
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[QuickGeneFamily] Error: reference file not found: (not set)")
            );
            db_entry.set_text(&db_text);
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[QuickGeneFamily] Error: family ID list file not found: (not set)")
            );

            family_entry.set_text(&family_text);
            prefix_entry.set_text("");
            autofill_spin.set_value(1.0);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Family members: 2\n"));
            assert_eq!(
                std::fs::read_to_string(&q2s).unwrap(),
                std::fs::read_to_string(fixture_dir.join("out.q2s.tab.xls")).unwrap()
            );
            assert_eq!(
                std::fs::read_to_string(&id_set).unwrap(),
                std::fs::read_to_string(fixture_dir.join("out.final.IDset.txt")).unwrap()
            );
            assert_eq!(
                std::fs::read_to_string(&seq_file).unwrap(),
                std::fs::read_to_string(fixture_dir.join("out.final.Seq.fasta")).unwrap()
            );
            assert_eq!(
                std::fs::read(work_dir.join("db.fa.s2s")).unwrap(),
                std::fs::read(fixture_dir.join("db.fa.s2s")).unwrap()
            );
            assert!(work_dir.join("db.fa.s2s.finished").is_file());
            for name in [
                "db.fa.TBtools.fa",
                "db.fa.TBtools.fa.fai",
                "query.fa.TBtools.fa",
                "query.fa.TBtools.fa.fai",
            ] {
                assert_eq!(
                    std::fs::read(work_dir.join(name)).unwrap(),
                    std::fs::read(fixture_dir.join(name)).unwrap(),
                    "mismatch for {name}"
                );
            }
            let log = read_view(&log_view);
            assert!(log.contains(&format!(
                "[QuickGeneFamily] Starting: {query_text} vs {db_text} -> {}",
                prefix.display()
            )));
            assert!(log.contains("Min Target Protein Sim:94.59"));
            assert!(log.contains("Add New ID to Target Family:outC"));
            assert!(log.contains("[QuickGeneFamily] Finished: 2 family member(s)."));
            assert!(log.contains(&format!("[QuickGeneFamily] Output: {}", id_set.display())));
            assert!(log.contains(&format!("[QuickGeneFamily] Output: {}", seq_file.display())));
            assert!(log.contains(&format!("[QuickGeneFamily] Output: {}", q2s.display())));
            let preview = crate::pages::blast_defaults::head_lines(&q2s, 500);
            assert_eq!(
                result,
                format!(
                    "# Quick Gene Family Identification\nQuery: {query_text}\nReference: {db_text}\nFamily ID list: {family_text}\nMode: BLASTP\nAuto-fill iterations: 1\nFamily members: 2\nIDs: outC, famA\n\nOutput files:\n  {}\n  {}\n  {}\n\nResult preview (first 500 lines):\n{preview}\n",
                    id_set.display(),
                    seq_file.display(),
                    q2s.display()
                )
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // e-Genome Walking / e-RACE: validation, default database/output
        // paths, FASTA header stripping, exact result text and worker errors.
        {
            let loaded = load_page_in(
                &["BLAST", "BLAST GUI Wrapper"],
                "e-Genome Walking or e-Race",
            );
            super::setup(&loaded.builder, &window, "e-Genome Walking or e-Race")
                .expect("e-Genome Walking setup should find all widgets");
            let work_dir = temp_path("e-genome-walking-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/e_genome_walking");
            let reads = work_dir.join("reads.fa");
            std::fs::copy(fixture_dir.join("reads.fa"), &reads).unwrap();
            let seed = std::fs::read_to_string(fixture_dir.join("seed.txt"))
                .unwrap()
                .trim()
                .to_string();
            let expected = std::fs::read_to_string(fixture_dir.join("extended.fa")).unwrap();
            let reads_text = reads.to_string_lossy().into_owned();
            let out = work_dir.join("extended_sequence.fa");
            let db_dir = work_dir.join("reads.walkDB");

            let reads_entry: gtk::Entry = loaded.builder.object("reads_entry").unwrap();
            let input_view: gtk::TextView = loaded.builder.object("input_seq_textview").unwrap();
            let hook_spin: gtk::SpinButton = loaded.builder.object("hook_spin").unwrap();
            let min_ext_spin: gtk::SpinButton = loaded.builder.object("min_ext_spin").unwrap();
            let max_start_spin: gtk::SpinButton = loaded.builder.object("max_start_spin").unwrap();
            let evalue_entry: gtk::Entry = loaded.builder.object("evalue_entry").unwrap();
            let identity_entry: gtk::Entry = loaded.builder.object("identity_entry").unwrap();
            let coverage_entry: gtk::Entry = loaded.builder.object("coverage_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(hook_spin.value(), 50.0);
            assert_eq!(min_ext_spin.value(), 5.0);
            assert_eq!(max_start_spin.value(), 5.0);
            assert_eq!(evalue_entry.text().to_string(), "1 × 10³");
            assert_eq!(identity_entry.text().to_string(), "90");
            assert_eq!(coverage_entry.text().to_string(), "0.1");

            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[Walking] Error: reads file not found: (not set)")
            );
            reads_entry.set_text(&reads_text);
            run_button.emit_clicked();
            assert!(read_view(&log_view).contains("[Walking] Error: the input sequence is empty."));

            input_view.buffer().set_text(&format!(">seed\n{seed}\n"));
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Steps: 3\n"));
            assert_eq!(std::fs::read_to_string(&out).unwrap(), expected);
            assert!(db_dir.join("reads.fa.nhr").is_file());
            let log = read_view(&log_view);
            assert!(log.contains(&format!("[Walking] Starting: seed 60 bp from {reads_text}")));
            assert!(log.contains("[Walking] Building BLAST database from reads..."));
            for step in [
                "[Walking] Step 1: +15 bp from R1 (total 75 bp)",
                "[Walking] Step 2: +15 bp from R2 (total 90 bp)",
                "[Walking] Step 3: +10 bp from R3 (total 100 bp)",
                "[Walking] Step 4: no extension found; done.",
            ] {
                assert!(log.contains(step), "missing step log: {step}");
            }
            assert!(log.contains("[Walking] Finished: 3 step(s), +40 bp."));
            assert!(log.contains(&format!("[Walking] Output: {}", out.display())));
            let sequence_lines = expected.lines().skip(1).collect::<Vec<_>>().join("\n");
            let preview = crate::pages::blast_defaults::head_lines(&out, 500);
            assert_eq!(
                result,
                format!(
                    "# e-Genome Walking / e-RACE\nReads: {reads_text}\nSeed length: 60\nFinal length: 100\nExtension: +40 bp\nSteps: 3\nOutput: {}\n\nSteps:\n  1: R1 +15 bp (bitscore 93.5)\n  2: R2 +15 bp (bitscore 93.5)\n  3: R3 +10 bp (bitscore 93.5)\n\nFinal sequence:\n{sequence_lines}\n\nResult preview (first 500 lines):\n{preview}\n",
                    out.display()
                )
            );
            assert!(run_button.is_sensitive());

            identity_entry.set_text("abc");
            run_button.emit_clicked();
            let error = wait_for_result(&result_view, |text| {
                text.starts_with("# e-Genome Walking\n\nError:\n")
            });
            assert_eq!(
                error,
                "# e-Genome Walking\n\nError:\ncould not convert string to float: 'abc'\n"
            );
            assert!(
                read_view(&log_view)
                    .contains("[Walking] Error: could not convert string to float: 'abc'")
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // BLASTXML Visualization: auto-filled output names, suffix preview,
        // format selection, limit validation, merged/separate outputs, manual
        // suffix stripping, exact result text and worker errors.
        {
            let loaded = load_page_in(&["BLAST", "BLASTXML Visualization"], "Alignment View");
            super::setup(&loaded.builder, &window, "Alignment View")
                .expect("Alignment View setup should find all widgets");
            let work_dir = temp_path("blastxml-alignment-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blast_xml_plots");
            let xml = work_dir.join("multi.xml");
            std::fs::copy(fixture_dir.join("multi.xml"), &xml).unwrap();
            let base = work_dir.join("multi_alignment");
            let separate_dir = work_dir.join("multi_alignment_separated");
            let input_entry: gtk::Entry = loaded.builder.object("input_xml_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let suffix_label: gtk::Label = loaded.builder.object("output_suffix_label").unwrap();
            let hits_entry: gtk::Entry = loaded.builder.object("hits_per_query_entry").unwrap();
            let max_hsps_entry: gtk::Entry =
                loaded.builder.object("max_hsps_per_hit_entry").unwrap();
            let png_check: gtk::CheckButton = loaded.builder.object("outfmt_png_check").unwrap();
            let svg_check: gtk::CheckButton = loaded.builder.object("outfmt_svg_check").unwrap();
            let separate_check: gtk::CheckButton = loaded.builder.object("separate_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&xml.to_string_lossy());
            assert_eq!(output_entry.text().to_string(), base.to_string_lossy());
            assert_eq!(
                suffix_label.label().to_string(),
                "<span foreground=\"#3584e4\">.png</span>"
            );
            svg_check.set_active(true);
            assert_eq!(
                suffix_label.label().to_string(),
                "<span foreground=\"#3584e4\">.png .svg</span>"
            );
            separate_check.set_active(true);
            hits_entry.set_text("1");
            max_hsps_entry.set_text("1");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("Separated files saved to:") && text.ends_with('\n')
            });
            let expected = format!(
                "# BLASTXML Visualization\nInput: {}\nOutput formats: PNG, SVG\nHits per query: 1\nMax HSPs per hit: 1\nOutput: {}.png\nOutput: {}.svg\nSeparated files: {}_separated (2 set(s))\n\nMerged figure saved to:\n  {}.png\n  {}.svg\nSeparated files saved to:\n  {}_separated\n",
                xml.display(),
                base.display(),
                base.display(),
                base.display(),
                base.display(),
                base.display(),
                base.display(),
            );
            assert_eq!(result, expected);
            assert!(base.with_extension("png").is_file());
            assert!(base.with_extension("svg").is_file());
            assert!(separate_dir.join("q001_q1__t001_subject.png").is_file());
            assert!(separate_dir.join("q002_q2__t001_subject.svg").is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[AlignmentView] Starting: {} -> {}.png, {}.svg",
                    xml.display(),
                    base.display(),
                    base.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[BlastViz] Alignment figure written for 1 hit(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[AlignmentView] Separated files: {} (2 set(s))",
                    separate_dir.display()
                )),
                "{log:?}"
            );

            png_check.set_active(false);
            svg_check.set_active(false);
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("select at least one output format (PNG, SVG or PDF)")
            });
            assert!(
                log.contains(
                    "[AlignmentView] Error: select at least one output format (PNG, SVG or PDF)."
                ),
                "{log:?}"
            );
            png_check.set_active(true);
            hits_entry.set_text("-1");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Hits per query must be a non-negative integer")
            });
            assert!(
                log.contains(
                    "[AlignmentView] Error: Hits per query must be a non-negative integer."
                ),
                "{log:?}"
            );

            hits_entry.set_text("0");
            max_hsps_entry.set_text("0");
            separate_check.set_active(false);
            let empty_xml = work_dir.join("empty.xml");
            std::fs::write(&empty_xml, "<BlastOutput></BlastOutput>").unwrap();
            input_entry.set_text(&empty_xml.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error:"));
            assert_eq!(
                result,
                "# BLASTXML Visualization\n\nError:\nThe BLAST XML contains no Iteration records.\n"
            );
            assert!(
                read_view(&log_view).contains(
                    "[AlignmentView] Error: The BLAST XML contains no Iteration records."
                )
            );
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Dot-plot: default output, exact result text, and a manually typed
        // image suffix being stripped from the base name.
        {
            let loaded = load_page_in(&["BLAST", "BLASTXML Visualization"], "Dot-plot");
            super::setup(&loaded.builder, &window, "Dot-plot")
                .expect("Dot-plot setup should find all widgets");
            let work_dir = temp_path("blastxml-dot-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blast_xml_plots");
            let xml = work_dir.join("multi.xml");
            std::fs::copy(fixture_dir.join("multi.xml"), &xml).unwrap();
            let base = work_dir.join("multi_plot");
            let input_entry: gtk::Entry = loaded.builder.object("input_xml_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let hits_entry: gtk::Entry = loaded.builder.object("hits_per_query_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&xml.to_string_lossy());
            assert_eq!(output_entry.text().to_string(), base.to_string_lossy());
            hits_entry.set_text("1");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("Merged figure saved to:")
            });
            let expected = format!(
                "# BLASTXML Visualization\nInput: {}\nOutput formats: PNG\nHits per query: 1\nOutput: {}.png\n\nMerged figure saved to:\n  {}.png\n",
                xml.display(),
                base.display(),
                base.display(),
            );
            assert_eq!(result, expected);
            assert!(base.with_extension("png").is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains("[BlastViz] Dot-plot written for 1 hit(s)"),
                "{log:?}"
            );
            assert!(log.contains("[DotPlot] Output:"), "{log:?}");

            let custom_base = work_dir.join("custom");
            output_entry.set_text(&format!("{}.svg", custom_base.display()));
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains(&format!("Output: {}.png", custom_base.display()))
            });
            let expected = format!(
                "# BLASTXML Visualization\nInput: {}\nOutput formats: PNG\nHits per query: 1\nOutput: {}.png\n\nMerged figure saved to:\n  {}.png\n",
                xml.display(),
                custom_base.display(),
                custom_base.display(),
            );
            assert_eq!(result, expected);
            assert!(custom_base.with_extension("png").is_file());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Imitate NCBI-Web Plot and Pileup Graph: no Query/Hit filter widgets,
        // no limit rows except Pileup's Hits per query, and query-mode
        // separated files for Pileup.
        {
            let loaded = load_page_in(
                &["BLAST", "BLASTXML Visualization"],
                "Imitate NCBI-Web Plot",
            );
            super::setup(&loaded.builder, &window, "Imitate NCBI-Web Plot")
                .expect("Imitate NCBI-Web Plot setup should find all widgets");
            let work_dir = temp_path("blastxml-ncbi-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blast_xml_plots");
            let xml = work_dir.join("multi.xml");
            std::fs::copy(fixture_dir.join("multi.xml"), &xml).unwrap();
            let base = work_dir.join("multi_plot");
            let input_entry: gtk::Entry = loaded.builder.object("input_xml_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&xml.to_string_lossy());
            assert_eq!(output_entry.text().to_string(), base.to_string_lossy());
            assert!(
                loaded
                    .builder
                    .object::<gtk::Widget>("query_entry")
                    .is_none()
            );
            assert!(loaded.builder.object::<gtk::Widget>("hit_entry").is_none());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("Merged figure saved to:")
            });
            let expected = format!(
                "# BLASTXML Visualization\nInput: {}\nOutput formats: PNG\nOutput: {}.png\n\nMerged figure saved to:\n  {}.png\n",
                xml.display(),
                base.display(),
                base.display(),
            );
            assert_eq!(result, expected);
            assert!(base.with_extension("png").is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[ImitateNCBIWeb] Output:"), "{log:?}");
            assert!(
                log.contains("[BlastViz] Alignment summary written:"),
                "{log:?}"
            );
            let _ = std::fs::remove_dir_all(work_dir);
        }
        {
            let loaded = load_page_in(&["BLAST", "BLASTXML Visualization"], "Pileup Graph");
            super::setup(&loaded.builder, &window, "Pileup Graph")
                .expect("Pileup Graph setup should find all widgets");
            let work_dir = temp_path("blastxml-pileup-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/blast_xml_plots");
            let xml = work_dir.join("multi.xml");
            std::fs::copy(fixture_dir.join("multi.xml"), &xml).unwrap();
            let base = work_dir.join("multi_plot");
            let separate_dir = work_dir.join("multi_plot_separated");
            let input_entry: gtk::Entry = loaded.builder.object("input_xml_entry").unwrap();
            let hits_entry: gtk::Entry = loaded.builder.object("hits_per_query_entry").unwrap();
            let separate_check: gtk::CheckButton = loaded.builder.object("separate_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert!(
                loaded
                    .builder
                    .object::<gtk::Widget>("max_hsps_per_hit_entry")
                    .is_none()
            );

            input_entry.set_text(&xml.to_string_lossy());
            hits_entry.set_text("2");
            separate_check.set_active(true);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("Separated files saved to:") && text.ends_with('\n')
            });
            let expected = format!(
                "# BLASTXML Visualization\nInput: {}\nOutput formats: PNG\nHits per query: 2\nOutput: {}.png\nSeparated files: {}_separated (2 set(s))\n\nMerged figure saved to:\n  {}.png\nSeparated files saved to:\n  {}_separated\n",
                xml.display(),
                base.display(),
                base.display(),
                base.display(),
                base.display(),
            );
            assert_eq!(result, expected);
            assert!(base.with_extension("png").is_file());
            assert!(separate_dir.join("q001_q1.png").is_file());
            assert!(separate_dir.join("q002_q2.png").is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[PileupGraph] Output:"), "{log:?}");
            assert!(
                log.contains("[BlastViz] Pileup graph written for 2 hit(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[PileupGraph] Separated files: {} (2 set(s))",
                    separate_dir.display()
                )),
                "{log:?}"
            );
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Remote BLAST (via Web): initial mode state, FASTA type detection,
        // automatic program/database fixing, mode locking, output checks, and
        // a stubbed NCBI task run with live logs, result preview, duplicate
        // output refusal and task removal.
        {
            let loaded = load_page_in(&["BLAST", "BLAST GUI Wrapper"], "Remote BLAST (via Web)");
            super::setup(&loaded.builder, &window, "Remote BLAST (via Web)")
                .expect("Remote BLAST setup should find all widgets");
            let work_dir = temp_path("remote-blast-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/remote_blast");
            let dna = std::fs::read_to_string(fixture_dir.join("query.fa")).unwrap();
            let protein = std::fs::read_to_string(fixture_dir.join("protein.fa")).unwrap();
            let input_view: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let program_combo: gtk::ComboBoxText = loaded.builder.object("program_combo").unwrap();
            let database_combo: gtk::ComboBoxText =
                loaded.builder.object("database_combo").unwrap();
            let mode_query_label: gtk::Label = loaded.builder.object("mode_query_label").unwrap();
            let mode_program_label: gtk::Label =
                loaded.builder.object("mode_program_label").unwrap();
            let mode_database_label: gtk::Label =
                loaded.builder.object("mode_database_label").unwrap();
            let mode_warning_label: gtk::Label =
                loaded.builder.object("mode_warning_label").unwrap();
            let task_count_label: gtk::Label = loaded.builder.object("task_count_label").unwrap();
            let notebook: gtk::Notebook = loaded.builder.object("output_notebook").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let remove_finished_button: gtk::Button =
                loaded.builder.object("remove_finished_btn").unwrap();
            let remove_queued_button: gtk::Button =
                loaded.builder.object("remove_queued_btn").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            let current_program = || {
                program_combo
                    .active_id()
                    .map(|value| value.to_string())
                    .unwrap_or_default()
            };
            let current_database = || {
                database_combo
                    .active_id()
                    .map(|value| value.to_string())
                    .unwrap_or_default()
            };
            assert_eq!(mode_query_label.text().to_string(), "—");
            assert_eq!(mode_program_label.text().to_string(), "blastn");
            assert_eq!(mode_database_label.text().to_string(), "Nucleotide (nt)");
            assert!(mode_warning_label.is_visible());
            assert_eq!(
                mode_warning_label.text().to_string(),
                "Paste or load a FASTA sequence."
            );
            assert!(!run_button.is_sensitive());

            input_view.buffer().set_text(&protein);
            assert!(
                wait_until(|| {
                    mode_query_label.text().to_string() == "Protein"
                        && current_program() == "blastp"
                        && current_database() == "nr"
                }),
                "protein detection did not auto-select blastp/nr"
            );
            assert!(!mode_warning_label.is_visible());
            assert!(run_button.is_sensitive());
            program_combo.set_active_id(Some("blastn"));
            assert_eq!(
                mode_warning_label.text().to_string(),
                "Protein query: use blastp with nr, or tblastn with nt."
            );
            assert!(mode_warning_label.is_visible());
            assert!(!run_button.is_sensitive());
            program_combo.set_active_id(Some("blastp"));
            assert!(!mode_warning_label.is_visible());
            assert!(run_button.is_sensitive());

            input_view.buffer().set_text(">p\nMKTAYIAK\n>d\nACGT\n");
            assert!(
                wait_until(|| mode_query_label.text().to_string() == "Mixed"),
                "mixed input was not detected"
            );
            assert_eq!(
                mode_warning_label.text().to_string(),
                "Mixed protein/nucleotide records detected; submit the protein records and the nucleotide records as separate tasks."
            );
            assert!(!run_button.is_sensitive());

            input_view.buffer().set_text(&dna);
            assert!(
                wait_until(|| {
                    mode_query_label.text().to_string() == "DNA"
                        && current_program() == "blastn"
                        && current_database() == "nt"
                }),
                "DNA detection did not auto-select blastn/nt"
            );
            assert!(!mode_warning_label.is_visible());
            assert!(run_button.is_sensitive());

            let missing_dir = work_dir.join("missing");
            let missing_output = missing_dir.join("out.txt");
            output_entry.set_text(&missing_output.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Output directory does not exist:")
            });
            assert!(
                log.contains(&format!(
                    "[RemoteBlast] Output directory does not exist: {}",
                    missing_dir.display()
                )),
                "{log:?}"
            );
            assert_eq!(notebook.current_page(), Some(1));
            assert_eq!(read_view(&result_view), "");
            assert_eq!(task_count_label.text().to_string(), "No submitted tasks");

            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;

                let stub = work_dir.join("curl-stub");
                let marker = work_dir.join("slow-marker");
                let stub_script = format!(
                    "#!/bin/sh\nurl=\"\"\nfor arg in \"$@\"; do\n  url=\"$arg\"\ndone\ncase \"$url\" in\n  *CMD=Put*)\n    if [ -f '{}' ]; then sleep 3; rm -f '{}'; fi\n    printf 'RID = TEST123\\n' ;;\n  *FORMAT_OBJECT=SearchInfo*) printf 'Status=READY\\n' ;;\n  *FORMAT_OBJECT=Alignment*) printf 'RESULT_FOR_TEST' ;;\n  *) printf 'unexpected\\n' >&2; exit 1 ;;\nesac\n",
                    marker.display(),
                    marker.display(),
                );
                std::fs::write(&stub, stub_script).unwrap();
                std::fs::set_permissions(&stub, std::fs::Permissions::from_mode(0o755)).unwrap();
                let _env_guard = TestEnvGuard::set("GNTOOLS_REMOTE_BLAST_CURL", stub.as_os_str());
                let output = work_dir.join("result.txt");
                output_entry.set_text(&output.to_string_lossy());
                run_button.emit_clicked();
                let result =
                    wait_for_result(&result_view, |text| text.contains("Status: finished"));
                let expected = format!(
                    "# Task 1: query1 +1 more\nStatus: finished\nOutput file: {}\nLocal path: {}\nRecords: 2\nSucceeded: 2\nFailed: 0\n\nResult preview (first 500 lines):\nRESULT_FOR_TEST\nRESULT_FOR_TEST\n",
                    gio::File::for_path(&output).uri(),
                    output.display(),
                );
                assert_eq!(
                    result,
                    expected,
                    "log={:?} task_count={:?}",
                    read_view(&log_view),
                    task_count_label.text().to_string()
                );
                assert_eq!(
                    std::fs::read_to_string(&output).unwrap(),
                    "RESULT_FOR_TEST\nRESULT_FOR_TEST\n"
                );
                assert!(
                    std::fs::read_to_string(work_dir.join("result.txt.log"))
                        .unwrap()
                        .is_empty()
                );
                assert_eq!(
                    task_count_label.text().to_string(),
                    "1 task(s) · 0 running · 0 queued"
                );
                assert!(remove_finished_button.is_sensitive());
                assert!(!remove_queued_button.is_sensitive());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[RemoteBlast] 1/2 query1 (12 bp) -> blastn/nt"),
                    "{log:?}"
                );
                assert!(
                    log.contains("[RemoteBlast] 2/2 query2 (16 bp) -> blastn/nt"),
                    "{log:?}"
                );
                assert!(log.contains("[RemoteBlast] RID TEST123"), "{log:?}");
                assert!(
                    log.contains(
                        "[RemoteBlast] Check status: https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=TEST123"
                    ),
                    "{log:?}"
                );
                assert!(
                    log.contains("[RemoteBlast] Finished: 2 result(s), 0 failure(s)."),
                    "{log:?}"
                );

                run_button.emit_clicked();
                let log = wait_for_result(&log_view, |text| {
                    text.contains("Output file is already used by task #1")
                });
                assert!(
                    log.contains(&format!(
                        "[RemoteBlast] Output file is already used by task #1: {} — choose another file name.",
                        output.display()
                    )),
                    "{log:?}"
                );
                assert_eq!(notebook.current_page(), Some(1));
                assert_eq!(
                    task_count_label.text().to_string(),
                    "1 task(s) · 0 running · 0 queued"
                );

                let second = work_dir.join("second.txt");
                let third = work_dir.join("third.txt");
                std::fs::write(&marker, "").unwrap();
                output_entry.set_text(&second.to_string_lossy());
                run_button.emit_clicked();
                output_entry.set_text(&third.to_string_lossy());
                run_button.emit_clicked();
                assert!(
                    wait_until(|| {
                        task_count_label.text().to_string() == "3 task(s) · 1 running · 1 queued"
                    }),
                    "queued task did not appear: log={:?} count={:?}",
                    read_view(&log_view),
                    task_count_label.text().to_string()
                );
                assert!(remove_queued_button.is_sensitive());
                remove_queued_button.emit_clicked();
                let count = task_count_label.text().to_string();
                assert!(
                    count.starts_with("2 task(s)") && count.contains("0 queued"),
                    "{count:?}"
                );
                assert!(!remove_queued_button.is_sensitive());
                assert_eq!(
                    std::fs::metadata(&third).unwrap().len(),
                    0,
                    "removing a queued task keeps its empty output file"
                );
                assert!(
                    wait_until(|| {
                        task_count_label.text().to_string() == "2 task(s) · 0 running · 0 queued"
                    }),
                    "running task did not finish: log={:?}",
                    read_view(&log_view)
                );

                remove_finished_button.emit_clicked();
                assert_eq!(task_count_label.text().to_string(), "No submitted tasks");
                assert!(!remove_finished_button.is_sensitive());
                assert!(!remove_queued_button.is_sensitive());
            }
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Blast Zone: temporary database manager, mode/output detection,
        // per-database suffix preview, an in-process LOSAT BLAST run, and
        // temporary output creation. The environment override keeps the real
        // ~/.config/tbtools and BLAST DB directory untouched.
        {
            let work_dir = temp_path("blast-zone-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir =
                std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blast_zone");
            let db_dir = work_dir.join("dbs");
            std::fs::create_dir_all(&db_dir).unwrap();
            let mut build_log = Vec::new();
            let (success, output) = super::blast_zone_core::build_blast_database(
                &fixture_dir.join("db.fasta"),
                "zone_db",
                &db_dir,
                &mut |message| build_log.push(message.to_string()),
            );
            assert!(success, "LOSAT makeblastdb failed: {output}");
            std::fs::write(
                db_dir.join("db_groups.json"),
                "{\n    \"zone_db\": \"Genomes\"\n}",
            )
            .unwrap();
            let query_path = work_dir.join("query.fa");
            std::fs::copy(fixture_dir.join("query.fa"), &query_path).unwrap();
            let _env_guard = TestEnvGuard::set("GNTOOLS_BLAST_DB_DIR", db_dir.as_os_str());
            let loaded = load_page_in(&["BLAST", "BLAST GUI Wrapper"], "Blast Zone");
            super::setup(&loaded.builder, &window, "Blast Zone")
                .expect("Blast Zone setup should find all widgets");

            let db_treeview: gtk::TreeView = loaded.builder.object("db_treeview").unwrap();
            let query_file_entry: gtk::Entry = loaded.builder.object("query_file_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let output_suffix_label: gtk::Label =
                loaded.builder.object("output_suffix_label").unwrap();
            let output_db_suffix_label: gtk::Label =
                loaded.builder.object("output_db_suffix_label").unwrap();
            let merge_check: gtk::CheckButton = loaded.builder.object("merge_check").unwrap();
            let tabular_check: gtk::CheckButton =
                loaded.builder.object("outfmt_tabular_check").unwrap();
            let xml_check: gtk::CheckButton = loaded.builder.object("outfmt_xml_check").unwrap();
            let json_check: gtk::CheckButton = loaded.builder.object("outfmt_json_check").unwrap();
            let blast_type_label: gtk::Label = loaded.builder.object("blast_type_label").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let stop_blast_button: gtk::Button =
                loaded.builder.object("stop_blast_button").unwrap();
            let blast_progress: gtk::ProgressBar =
                loaded.builder.object("blast_progress_bar").unwrap();
            let output_temp_button: gtk::Button = loaded.builder.object("output_temp_btn").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(blast_type_label.text().to_string(), "Auto");
            assert!(merge_check.is_active());
            assert!(tabular_check.is_active());
            assert!(xml_check.is_active());
            assert!(!json_check.is_active());
            assert!(!output_db_suffix_label.is_visible());
            assert!(run_button.is_sensitive());
            assert!(!stop_blast_button.is_sensitive());

            let model = db_treeview
                .model()
                .expect("DB tree model")
                .downcast::<gtk::TreeStore>()
                .unwrap();
            let group = model.iter_first().expect("DB group row");
            assert_eq!(
                model.get_value(&group, 1).get::<String>().unwrap(),
                "Genomes"
            );
            let database = model.iter_children(Some(&group)).expect("DB row");
            assert_eq!(
                model.get_value(&database, 3).get::<String>().unwrap(),
                "zone_db"
            );
            assert_eq!(
                model.get_value(&database, 2).get::<String>().unwrap(),
                "DNA"
            );

            query_file_entry.set_text(&query_path.to_string_lossy());
            assert_eq!(
                output_entry.text().to_string(),
                work_dir.join("query_blast").to_string_lossy()
            );
            assert_eq!(output_suffix_label.text().to_string(), ".tsv .xml");

            model.set_value(&database, 0, &true.to_value());
            db_treeview.selection().select_iter(&database);
            assert_eq!(blast_type_label.text().to_string(), "blastn");

            merge_check.set_active(false);
            assert!(output_db_suffix_label.is_visible());
            assert!(
                output_db_suffix_label
                    .text()
                    .to_string()
                    .contains("_zone_db")
            );
            assert!(
                output_db_suffix_label
                    .tooltip_text()
                    .unwrap_or_default()
                    .contains("zone_db")
            );
            merge_check.set_active(true);
            assert!(!output_db_suffix_label.is_visible());

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Successfully merged BLAST results from 1 databases.")
            });
            assert!(
                log.contains("[BLAST] (1/1) Running against database: zone_db (DNA)"),
                "{log:?}"
            );
            assert!(log.contains("[BLAST] Query sequences: 2, Hits:"), "{log:?}");
            assert!(run_button.is_sensitive());
            assert!(!stop_blast_button.is_sensitive());
            assert_eq!(blast_progress.fraction(), 0.0);
            let base = work_dir.join("query_blast");
            assert!(base.with_extension("tsv").is_file());
            assert!(base.with_extension("xml").is_file());
            assert!(!base.with_extension("json").exists());
            assert!(!read_view(&result_view).is_empty());
            let ids = super::blast_zone_core::xml_hit_ids(&[base.with_extension("xml")], 5);
            assert!(!ids.is_empty());
            assert!(ids.iter().all(|id| id.starts_with("ref")), "{ids:?}");

            output_temp_button.emit_clicked();
            let temp_output = output_entry.text().to_string();
            assert!(temp_output.ends_with(".tsv"));
            assert!(std::path::Path::new(&temp_output).is_file());
            let _ = std::fs::remove_file(&temp_output);
            let _ = std::fs::remove_dir_all(&work_dir);
        }

        // Simple MSA Viewer: default MSAView.png output, explicit suffix
        // completion, the Python-compatible result/log text, and the
        // unequal-length error path.
        {
            let loaded = load_page_in(&["Others", "Phylogenetics"], "Simple MSA Viewer");
            super::setup(&loaded.builder, &window, "Simple MSA Viewer")
                .expect("Simple MSA Viewer setup should find all widgets");
            let work_dir = temp_path("msa-viewer-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("aligned.fa");
            std::fs::write(
                &input,
                ">seq1\nACGTACGT\n>seq2\nACGTTCGT\n>seq3\nACGTACGA\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let per_line_spin: gtk::SpinButton = loaded.builder.object("per_line_spin").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(per_line_spin.value_as_int(), 80);
            input_entry.set_text(&input.to_string_lossy());
            per_line_spin.set_value(20.0);
            title_entry.set_text("Test MSA");
            run_button.emit_clicked();
            let default_output = work_dir.join("MSAView.png");
            let result = wait_for_result(&result_view, |text| {
                text.contains(&format!("Output: {}", default_output.display()))
            });
            assert_eq!(
                result,
                format!(
                    "# Simple MSA Viewer\nSequences: 3\nAlignment length: 8\nMolecule: nucleotide\nBlocks: 1\nOutput: {}\n",
                    default_output.display()
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[MSAViewer] 3 sequence(s), length 8 (nucleotide, 1 block(s))"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[MSAViewer] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[MSAViewer] Done."), "{log:?}");
            let bytes = std::fs::read(&default_output).unwrap();
            assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));

            let custom_base = work_dir.join("custom-output");
            output_entry.set_text(&custom_base.to_string_lossy());
            run_button.emit_clicked();
            let custom_png = custom_base.with_extension("png");
            let result = wait_for_result(&result_view, |text| {
                text.contains(&format!("Output: {}", custom_png.display()))
            });
            assert!(
                result.contains(&format!("Output: {}", custom_png.display())),
                "{result:?}"
            );
            assert!(custom_png.is_file());

            let invalid = work_dir.join("invalid.fa");
            std::fs::write(&invalid, ">a\nAC\n>b\nAAA\n").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error:"));
            assert!(
                result.contains("# Simple MSA Viewer\n\nError:\n"),
                "{result:?}"
            );
            assert!(
                result.contains("Sequences have different lengths"),
                "{result:?}"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[MSAViewer] Error: Sequences have different lengths"),
                "{log:?}"
            );
            let _ = std::fs::remove_dir_all(&work_dir);
        }

        // ID Prefix: prefix validation, normal prefixing, and
        // directory-derived output.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "ID Prefix");
            super::setup(&loaded.builder, &window, "ID Prefix")
                .expect("ID Prefix setup should find all widgets");
            let work_dir = temp_path("prefix-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("output.fa");
            let derived = work_dir.join("input_prefixed.fasta");
            std::fs::write(&input, ">Gene1 desc\nAC GT\n>Gene2\nTTTT\n").unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let prefix_entry: gtk::Entry = loaded.builder.object("prefix_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let progress_bar: gtk::ProgressBar = loaded.builder.object("progress_bar").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            prefix_entry.set_text("");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Error: Prefix is required.")
            });
            assert!(log.contains("Error: Prefix is required."), "{log:?}");
            assert_eq!(read_view(&result_view), "");

            prefix_entry.set_text("PRE X");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Error: Prefix must not contain whitespace.")
            });
            assert!(
                log.contains("Error: Prefix must not contain whitespace."),
                "{log:?}"
            );
            assert_eq!(read_view(&result_view), "");

            prefix_entry.set_text("PRE_");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains(">PRE_Gene1 desc"));
            assert_eq!(result, ">PRE_Gene1 desc\nACGT\n>PRE_Gene2\nTTTT\n");
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">PRE_Gene1 desc\nACGT\n>PRE_Gene2\nTTTT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Prefix] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[Prefix] Prefix: 'PRE_'"), "{log:?}");
            assert!(
                log.contains(&format!(
                    "[Prefix] Finished: 2 sequence(s) prefixed with 'PRE_'.\n[Prefix] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);

            output_entry.set_text(&work_dir.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, ">PRE_Gene1 desc\nACGT\n>PRE_Gene2\nTTTT\n");
            assert_eq!(output_entry.text().to_string(), derived.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&derived).unwrap(),
                ">PRE_Gene1 desc\nACGT\n>PRE_Gene2\nTTTT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Prefix] Starting: {} -> {}",
                    input.display(),
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Prefix] Output written to: {}",
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // ID Simplify: FASTA input with duplicate warnings, then pasted table
        // input with a malformed row, remove-from prefix and derived output.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "ID Simplify");
            super::setup(&loaded.builder, &window, "ID Simplify")
                .expect("ID Simplify setup should find all widgets");
            let work_dir = temp_path("simplify-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("output.fa");
            let derived = work_dir.join("simplified.fasta");
            std::fs::write(
                &input,
                ">Gene1.2 desc\nAC GT\n>Gene2.3\nTTTT\n>Gene1.4\nGG\n",
            )
            .unwrap();

            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let input_textview: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let remove_from_entry: gtk::Entry = loaded.builder.object("remove_from_entry").unwrap();
            let remove_version_check: gtk::CheckButton =
                loaded.builder.object("remove_version_check").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let progress_bar: gtk::ProgressBar = loaded.builder.object("progress_bar").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_notebook.set_current_page(Some(0));
            input_entry.set_text(&input.to_string_lossy());
            remove_from_entry.set_text("");
            remove_version_check.set_active(true);
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains(">Gene1"));
            assert_eq!(result, ">Gene1\nACGT\n>Gene2\nTTTT\n>Gene1\nGG\n");
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">Gene1\nACGT\n>Gene2\nTTTT\n>Gene1\nGG\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Simplify] Starting: {} (fasta) -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[Simplify] Options: remove_from='', remove_version=True"),
                "{log:?}"
            );
            assert!(
                log.contains("[Simplify] Warning: duplicate simplified ID 'Gene1'."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Simplify] Finished: 3 sequence(s).\n[Simplify] Warning: 1 duplicate simplified ID(s).\n[Simplify] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);

            input_notebook.set_current_page(Some(1));
            input_textview
                .buffer()
                .set_text("ID\tSeq\nGene1.2 desc\tAC GT\nBAD\nGene2.1\tTTTT\n");
            remove_from_entry.set_text("Gene");
            output_entry.set_text(&work_dir.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains(">ID"));
            assert_eq!(result, ">ID\nSeq\n>1\nACGT\n>2\nTTTT\n");
            assert_eq!(output_entry.text().to_string(), derived.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&derived).unwrap(),
                ">ID\nSeq\n>1\nACGT\n>2\nTTTT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Simplify] Starting: Seq Input (table) -> {}",
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[Simplify] Options: remove_from='Gene', remove_version=True"),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[Simplify] Line 3: table row needs at least 2 columns (ID ... sequence), got: 'BAD'"
                ),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Simplify] Finished: 3 sequence(s).\n[Simplify] Warning: 1 malformed table row(s) skipped.\n[Simplify] Output written to: {}",
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Fasta Subseq: default region text, forward/reverse extraction,
        // missing-scaffold warning, preview, and same-path rejection.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "Fasta Subseq (Basic)");
            super::setup(&loaded.builder, &window, "Fasta Subseq (Basic)")
                .expect("Fasta Subseq setup should find all widgets");
            let work_dir = temp_path("subseq-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("output.fa");
            std::fs::write(
                &input,
                ">Scaffold_1 description\nA C G T N\n>Scaffold_2\nTTTTT\n",
            )
            .unwrap();

            let input_entry: gtk::Entry = loaded.builder.object("input_fasta_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_fasta_entry").unwrap();
            let region_textview: gtk::TextView = loaded.builder.object("region_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let progress_bar: gtk::ProgressBar = loaded.builder.object("progress_bar").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(
                read_view(&region_textview),
                "# Example Input\n# GeneID\tScaffoldId\tStartBp\tEndBp\nGene1\tScaffold_1\t100000\t120000\nGene2\tScaffold_1\t143251\t132412\nGene3\tScaffold_5\t1254533\t1196524\n"
            );
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            region_textview.buffer().set_text(
                "Gene1\tScaffold_1\t2\t4\nGene2\tScaffold_1\t5\t2\nGene3\tScaffold_2\t1\t3\nGene4\tMissing\t1\t2\n",
            );
            run_button.emit_clicked();
            let result =
                wait_for_result(&result_view, |text| text.contains("Extraction finished."));
            assert_eq!(
                result,
                format!(
                    "Extraction finished.\nRegions in input: 4\nSequences written: 3\nSkipped/errors: 1\nTotal bases: 10\nOutput: {}\n\n--- Preview of output FASTA (first 20000 characters) ---\n>Gene1\n C \n>Gene2\nC G \n>Gene3\nTTT\n",
                    output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">Gene1\n C \n>Gene2\nC G \n>Gene3\nTTT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Subseq] Starting extraction: 4 region(s) from {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[Subseq] Reading FASTA records for 3 scaffold(s)..."),
                "{log:?}"
            );
            assert!(
                log.contains("[Subseq] Warning: Scaffold not found in input FASTA: Missing"),
                "{log:?}"
            );
            assert!(
                log.contains("[Subseq] Gene1 <- Scaffold_1:2-4 (3 bp)"),
                "{log:?}"
            );
            assert!(
                log.contains("[Subseq] Gene2 <- Scaffold_1:5-2 (4 bp)"),
                "{log:?}"
            );
            assert!(
                log.contains("[Subseq] Gene3 <- Scaffold_2:1-3 (3 bp)"),
                "{log:?}"
            );
            assert!(
                log.contains("[Subseq] Skip Gene4: scaffold 'Missing' not found."),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[Subseq] Finished: 3 sequence(s) written, 1 skipped, 10 bases total."
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);

            output_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Error: Output file must be different from the input file.")
            });
            assert!(
                log.contains("Error: Output file must be different from the input file."),
                "{log:?}"
            );
            assert_eq!(
                read_view(&result_view),
                format!(
                    "Extraction finished.\nRegions in input: 4\nSequences written: 3\nSkipped/errors: 1\nTotal bases: 10\nOutput: {}\n\n--- Preview of output FASTA (first 20000 characters) ---\n>Gene1\n C \n>Gene2\nC G \n>Gene3\nTTT\n",
                    output.display()
                )
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Fasta Stats: full stats with an explicit output, directory-derived
        // keep-only output, and pasted raw-sequence input.
        {
            let loaded = load_page_in(&["Sequence Toolkit", "Fasta Tools"], "Fasta Stats");
            super::setup(&loaded.builder, &window, "Fasta Stats")
                .expect("Fasta Stats setup should find all widgets");
            let work_dir = temp_path("stats-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("stats.tsv");
            let derived = work_dir.join("input.stat.tsv");
            std::fs::write(&input, ">s1 desc\nACGTN\n>s2\nGGCCaa\n>s3\nACGU\n").unwrap();

            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_fasta_entry").unwrap();
            let seq_textview: gtk::TextView = loaded.builder.object("seq_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_stat_entry").unwrap();
            let keep_only_check: gtk::CheckButton =
                loaded.builder.object("keep_only_length_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let progress_bar: gtk::ProgressBar = loaded.builder.object("progress_bar").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            let summary = "Total_Len: 15\nTotal_Seq_Num: 3\nTotal_N_Counts: 1\nTotal_LowCase_Counts: 2\nTotal_GC_content (%): 57.14\nMinimum Len: 4\nMaximum Len: 6\nMean Len: 5.00\nMedian Len: 5\nN50: 5\nMin Length ID: s3\nMax Length ID: s2\n";
            input_notebook.set_current_page(Some(0));
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            keep_only_check.set_active(false);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Total_Len: 15"));
            assert_eq!(result, summary);
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "SeqID\tLength\tGC_Content\tN_Counts\tSeq_Type\ns1\t5\t50.00\t1\tDNA\ns2\t6\t66.67\t0\tDNA\ns3\t4\t50.00\t0\tRNA\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Stats] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[Stats] Finished: 3 sequence(s), total length 15."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Stats] Per-sequence stats written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            assert_eq!(progress_bar.fraction(), 0.0);

            keep_only_check.set_active(true);
            output_entry.set_text(&work_dir.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(result, summary);
            assert_eq!(output_entry.text().to_string(), derived.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&derived).unwrap(),
                "SeqID\tLength\ns1\t5\ns2\t6\ns3\t4\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Stats] Starting: {} -> {}",
                    input.display(),
                    derived.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Stats] Per-sequence stats written to: {}",
                    derived.display()
                )),
                "{log:?}"
            );

            input_notebook.set_current_page(Some(1));
            seq_textview.buffer().set_text("ACGT\n");
            output_entry.set_text("");
            keep_only_check.set_active(false);
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                "Total_Len: 4\nTotal_Seq_Num: 1\nTotal_N_Counts: 0\nTotal_LowCase_Counts: 0\nTotal_GC_content (%): 50.00\nMinimum Len: 4\nMaximum Len: 4\nMean Len: 4.00\nMedian Len: 4\nN50: 4\nMin Length ID: Query\nMax Length ID: Query\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[Stats] Starting: Seq Input (no output file)"),
                "{log:?}"
            );
            assert!(
                log.contains("[Stats] Finished: 1 sequence(s), total length 4."),
                "{log:?}"
            );
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Sequence Manipulate: option logic, file input with wrapping and
        // transforms, then paste input with Only Seqs and Clean.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "Fasta Tools"],
                "Sequence Manipulate (Rev&Comp)",
            );
            super::setup(&loaded.builder, &window, "Sequence Manipulate (Rev&Comp)")
                .expect("Sequence Manipulate setup should find all widgets");
            let work_dir = temp_path("manipulate-work");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let output = work_dir.join("output.fa");
            std::fs::write(&input, ">seq1 description here\nACGTN\n>seq2\nacgtu\n").unwrap();

            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let input_textview: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let reverse_check: gtk::CheckButton = loaded.builder.object("reverse_check").unwrap();
            let complement_check: gtk::CheckButton =
                loaded.builder.object("complement_check").unwrap();
            let rna_check: gtk::CheckButton = loaded.builder.object("rna_check").unwrap();
            let only_ids_check: gtk::CheckButton = loaded.builder.object("only_ids_check").unwrap();
            let only_seqs_check: gtk::CheckButton =
                loaded.builder.object("only_seqs_check").unwrap();
            let uppercase_check: gtk::CheckButton =
                loaded.builder.object("uppercase_check").unwrap();
            let lowercase_check: gtk::CheckButton =
                loaded.builder.object("lowercase_check").unwrap();
            let one_line_check: gtk::CheckButton = loaded.builder.object("one_line_check").unwrap();
            let bases_entry: gtk::Entry = loaded.builder.object("bases_per_line_entry").unwrap();
            let progress_bar: gtk::ProgressBar = loaded.builder.object("progress_bar").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let output_notebook: gtk::Notebook = loaded.builder.object("output_notebook").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let clean_button: gtk::Button = loaded.builder.object("clean_button").unwrap();

            assert!(!bases_entry.is_sensitive());
            only_ids_check.set_active(true);
            assert!(!only_seqs_check.is_active());
            only_seqs_check.set_active(true);
            assert!(!only_ids_check.is_active());
            only_seqs_check.set_active(false);
            uppercase_check.set_active(true);
            assert!(!lowercase_check.is_active());
            lowercase_check.set_active(true);
            assert!(!uppercase_check.is_active());
            lowercase_check.set_active(false);
            uppercase_check.set_active(true);
            one_line_check.set_active(false);
            assert!(bases_entry.is_sensitive());
            one_line_check.set_active(true);
            assert!(!bases_entry.is_sensitive());
            one_line_check.set_active(false);
            bases_entry.set_text("4");
            reverse_check.set_active(true);
            complement_check.set_active(true);
            rna_check.set_active(true);

            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            output_notebook.set_current_page(Some(1));
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains(">seq2"));
            assert_eq!(result, ">seq1\nNACG\nU\n>seq2\nAACG\nU\n");
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">seq1\nNACG\nU\n>seq2\nAACG\nU\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Manipulate] Starting: {} -> {}",
                    input.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[Manipulate] Options: reverse=True, complement=True, rna=True, uppercase=True, lowercase=False, only_ids=False, only_seqs=False, one_line=False, bases_per_line=4"
                ),
                "{log:?}"
            );
            assert!(
                log.contains("[Manipulate] Finished: 2 sequence(s)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Manipulate] Output written to: {}",
                    output.display()
                )),
                "{log:?}"
            );
            assert_eq!(output_notebook.current_page(), Some(0));
            assert!(run_button.is_sensitive());
            assert!(clean_button.is_sensitive());

            input_notebook.set_current_page(Some(1));
            input_textview.buffer().set_text("ACGT");
            output_entry.set_text("");
            reverse_check.set_active(false);
            complement_check.set_active(false);
            rna_check.set_active(false);
            uppercase_check.set_active(false);
            lowercase_check.set_active(false);
            one_line_check.set_active(true);
            only_seqs_check.set_active(true);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text == "ACGT\n");
            assert_eq!(result, "ACGT\n");
            let log = read_view(&log_view);
            assert!(
                log.contains("[Manipulate] Starting: Paste Input (Result only)"),
                "{log:?}"
            );
            assert!(
                log.contains("[Manipulate] Finished: 1 sequence(s)."),
                "{log:?}"
            );
            assert_eq!(log.matches("[Manipulate] Finished:").count(), 2, "{log:?}");

            clean_button.emit_clicked();
            assert_eq!(read_view(&result_view), "");
            assert_eq!(read_view(&log_view), "");
            assert_eq!(progress_bar.fraction(), 0.0);
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Text Block Extract: default contain/extract, then case-insensitive
        // filter with the matching-mode checkboxes exercised.
        {
            let loaded = load_page("Text Block Extract");
            super::setup(&loaded.builder, &window, "Text Block Extract")
                .expect("Text Block Extract setup should find all widgets");
            let input = temp_path("textblock-input.txt");
            let output = temp_path("textblock-output.txt");
            let fixture = "# header line\n>block1 alpha\nline a\n>block2 beta\nline b\nline c\n>block3 gamma\n>block4 delta\nline d\n";
            std::fs::write(&input, fixture).unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&input.to_string_lossy());
            let flag_entry: gtk::Entry = loaded.builder.object("flag_entry").unwrap();
            flag_entry.set_text(">");
            let id_textview: gtk::TextView = loaded.builder.object("id_textview").unwrap();
            id_textview.buffer().set_text("alpha\nbeta\n");
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&output.to_string_lossy());
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let expected = "# header line\n>block1 alpha\nline a\n>block2 beta\nline b\nline c\n";
            assert_eq!(
                result,
                format!(
                    "# Text Block Extract\nOutput: {}\n\n{expected}",
                    output.display()
                )
            );
            assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[TextBlock] {} (flag '>', contain/extract, 2 ID(s)) ...",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[TextBlock] 4 block(s), kept 2."), "{log:?}");
            assert!(
                log.contains(&format!("[TextBlock] Wrote {}", output.display())),
                "{log:?}"
            );
            assert!(log.contains("[TextBlock] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            let contain_check: gtk::CheckButton = loaded.builder.object("contain_check").unwrap();
            let match_check: gtk::CheckButton = loaded.builder.object("match_check").unwrap();
            match_check.set_active(true);
            assert!(!contain_check.is_active());
            contain_check.set_active(true);
            assert!(!match_check.is_active());

            let case_check: gtk::CheckButton = loaded.builder.object("case_check").unwrap();
            let filter_check: gtk::CheckButton = loaded.builder.object("filter_check").unwrap();
            let extract_check: gtk::CheckButton = loaded.builder.object("extract_check").unwrap();
            id_textview.buffer().set_text("alpha\nBETA\n");
            case_check.set_active(false);
            filter_check.set_active(true);
            assert!(!extract_check.is_active());
            output_entry.set_text("");
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                "# Text Block Extract\n# header line\n>block3 gamma\n>block4 delta\nline d\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[TextBlock] {} (flag '>', contain/filter, 2 ID(s)) ...",
                    input.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[TextBlock] 4 block(s), kept 2."), "{log:?}");
            assert!(log.contains("[TextBlock] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_file(input);
            let _ = std::fs::remove_file(output);
        }

        // Expression Plot: blank output falls back to ExpressionPlot.png,
        // the gene list logs unknown IDs, max_genes truncates, and a
        // gene list with no matches reports the Python error text.
        {
            let loaded = load_page_in(&["Others", "Gene Expression"], "Expression Plot");
            super::setup(&loaded.builder, &window, "Expression Plot")
                .expect("Expression Plot setup should find all widgets");
            let work_dir = temp_path("exprplot-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let matrix = work_dir.join("matrix.tsv");
            std::fs::write(
                &matrix,
                "gene\tS1\tS2\tS3\nG1\t1\t2\t3\nG2\t3\t2\t1\nG3\t2\t2\t2\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let ids_view: gtk::TextView = loaded.builder.object("ids_textview").unwrap();
            let max_spin: gtk::SpinButton = loaded.builder.object("max_spin").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&matrix.to_string_lossy());
            ids_view.buffer().set_text("G1\nMISSING\nG2\nG3\n");
            max_spin.set_value(2.0);
            title_entry.set_text("GTK Plot");
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Genes: 2"));
            let output_png = work_dir.join("ExpressionPlot.png");
            assert_eq!(
                result,
                format!(
                    "# Expression Plot\nGenes: 2\nSamples: 3\nOutput: {}\n",
                    output_png.display()
                )
            );
            assert!(output_png.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[ExpressionPlot] Done."));
            assert!(
                log.contains("[ExpressionPlot] Gene not in matrix: MISSING"),
                "{log:?}"
            );
            assert!(
                log.contains("[ExpressionPlot] Drawing the first 2 gene(s) of 3."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ExpressionPlot] Wrote {}", output_png.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            ids_view.buffer().set_text("NOPE\n");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Expression Plot\n\nError:\nNone of the listed genes occur in the matrix.\n"
            );
            let log = wait_for_result(&log_view, |text| {
                text.contains("[ExpressionPlot] Error: None of the listed genes")
            });
            assert!(
                log.contains("[ExpressionPlot] Gene not in matrix: NOPE"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Cubic HeatMap: default CubicHeatMap.png output, arrangement files
        // with missing-name logs, suffix completion, and missing arrangement
        // validation.
        {
            let loaded = load_page_in(&["Graphics", "HeatMap Illustrator"], "Cubic HeatMap");
            super::setup(&loaded.builder, &window, "Cubic HeatMap")
                .expect("Cubic HeatMap setup should find all widgets");
            let work_dir = temp_path("cubic-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let matrix = work_dir.join("cubic.tsv");
            std::fs::write(
                &matrix,
                "gene\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
            )
            .unwrap();
            let row_order = work_dir.join("rows.txt");
            let column_order = work_dir.join("columns.txt");
            std::fs::write(&row_order, "G4\nMISSING\nG1\n").unwrap();
            std::fs::write(&column_order, "S3\nUNKNOWN\nS1\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let row_order_entry: gtk::Entry = loaded.builder.object("row_order_entry").unwrap();
            let column_order_entry: gtk::Entry =
                loaded.builder.object("column_order_entry").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(title_entry.text(), "Cubic HeatMap");
            input_entry.set_text(&matrix.to_string_lossy());
            title_entry.set_text("Cubic GTK");
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Rows: 5"));
            let default_output = work_dir.join("CubicHeatMap.png");
            assert_eq!(
                result,
                format!(
                    "# Cubic HeatMap\nRows: 5\nColumns: 4\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[CubicHeatMap] Done."));
            assert!(
                log.contains(&format!("[CubicHeatMap] Drawing {} ...", matrix.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[CubicHeatMap] 5 row(s) x 4 column(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[CubicHeatMap] Wrote {}",
                    default_output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            row_order_entry.set_text(&row_order.to_string_lossy());
            column_order_entry.set_text(&column_order.to_string_lossy());
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains(
                    &custom_output
                        .with_extension("png")
                        .to_string_lossy()
                        .to_string(),
                )
            });
            assert_eq!(
                result,
                format!(
                    "# Cubic HeatMap\nRows: 5\nColumns: 4\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            let log = wait_for_result(&log_view, |text| {
                text.matches("[CubicHeatMap] Done.").count() >= 2
            });
            assert!(
                log.contains("[CubicHeatMap] 1 arranged row(s) absent"),
                "{log:?}"
            );
            assert!(
                log.contains("[CubicHeatMap] 1 arranged column(s) absent"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[CubicHeatMap] Error: select a matrix.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            input_entry.set_text(&matrix.to_string_lossy());
            row_order_entry.set_text(&work_dir.join("missing-row.txt").to_string_lossy());
            column_order_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[CubicHeatMap] Error: row arrangement not found.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            row_order_entry.set_text("");
            column_order_entry.set_text(&work_dir.join("missing-col.txt").to_string_lossy());
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[CubicHeatMap] Error: column arrangement not found.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Simple Tree View: default branch-length output, then a custom
        // cladogram output with the branch-length option off, then missing-
        // input and malformed-Newick validation errors.
        {
            let loaded = load_page_in(&["Others", "Phylogenetics"], "Simple Tree View");
            super::setup(&loaded.builder, &window, "Simple Tree View")
                .expect("Simple Tree View setup should find all widgets");
            let work_dir = temp_path("simple-tree-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let newick = work_dir.join("tree.nwk");
            std::fs::write(&newick, "((A:1,B:2):3,(C:2,D:1):1,E:4);").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let branch_check: gtk::CheckButton = loaded.builder.object("branch_check").unwrap();
            let ladderize_check: gtk::CheckButton =
                loaded.builder.object("ladderize_check").unwrap();
            let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(branch_check.is_active());
            assert!(ladderize_check.is_active());
            assert!(labels_check.is_active());
            assert_eq!(title_entry.text().as_str(), "Simple Tree View");
            input_entry.set_text(&newick.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Leaves: 5"));
            let default_output = work_dir.join("SimpleTree.png");
            assert_eq!(
                result,
                format!(
                    "# Simple Tree View\nLeaves: 5\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[SimpleTree] Done."));
            assert!(
                log.contains(&format!("[SimpleTree] Drawing {} ...", newick.display())),
                "{log:?}"
            );
            assert!(log.contains("[SimpleTree] 5 leaf/leaves"), "{log:?}");
            assert!(
                log.contains(&format!("[SimpleTree] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            branch_check.set_active(false);
            title_entry.set_text("Cladogram GTK");
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("custom.png"));
            assert_eq!(
                result,
                format!(
                    "# Simple Tree View\nLeaves: 5\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[SimpleTree] Error: select a Newick tree file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let invalid = work_dir.join("invalid.nwk");
            std::fs::write(&invalid, "((A,B);").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Simple Tree View\n\nError:\nCould not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses.\n"
            );
            assert!(read_view(&log_view).contains(
                "[SimpleTree] Error: Could not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses."
            ));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Unrooted Tree Viz: default radial branch-length output, then a
        // custom radial cladogram with branch lengths off, then missing-input
        // and malformed-Newick validation errors.
        {
            let loaded = load_page_in(&["Others", "Phylogenetics"], "Unrooted Tree Viz");
            super::setup(&loaded.builder, &window, "Unrooted Tree Viz")
                .expect("Unrooted Tree Viz setup should find all widgets");
            let work_dir = temp_path("unrooted-tree-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let newick = work_dir.join("tree.nwk");
            std::fs::write(&newick, "((A:1,B:2):3,(C:2,D:1):1,E:4);").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let branch_check: gtk::CheckButton = loaded.builder.object("branch_check").unwrap();
            let ladderize_check: gtk::CheckButton =
                loaded.builder.object("ladderize_check").unwrap();
            let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(branch_check.is_active());
            assert!(ladderize_check.is_active());
            assert!(labels_check.is_active());
            assert_eq!(title_entry.text().as_str(), "Unrooted Tree");
            input_entry.set_text(&newick.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Leaves: 5"));
            let default_output = work_dir.join("UnrootedTree.png");
            assert_eq!(
                result,
                format!(
                    "# Unrooted Tree Viz\nLeaves: 5\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[UnrootedTree] Done."));
            assert!(
                log.contains(&format!("[UnrootedTree] Drawing {} ...", newick.display())),
                "{log:?}"
            );
            assert!(log.contains("[UnrootedTree] 5 leaf/leaves"), "{log:?}");
            assert!(
                log.contains(&format!(
                    "[UnrootedTree] Wrote {}",
                    default_output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            branch_check.set_active(false);
            title_entry.set_text("Radial GTK");
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("custom.png"));
            assert_eq!(
                result,
                format!(
                    "# Unrooted Tree Viz\nLeaves: 5\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[UnrootedTree] Error: select a Newick tree file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let invalid = work_dir.join("invalid.nwk");
            std::fs::write(&invalid, "((A,B);").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Unrooted Tree Viz\n\nError:\nCould not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses.\n"
            );
            assert!(read_view(&log_view).contains(
                "[UnrootedTree] Error: Could not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses."
            ));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Newick SubTree: exact-mode default SubTree.nwk output, then a
        // contain-mode custom output with suffix completion, then missing
        // inputs and a no-matching-taxa error.
        {
            let loaded = load_page_in(&["Others", "Phylogenetics"], "Newick SubTree");
            super::setup(&loaded.builder, &window, "Newick SubTree")
                .expect("Newick SubTree setup should find all widgets");
            let work_dir = temp_path("subtree-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let tree = work_dir.join("tree.nwk");
            let names = work_dir.join("names.txt");
            let contain_names = work_dir.join("contain.txt");
            let no_match = work_dir.join("no-match.txt");
            std::fs::write(&tree, "((A:1,B:2)90:3,(C:2,D:1)Root:1,E:4);").unwrap();
            std::fs::write(&names, "A\nC\nE\n").unwrap();
            std::fs::write(&contain_names, "A\nC\n").unwrap();
            std::fs::write(&no_match, "NOPE\n").unwrap();
            let tree_entry: gtk::Entry = loaded.builder.object("tree_entry").unwrap();
            let names_entry: gtk::Entry = loaded.builder.object("names_entry").unwrap();
            let contain_check: gtk::CheckButton = loaded.builder.object("contain_check").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(!contain_check.is_active());
            tree_entry.set_text(&tree.to_string_lossy());
            names_entry.set_text(&names.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Taxa kept: 3"));
            let default_output = work_dir.join("SubTree.nwk");
            assert_eq!(
                result,
                format!(
                    "# Newick SubTree\nTaxa kept: 3\nOutput: {}\n\n(A:4,C:3,E:4);\n",
                    default_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&default_output).unwrap(),
                "(A:4,C:3,E:4);\n"
            );
            let log = wait_for_result(&log_view, |text| text.contains("[SubTree] Done."));
            assert!(
                log.contains(&format!("[SubTree] Extracting from {} ...", tree.display())),
                "{log:?}"
            );
            assert!(log.contains("[SubTree] Kept 3 taxon/taxa"), "{log:?}");
            assert!(
                log.contains(&format!("[SubTree] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            contain_check.set_active(true);
            names_entry.set_text(&contain_names.to_string_lossy());
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("(A:4,C:3);"));
            assert_eq!(
                result,
                format!(
                    "# Newick SubTree\nTaxa kept: 2\nOutput: {}\n\n(A:4,C:3);\n",
                    custom_output.with_extension("nwk").display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(custom_output.with_extension("nwk")).unwrap(),
                "(A:4,C:3);\n"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            tree_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[SubTree] Error: select a Newick tree.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            tree_entry.set_text(&tree.to_string_lossy());
            names_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[SubTree] Error: select a taxon list.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            names_entry.set_text(&no_match.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Newick SubTree\n\nError:\nNone of the requested taxa occur in the input tree.\n"
            );
            assert!(
                read_view(&log_view).contains(
                    "[SubTree] Error: None of the requested taxa occur in the input tree."
                )
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // UpSet Plot: default UpSetPlot.png output, then min-set/max-count
        // limits with custom suffix completion, then missing-input validation.
        {
            let loaded = load_page_in(
                &["Graphics", "Venn and Upset Plot"],
                "UpSet Plot (Up to Any Sets)",
            );
            super::setup(&loaded.builder, &window, "UpSet Plot (Up to Any Sets)")
                .expect("UpSet Plot setup should find all widgets");
            let work_dir = temp_path("upset-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("sets.txt");
            std::fs::write(
                &input,
                "#SetA\na\nb\nc\nx\n#SetB\nb\nc\nd\nx\n#SetC\nc\ne\nx\n#SetD\nc\na\nx\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let min_spin: gtk::SpinButton = loaded.builder.object("min_spin").unwrap();
            let max_spin: gtk::SpinButton = loaded.builder.object("max_spin").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(min_spin.value(), 1.0);
            assert_eq!(max_spin.value(), 20.0);
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Shown: 5"));
            let default_output = work_dir.join("UpSetPlot.png");
            assert_eq!(
                result,
                format!(
                    "# UpSet Plot\nSets: 4\nIDs: 6\nCombinations: 5\nShown: 5\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[UpSet] Done."));
            assert!(
                log.contains(&format!("[UpSet] Plotting {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[UpSet] 4 sets, 5 combinations, 5 shown"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[UpSet] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            min_spin.set_value(2.0);
            max_spin.set_value(2.0);
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Shown: 2"));
            assert_eq!(
                result,
                format!(
                    "# UpSet Plot\nSets: 4\nIDs: 6\nCombinations: 5\nShown: 2\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[UpSet] Error: select a set file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // UpSet Plot (Batch): pasted file paths with default UpSetBatch.png,
        // then a list file with the paste ignored and a custom output, then
        // file-list and minimum-file validation errors.
        {
            let loaded = load_page_in(&["Graphics", "Venn and Upset Plot"], "UpSet Plot (Batch)");
            super::setup(&loaded.builder, &window, "UpSet Plot (Batch)")
                .expect("UpSet Plot (Batch) setup should find all widgets");
            let work_dir = temp_path("upset-batch-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let first = work_dir.join("A.txt");
            let second = work_dir.join("B.txt");
            let list = work_dir.join("files.txt");
            std::fs::write(&first, "a\nb\nc\n").unwrap();
            std::fs::write(&second, "b\nc\nd\n").unwrap();
            std::fs::write(
                &list,
                format!("{}\n{}\n", first.display(), second.display()),
            )
            .unwrap();
            let list_entry: gtk::Entry = loaded.builder.object("list_entry").unwrap();
            let files_view: gtk::TextView = loaded.builder.object("files_textview").unwrap();
            let min_spin: gtk::SpinButton = loaded.builder.object("min_spin").unwrap();
            let max_spin: gtk::SpinButton = loaded.builder.object("max_spin").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(min_spin.value(), 1.0);
            assert_eq!(max_spin.value(), 20.0);
            files_view
                .buffer()
                .set_text(&format!("{}\n{}\n", first.display(), second.display()));
            output_entry.set_text("");
            run_button.emit_clicked();
            let result =
                wait_for_result(&result_view, |text| text.contains("Intersections shown: 3"));
            let default_output = work_dir.join("UpSetBatch.png");
            assert_eq!(
                result,
                format!(
                    "# UpSet Plot (Batch)\nSets: 2\nCombinations: 3\nIntersections shown: 3\nIDs: 4\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[UpSetBatch] Done."));
            assert!(
                log.contains("[UpSetBatch] Building 2 set(s) ..."),
                "{log:?}"
            );
            assert!(log.contains("[UpSetBatch] A.txt: 3 ID(s)"), "{log:?}");
            assert!(log.contains("[UpSetBatch] B.txt: 3 ID(s)"), "{log:?}");
            assert!(
                log.contains("[UpSet] 2 sets, 3 combinations, 3 shown"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[UpSet] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            list_entry.set_text(&list.to_string_lossy());
            files_view.buffer().set_text("IGNORED.txt\n");
            max_spin.set_value(2.0);
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result =
                wait_for_result(&result_view, |text| text.contains("Intersections shown: 2"));
            assert_eq!(
                result,
                format!(
                    "# UpSet Plot (Batch)\nSets: 2\nCombinations: 3\nIntersections shown: 2\nIDs: 4\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            list_entry.set_text(&work_dir.join("missing.txt").to_string_lossy());
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[UpSetBatch] Error: file list not found.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            list_entry.set_text("");
            files_view.buffer().set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[UpSetBatch] Error: provide at least two ID list files.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Venn: default VennDiagram.png with the default title, then a custom
        // title and suffix completion, then missing-input and five-set errors.
        {
            let loaded = load_page_in(
                &["Graphics", "Venn and Upset Plot"],
                "Venn (Up to Six Sets)",
            );
            super::setup(&loaded.builder, &window, "Venn (Up to Six Sets)")
                .expect("Venn setup should find all widgets");
            let work_dir = temp_path("venn-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("sets.txt");
            std::fs::write(&input, "#A\na\nb\nc\n#B\nb\nc\nd\n").unwrap();
            let five = work_dir.join("five.txt");
            std::fs::write(&five, "#A\na\n#B\nb\n#C\nc\n#D\nd\n#E\ne\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(title_entry.text(), "Venn Diagram");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[Venn] Error: select a set file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let default_output = work_dir.join("VennDiagram.png");
            let result =
                wait_for_result(&result_view, |text| text.contains("Venn Diagram\nSets: 2"));
            assert_eq!(
                result,
                format!(
                    "# Venn Diagram\nSets: 2\nIDs: 4\nRegions: 3\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[Venn] Done."));
            assert!(
                log.contains("[Venn] 2 sets, 4 unique IDs, 3 region(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Venn] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            title_entry.set_text("Custom Venn");
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Sets: 2"));
            assert_eq!(
                result,
                format!(
                    "# Venn Diagram\nSets: 2\nIDs: 4\nRegions: 3\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text(&five.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Venn Diagram\n\nError:\nVenn diagrams are drawn for two to four sets; for five or more sets use UpSet Plot (Up to Any Sets).\n"
            );
            let log = wait_for_result(&log_view, |text| text.contains("five or more"));
            assert!(log.contains("[Venn] Error:"), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Simple HMM Search: default output next to the protein FASTA, then an
        // explicit output path, then a missing-input and unmatched-ID error.
        {
            let loaded = load_page_in(&["Others"], "Simple HMM Search");
            super::setup(&loaded.builder, &window, "Simple HMM Search")
                .expect("Simple HMM Search setup should find all widgets");
            let work_dir = temp_path("hmm-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let fixture_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("tests")
                .join("fixtures")
                .join("simple_hmm_search");
            let protein = work_dir.join("proteins.faa");
            std::fs::copy(fixture_dir.join("proteins.faa"), &protein).unwrap();
            let aaa = std::fs::read_to_string(fixture_dir.join("AAA_pfam.hmm")).unwrap();
            let ank = std::fs::read_to_string(fixture_dir.join("Ank_pfam.hmm")).unwrap();
            let hmms = work_dir.join("combined.hmm");
            std::fs::write(&hmms, format!("{aaa}\n{ank}")).unwrap();
            let ids = work_dir.join("ids.txt");
            std::fs::write(&ids, "PF00004\n").unwrap();
            let protein_entry: gtk::Entry = loaded.builder.object("protein_entry").unwrap();
            let id_list_entry: gtk::Entry = loaded.builder.object("id_list_entry").unwrap();
            let hmm_entry: gtk::Entry = loaded.builder.object("hmm_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[HMMSearch] Error: select a protein FASTA file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            protein_entry.set_text(&protein.to_string_lossy());
            id_list_entry.set_text(&ids.to_string_lossy());
            hmm_entry.set_text(&hmms.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let default_output = work_dir.join("TBtools.SimpleHMM.Result.xls");
            let result = wait_for_result(&result_view, |text| text.contains("Output:"));
            assert_eq!(
                result,
                format!(
                    "# Simple HMM Search\nPfam IDs: 1/1\nModels: 1\nSequences: 5\nHits: 3\nDomains: 4\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[HMMSearch] Done."));
            assert!(
                log.contains("[HMMSearch] AAA: 3 hit(s), 4 domain(s)."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            let custom_output = work_dir.join("custom.table");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Output:"));
            assert_eq!(
                result,
                format!(
                    "# Simple HMM Search\nPfam IDs: 1/1\nModels: 1\nSequences: 5\nHits: 3\nDomains: 4\nOutput: {}\n",
                    custom_output.display()
                )
            );
            assert!(custom_output.is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            std::fs::write(&ids, "PF99999\n").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error:"));
            assert_eq!(
                result,
                "# Simple HMM Search\n\nError:\nNo HMM models matched the Pfam ID list.\n"
            );
            let log = wait_for_result(&log_view, |text| {
                text.contains("[HMMSearch] Error: No HMM models matched the Pfam ID list.")
            });
            assert!(
                log.contains("[HMMSearch] Warning: no HMM record matched Pfam ID 'PF99999'."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // ORF Prediction: Complete/Partial Single Mode, Complete Batch Mode,
        // Batch Translate CDS and Six Frame Translate.
        {
            let loaded = load_page_in(
                &["Sequence Toolkit", "ORF Prediction"],
                "Complete/Partial ORF Predict (Single Mode)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Complete/Partial ORF Predict (Single Mode)",
            )
            .expect("Complete/Partial ORF Predict (Single Mode) setup should find all widgets");
            let input_view: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let start_check: gtk::CheckButton = loaded.builder.object("start_codon_check").unwrap();
            let stop_check: gtk::CheckButton = loaded.builder.object("stop_codon_check").unwrap();
            let min_entry: gtk::Entry = loaded.builder.object("min_pep_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(start_check.is_active());
            assert!(stop_check.is_active());
            assert_eq!(min_entry.text().as_str(), "30");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[ORFSingle] Error: Input sequence is empty.")
            });
            assert!(
                log.contains("[ORFSingle] Error: Input sequence is empty."),
                "{log:?}"
            );

            input_view
                .buffer()
                .set_text(">seq1 desc\nATGGCCACCGGTTAA\n>seq2\nATG\n");
            min_entry.set_text("abc");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Min Pep Len must be a positive integer, got 'abc'.")
            });
            assert!(
                log.contains(
                    "[ORFSingle] Error: Min Pep Len must be a positive integer, got 'abc'."
                ),
                "{log:?}"
            );
            min_entry.set_text("3");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("ORFs=1"));
            assert_eq!(
                result,
                "# Sequence: seq1 desc (15 bp); startCodon=True; stopCodon=True; min_pep_len=3; ORFs=1\n\n#ORF info\nORF{start=0, end=15, frame=1, length=15, info=, pep=MATG*}\n>nt\nATGGCCACCGGTTAA\n>aa\nMATG*\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[ORFSingle] Warning: 2 FASTA records found; Single Mode uses only the first record."),
                "{log:?}"
            );
            assert!(
                log.contains("[ORFSingle] Starting: seq1 desc (15 nt), startCodon=True, stopCodon=True, min_pep_len=3"),
                "{log:?}"
            );
            assert!(
                log.contains("[ORFSingle] Finished: 1 ORF(s) found in seq1 desc."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
        }
        {
            let work_dir = temp_path("orf-batch-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            let valid = format!("ATG{}TAA", "GCC".repeat(33));
            std::fs::write(&input, format!(">seq1 desc\n{valid}\n>seq2\nCCCCCC\n")).unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "ORF Prediction"],
                "Complete ORF Predict (Batch Mode)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Complete ORF Predict (Batch Mode)",
            )
            .expect("Complete ORF Predict (Batch Mode) setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[ORFBatch] Error: Input FASTA file not found: (not set)")
            });
            assert!(
                log.contains("[ORFBatch] Error: Input FASTA file not found: (not set)"),
                "{log:?}"
            );
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Output files must not overwrite the input file.")
            });
            assert!(
                log.contains("[ORFBatch] Error: Output files must not overwrite the input file."),
                "{log:?}"
            );
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("# NoORF IDs (1)"));
            let resolved = work_dir.join("input.ORF.fa");
            assert_eq!(output_entry.text().as_str(), resolved.to_string_lossy());
            assert!(
                result.starts_with("# CDS (1 record(s))\n>seq1 predicted ORF\n"),
                "{result:?}"
            );
            assert!(
                result.contains("\n# Protein (1 record(s))\n>seq1 predicted ORF protein\n"),
                "{result:?}"
            );
            assert!(result.ends_with("\n# NoORF IDs (1)\nseq2\n"), "{result:?}");
            assert!(resolved.is_file());
            assert!(work_dir.join("input.ORF.fa.Pep.fa").is_file());
            assert_eq!(
                std::fs::read_to_string(work_dir.join("input.ORF.fa.NoORF")).unwrap(),
                "seq2\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[ORFBatch] Starting: {}, minimum ORF length=33 aa -> {}",
                    input.display(),
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[ORFBatch] Finished: 2 sequence(s); 1 predicted ORF(s) and 1 sequence(s) without a valid ORF. Minimum ORF length: 33 aa.\n[ORFBatch] Output files:\n  {}\n  {}.Pep.fa\n  {}.NoORF",
                    resolved.display(),
                    resolved.display(),
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }
        {
            let work_dir = temp_path("orf-translate-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("cds.fa");
            std::fs::write(&input, ">cds1\nATGGCCTAA\n>cds2\nATGGCCA\n").unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "ORF Prediction"],
                "Batch Translate CDS to Protein",
            );
            super::setup(&loaded.builder, &window, "Batch Translate CDS to Protein")
                .expect("Batch Translate CDS to Protein setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[TranslateCDS] Error: Input FASTA file not found: (not set)")
            });
            assert!(
                log.contains("[TranslateCDS] Error: Input FASTA file not found: (not set)"),
                "{log:?}"
            );
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(
                    "[TranslateCDS] Error: Output file must not overwrite the input file.",
                )
            });
            assert!(
                log.contains(
                    "[TranslateCDS] Error: Output file must not overwrite the input file."
                ),
                "{log:?}"
            );
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains(">cds2\nMA\n"));
            let resolved = work_dir.join("cds_protein.fasta");
            assert_eq!(result, ">cds1\nMA*\n>cds2\nMA\n");
            assert_eq!(output_entry.text().as_str(), resolved.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&resolved).unwrap(),
                ">cds1\nMA*\n>cds2\nMA\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[TranslateCDS] Starting: {} -> {}",
                    input.display(),
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[TranslateCDS] Finished: 2 sequence(s) translated.\n[TranslateCDS] Warning: 1 sequence(s) had extra bases after the last complete codon; those bases were ignored.\n[TranslateCDS] Output written to: {}",
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }
        {
            let work_dir = temp_path("orf-six-frame-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let input = work_dir.join("input.fa");
            std::fs::write(&input, ">seq1\nATGGCCACCGGTTAA\n").unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "ORF Prediction"],
                "Six Frame Translate",
            );
            super::setup(&loaded.builder, &window, "Six Frame Translate")
                .expect("Six Frame Translate setup should find all widgets");
            let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let input_textview: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_notebook.set_current_page(Some(1));
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[SixFrame] Error: Paste Input is empty.")
            });
            assert!(
                log.contains("[SixFrame] Error: Paste Input is empty."),
                "{log:?}"
            );
            input_notebook.set_current_page(Some(0));
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[SixFrame] Error: Input FASTA file not found: (not set)")
            });
            assert!(
                log.contains("[SixFrame] Error: Input FASTA file not found: (not set)"),
                "{log:?}"
            );
            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("Output files must not overwrite the input file.")
            });
            assert!(
                log.contains("[SixFrame] Error: Output files must not overwrite the input file."),
                "{log:?}"
            );

            input_notebook.set_current_page(Some(1));
            input_textview.buffer().set_text(">seq1\nATGGCCACCGGTTAA\n");
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("# Longest ORF per sequence")
            });
            assert!(
                result.contains("# Six-frame translations (1 sequence(s))\n>seq1 - frame 1\nMATG*\n>seq1 - frame 2\nWPPV\n"),
                "{result:?}"
            );
            assert!(
                result.ends_with("\n# Longest ORF per sequence\n>seq1 - frame -1\nLTGGH\n"),
                "{result:?}"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[SixFrame] Starting: Paste Input (Result only)"),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[SixFrame] Finished: 1 sequence(s), 6 frame translation record(s) and 1 longest-ORF record(s)."
                ),
                "{log:?}"
            );

            input_notebook.set_current_page(Some(0));
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let resolved = work_dir.join("input.six_frame.fa");
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[SixFrame] Output files:\n  {}\n  {}.LongestORF",
                    resolved.display(),
                    resolved.display()
                ))
            });
            assert_eq!(output_entry.text().as_str(), resolved.to_string_lossy());
            assert!(resolved.is_file());
            assert_eq!(
                std::fs::read_to_string(format!("{}.LongestORF", resolved.display())).unwrap(),
                ">seq1 - frame -1\nLTGGH\n"
            );
            assert!(
                log.contains(&format!(
                    "[SixFrame] Starting: {} -> {}",
                    input.display(),
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // NCBI Sequence Download (Basic): validation, output-directory
        // fallback, duplicate logging and a stubbed NCBI E-utilities run.
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;

            let work_dir = temp_path("ncbi-basic-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "NCBI Sequence Fetch"],
                "NCBI Sequence Download (Basic)",
            );
            super::setup(&loaded.builder, &window, "NCBI Sequence Download (Basic)")
                .expect("NCBI Sequence Download (Basic) setup should find all widgets");
            let id_view: gtk::TextView = loaded.builder.object("id_textview").unwrap();
            let format_dropdown: gtk::DropDown =
                loaded.builder.object("seqformat_dropdown").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[Basic] Error: The ID list is empty.")
            });
            assert!(
                log.contains("[Basic] Error: The ID list is empty."),
                "{log:?}"
            );

            let many_ids = (0..101)
                .map(|index| format!("ID{index}"))
                .collect::<Vec<_>>()
                .join("\n");
            id_view.buffer().set_text(&many_ids);
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[Basic] Error: 101 queries found; Basic mode supports at most 100.")
            });
            assert!(
                log.contains("[Basic] Error: 101 queries found; Basic mode supports at most 100. Use Bulk NCBI Sequence Download (Advanced) for larger lists."),
                "{log:?}"
            );

            id_view.buffer().set_text("TESTID");
            let missing = work_dir.join("missing").join("result.fasta");
            output_entry.set_text(&missing.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[Basic] Error: Output directory does not exist:")
            });
            assert!(
                log.contains(&format!(
                    "[Basic] Error: Output directory does not exist: {}",
                    missing.parent().unwrap().display()
                )),
                "{log:?}"
            );

            let stub = work_dir.join("curl-stub");
            let stub_script = "#!/bin/sh\nurl=\"\"\nfor arg in \"$@\"; do\n  url=\"$arg\"\ndone\ncase \"$url\" in\n  *esearch.fcgi*)\n    printf '%s\\n' '{\"esearchresult\":{\"idlist\":[\"12345\"],\"count\":\"1\",\"querytranslation\":\"TESTID\"}}' ;;\n  *efetch.fcgi*)\n    printf '>NC_000001.1 Test sequence\\nACGTACGT\\n' ;;\n  *)\n    printf 'unexpected\\n' >&2\n    exit 1 ;;\nesac\n";
            std::fs::write(&stub, stub_script).unwrap();
            std::fs::set_permissions(&stub, std::fs::Permissions::from_mode(0o755)).unwrap();
            let _curl_guard = TestEnvGuard::set("GNTOOLS_NCBI_CURL", stub.as_os_str());
            let _email_guard = TestEnvGuard::set("GNTOOLS_NCBI_EMAIL", std::ffi::OsStr::new(""));
            let _key_guard = TestEnvGuard::set("GNTOOLS_NCBI_API_KEY", std::ffi::OsStr::new(""));

            id_view.buffer().set_text("TESTID\nTESTID\n");
            output_entry.set_text(&work_dir.to_string_lossy());
            format_dropdown.set_selected(0);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains(">NC_000001.1 Test sequence")
            });
            assert_eq!(result, ">NC_000001.1 Test sequence\nACGTACGT\n");
            let resolved_output = work_dir.join("ncbi_basic.fasta");
            assert_eq!(
                output_entry.text().as_str(),
                resolved_output.to_string_lossy()
            );
            assert_eq!(
                std::fs::read_to_string(&resolved_output).unwrap(),
                ">NC_000001.1 Test sequence\nACGTACGT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[Basic] Dropped 1 duplicate ID(s)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Basic] Starting: 1 ID(s), format=fasta -> {}",
                    resolved_output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[Basic] TESTID: 1 record(s) fetched (NC_000001.1)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Basic] Finished: 1 record(s) from 1 ID(s); 0 ID(s) failed.\n[Basic] Output written to: {}",
                    resolved_output.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Bulk NCBI Sequence Download (Advanced): validation, output-directory
        // fallback and a stubbed E-utilities run without a 100-ID limit.
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;

            let work_dir = temp_path("bulk-ncbi-advanced-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "NCBI Sequence Fetch"],
                "Bulk NCBI Sequence Download (Advanced)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Bulk NCBI Sequence Download (Advanced)",
            )
            .expect("Bulk NCBI Sequence Download (Advanced) setup should find all widgets");
            let id_view: gtk::TextView = loaded.builder.object("id_textview").unwrap();
            let format_dropdown: gtk::DropDown =
                loaded.builder.object("seqformat_dropdown").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[Advanced] Error: The ID list is empty.")
            });
            assert!(
                log.contains("[Advanced] Error: The ID list is empty."),
                "{log:?}"
            );

            let stub = work_dir.join("curl-stub");
            let stub_script = "#!/bin/sh\nurl=\"\"\nfor arg in \"$@\"; do\n  url=\"$arg\"\ndone\ncase \"$url\" in\n  *esearch.fcgi*)\n    printf '%s\\n' '{\"esearchresult\":{\"idlist\":[\"12345\"],\"count\":\"1\",\"querytranslation\":\"NC_000001.1\"}}' ;;\n  *efetch.fcgi*)\n    printf '>NC_000001.1 Test sequence\\nACGTACGT\\n' ;;\n  *)\n    printf 'unexpected\\n' >&2\n    exit 1 ;;\nesac\n";
            std::fs::write(&stub, stub_script).unwrap();
            std::fs::set_permissions(&stub, std::fs::Permissions::from_mode(0o755)).unwrap();
            let _curl_guard = TestEnvGuard::set("GNTOOLS_NCBI_CURL", stub.as_os_str());
            let _email_guard = TestEnvGuard::set("GNTOOLS_NCBI_EMAIL", std::ffi::OsStr::new(""));
            let _key_guard = TestEnvGuard::set("GNTOOLS_NCBI_API_KEY", std::ffi::OsStr::new(""));

            id_view.buffer().set_text("NC_000001.1\n");
            output_entry.set_text(&work_dir.to_string_lossy());
            format_dropdown.set_selected(0);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains(">NC_000001.1 Test sequence")
            });
            assert_eq!(result, ">NC_000001.1 Test sequence\nACGTACGT\n");
            let resolved = work_dir.join("ncbi_advanced.fasta");
            assert_eq!(output_entry.text().as_str(), resolved.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&resolved).unwrap(),
                ">NC_000001.1 Test sequence\nACGTACGT\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[Advanced] Starting: 1 ID(s), seqtype=nuccore, format=fasta, greedy=False -> {}",
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[Advanced] NC_000001.1: 1 record(s) fetched (NC_000001.1)."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[Advanced] Finished: 1 record(s) from 1 ID(s); 0 ID(s) failed.\n[Advanced] Output written to: {}",
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // NCBI Smart Mixed-ID Fetch: validation, report/audit files and a
        // stubbed GeneID -> gene -> ELink -> protein/FASTA fetch.
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;

            let work_dir = temp_path("smart-fetch-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "NCBI Sequence Fetch"],
                "NCBI Smart Mixed-ID Fetch (Detect+Convert)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "NCBI Smart Mixed-ID Fetch (Detect+Convert)",
            )
            .expect("NCBI Smart Mixed-ID Fetch (Detect+Convert) setup should find all widgets");
            let id_view: gtk::TextView = loaded.builder.object("id_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_dir_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[SmartFetch] Error: The mixed ID list is empty.")
            });
            assert!(
                log.contains("[SmartFetch] Error: The mixed ID list is empty."),
                "{log:?}"
            );

            id_view.buffer().set_text("GeneID:7157\n");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[SmartFetch] Error: Output directory not found: (not set)")
            });
            assert!(
                log.contains("[SmartFetch] Error: Output directory not found: (not set)"),
                "{log:?}"
            );

            let stub = work_dir.join("curl-stub");
            let stub_script = "#!/bin/sh\nurl=\"\"\nfor arg in \"$@\"; do\n  url=\"$arg\"\ndone\ncase \"$url\" in\n  *esearch.fcgi*)\n    printf '%s\\n' '{\"esearchresult\":{\"idlist\":[\"7157\"]}}' ;;\n  *elink.fcgi*)\n    printf '%s\\n' '{\"linksets\":[{\"linksetdbs\":[{\"links\":[\"111\"]}]}]}' ;;\n  *efetch.fcgi*)\n    printf '>NP_000546.2 Test protein\\nMEEPQ\\n' ;;\n  *)\n    printf 'unexpected\\n' >&2\n    exit 1 ;;\nesac\n";
            std::fs::write(&stub, stub_script).unwrap();
            std::fs::set_permissions(&stub, std::fs::Permissions::from_mode(0o755)).unwrap();
            let _home_guard = TestEnvGuard::set("HOME", work_dir.as_os_str());
            let _slow_guard =
                TestEnvGuard::set("GNTOOLS_SMART_MAX_RECORDS", std::ffi::OsStr::new("10"));
            let _curl_guard = TestEnvGuard::set("GNTOOLS_NCBI_CURL", stub.as_os_str());
            let _email_guard = TestEnvGuard::set("GNTOOLS_NCBI_EMAIL", std::ffi::OsStr::new(""));
            let _key_guard = TestEnvGuard::set("GNTOOLS_NCBI_API_KEY", std::ffi::OsStr::new(""));

            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("GeneID:7157\tgene\tgene\tprotein\t111\tNP_000546.2\t1\tOK\t")
            });
            assert_eq!(
                result,
                "Input_ID\tDetected_Type\tSource_DB\tTarget_DB\tTarget_UIDs\tFetched_IDs\tRecords\tStatus\tMessage\nGeneID:7157\tgene\tgene\tprotein\t111\tNP_000546.2\t1\tOK\t\n"
            );
            assert_eq!(
                std::fs::read_to_string(work_dir.join("smart_fetch.fa")).unwrap(),
                ">NP_000546.2 Test protein\nMEEPQ\n"
            );
            assert!(work_dir.join("smart_fetch_report.tsv").is_file());
            assert!(work_dir.join("smart_fetch_audit.txt").is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[SmartFetch] Starting: 1 ID(s), target=protein, format=fasta, max_records=10 -> {}",
                    work_dir.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("[SmartFetch] GeneID:7157: OK, 1 record(s) (NP_000546.2)"),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[SmartFetch] Finished: 1 record(s) from 1 ID(s); 0 ID(s) produced no sequence."
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // GenBank to Fasta: file/paste validation, GenBank parsing, output
        // directory fallback and Result/Log wiring.
        {
            let work_dir = temp_path("genbank-to-fasta-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "NCBI Sequence Fetch"],
                "GenBank to Fasta",
            );
            super::setup(&loaded.builder, &window, "GenBank to Fasta")
                .expect("GenBank to Fasta setup should find all widgets");
            let notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let input_view: gtk::TextView = loaded.builder.object("input_textview").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GenBankToFasta] Error: Input file not found: (not set)")
            });
            assert!(
                log.contains("[GenBankToFasta] Error: Input file not found: (not set)"),
                "{log:?}"
            );
            notebook.set_current_page(Some(1));
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GenBankToFasta] Error: Paste Input is empty.")
            });
            assert!(
                log.contains("[GenBankToFasta] Error: Paste Input is empty."),
                "{log:?}"
            );
            input_entry.set_text("");
            input_view.buffer().set_text(
                "LOCUS       NM_000240.4              6 bp    mRNA    linear   PRI 01-JAN-2020\nDEFINITION  Homo sapiens test.\nORIGIN\n        1 atggcc\n//\n",
            );
            output_entry.set_text(&work_dir.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains(">NM_000240.4 Homo sapiens test")
            });
            assert_eq!(result, ">NM_000240.4 Homo sapiens test\nATGGCC\n");
            let resolved = work_dir.join("genbank.fasta");
            assert_eq!(output_entry.text().as_str(), resolved.to_string_lossy());
            assert_eq!(
                std::fs::read_to_string(&resolved).unwrap(),
                ">NM_000240.4 Homo sapiens test\nATGGCC\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GenBankToFasta] Starting: Paste Input (detected genbank) -> {}",
                    resolved.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains(
                    "[GenBankToFasta] Finished: 1 record(s) converted.\n[GenBankToFasta] Output written to:"
                ),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Primer Check (Simple e-PCR): default example, primer/subject
        // validation, mismatch validation and product output.
        {
            let work_dir = temp_path("primer-check-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let subject = work_dir.join("subject.fa");
            std::fs::write(&subject, ">subject one\nTTTTACGTACGTGGGG\n").unwrap();
            let loaded = load_page_in(&["Sequence Toolkit"], "Primer Check (Simple e-PCR)");
            super::setup(&loaded.builder, &window, "Primer Check (Simple e-PCR)")
                .expect("Primer Check (Simple e-PCR) setup should find all widgets");
            let primer_view: gtk::TextView = loaded.builder.object("primer_textview").unwrap();
            let subject_entry: gtk::Entry = loaded.builder.object("subject_entry").unwrap();
            let max_entry: gtk::Entry = loaded.builder.object("max_mismatch_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(max_entry.text(), "0");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[PrimerCheck] Error: No primer records found.")
            });
            assert!(
                log.contains("[PrimerCheck] Error: No primer records found."),
                "{log:?}"
            );
            primer_view.buffer().set_text("F1\tACGT\nR1\tCCCC\n");
            subject_entry.set_text(&subject.to_string_lossy());
            max_entry.set_text("x");
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[PrimerCheck] Error: Max Mismatch in Each Primer")
            });
            assert!(
                log.contains(
                    "[PrimerCheck] Error: Max Mismatch in Each Primer must be a non-negative integer, got 'x'."
                ),
                "{log:?}"
            );
            max_entry.set_text("0");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.contains("F1\tsubject\t+\t4--ACGT")
            });
            assert!(
                result.starts_with("F1\tsubject\t+\t4--ACGT-->>>>>>>"),
                "{result:?}"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[PrimerCheck] F1/R1: 2 product(s)."),
                "{log:?}"
            );
            assert!(
                log.contains("[PrimerCheck] Finished: 2 product(s) from 1 of 1 primer pair(s)."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Gene Family Gene Structure Error Detect: validation, default output
        // table path and the stubbed DIAMOND/GSAQ pipeline in the GTK page.
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;

            let work_dir = temp_path("gene-family-structure-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let gff = work_dir.join("test.gff3");
            let genome = work_dir.join("genome.fa");
            std::fs::write(
                &gff,
                "##gff-version 3\nchr1\ttest\tmRNA\t1\t140\t.\t+\t.\tID=gene1\nchr1\ttest\tCDS\t1\t80\t.\t+\t0\tID=cds1;Parent=gene1\nchr1\ttest\tCDS\t101\t140\t.\t+\t0\tID=cds2;Parent=gene1\nchr2\ttest\tmRNA\t1\t130\t.\t+\t.\tID=gene2\nchr2\ttest\tCDS\t1\t70\t.\t+\t0\tID=cds3;Parent=gene2\nchr2\ttest\tCDS\t81\t130\t.\t+\t1\tID=cds4;Parent=gene2\n",
            )
            .unwrap();
            std::fs::write(
                &genome,
                format!(">chr1\n{}\n>chr2\n{}\n", "ATG".repeat(50), "CCC".repeat(50)),
            )
            .unwrap();
            let diamond = work_dir.join("diamond");
            std::fs::write(
                &diamond,
                "#!/bin/sh\ncase \"$1\" in\n  makedb) exit 0 ;;\n  blastp) printf 'gene1\\tgene2\\t95.0\\t100\\t5\\t0\\t1\\t100\\t1\\t100\\t1e-50\\t200.0\\n' > hits.tsv; exit 0 ;;\n  *) exit 1 ;;\nesac\n",
            )
            .unwrap();
            std::fs::set_permissions(&diamond, std::fs::Permissions::from_mode(0o755)).unwrap();
            let loaded = load_page_in(
                &["Sequence Toolkit", "GFF3/GTF Manipulate"],
                "Gene Family Gene Structure Error Detect",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Gene Family Gene Structure Error Detect",
            )
            .expect("Gene Family Gene Structure Error Detect setup should find all widgets");
            let gff_entry: gtk::Entry = loaded.builder.object("gff_entry").unwrap();
            let genome_entry: gtk::Entry = loaded.builder.object("genome_entry").unwrap();
            let list_entry: gtk::Entry = loaded.builder.object("cds_list_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GeneFamilyAssess] Error: annotation file not found: (not set)")
            });
            assert!(
                log.contains("[GeneFamilyAssess] Error: annotation file not found: (not set)"),
                "{log:?}"
            );
            gff_entry.set_text(&gff.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains("[GeneFamilyAssess] Error: genome FASTA not found: (not set)")
            });
            assert!(
                log.contains("[GeneFamilyAssess] Error: genome FASTA not found: (not set)"),
                "{log:?}"
            );
            genome_entry.set_text(&genome.to_string_lossy());
            let missing_list = work_dir.join("missing.list");
            list_entry.set_text(&missing_list.to_string_lossy());
            run_button.emit_clicked();
            let log = wait_for_result(&log_view, |text| {
                text.contains(&format!(
                    "[GeneFamilyAssess] Error: CDS ID list not found: {}",
                    missing_list.display()
                ))
            });
            assert!(
                log.contains(&format!(
                    "[GeneFamilyAssess] Error: CDS ID list not found: {}",
                    missing_list.display()
                )),
                "{log:?}"
            );
            list_entry.set_text("");
            let _diamond_guard =
                TestEnvGuard::set("GNTOOLS_GENE_FAMILY_DIAMOND", diamond.as_os_str());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Genes assessed: 1"));
            let output = work_dir.join("test.GSAQ.assess.txt");
            assert!(
                result.starts_with("# Gene Family Gene Structure Error Detect\n"),
                "{result:?}"
            );
            assert!(
                result.contains(&format!("Annotation: {}", gff.display())),
                "{result:?}"
            );
            assert!(
                result.contains(&format!("Genome: {}", genome.display())),
                "{result:?}"
            );
            assert!(
                result.contains("CDS ID list: (all transcripts)"),
                "{result:?}"
            );
            assert!(
                result.contains(&format!("GSAQ table: {}", output.display())),
                "{result:?}"
            );
            assert!(
                result.contains("=== Comprehensive Gene Annotation Scoring Results ==="),
                "{result:?}"
            );
            assert!(
                result.contains("Average Quality Score: 0.3122"),
                "{result:?}"
            );
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                "QueryGene\tQualityScore\tPairCount\tRank\ngene1\t0.312153\t1\t1\n"
            );
            assert_eq!(
                std::fs::read_to_string(work_dir.join("test.GSAQ.assess_quality_distribution.tab"))
                    .unwrap(),
                "PairID\tQueryGene\tSubjectGene\tSequenceIdentity\tAlignmentLength\tMismatches\tGapOpens\tQueryStart\tQueryEnd\tSubjectStart\tSubjectEnd\tEValue\tBitScore\tOverallSimilarity\tQualityCategory\tCodonPhaseScore\tLengthPatternScore\tEditDistanceScore\npair_001\tgene1\tgene2\t95.00\t100\t5\t0\t1\t100\t1\t100\t1e-50\t200.0\t71.72\tMEDIUM\t0.250\t0.919\t0.750\n"
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!(
                    "[GeneFamilyAssess] Starting: {} + {} -> {}",
                    gff.display(),
                    genome.display(),
                    output.display()
                )),
                "{log:?}"
            );
            assert!(
                log.contains("Successfully loaded 1 homologous gene pairs."),
                "{log:?}"
            );
            assert!(
                log.contains("[GeneFamilyAssess] Finished: 1 gene(s), high 0, medium 0, low 1."),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GeneFamilyAssess] Table: {}", output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // One Step Build a ML Tree: stub MUSCLE/trimAL/IQ-TREE tools, option
        // wiring, default output prefix and missing-input validation.
        #[cfg(unix)]
        {
            let work_dir = temp_path("ml-tree-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let tools = super::one_step_ml_tree::install_test_tools(&work_dir).unwrap();
            let loaded = load_page_in(&["Others", "Phylogenetics"], "One Step Build a ML Tree");
            super::one_step_ml_tree::setup_with_tools(&loaded.builder, &window, Some(tools))
                .expect("One Step Build a ML Tree setup should find all widgets");
            let input = work_dir.join("input.fa");
            std::fs::write(
                &input,
                ">A\nACGTACGTACGTACGTACGTACGTACGTAC\n>B\nACGTACGTACGTACGTACGTACGTACGTAT\n>C\nACGTACGTACGTACGTACGTACGTACGTAG\n>D\nACGTACGTACGTACGTACGTACGTACGTAA\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let model_entry: gtk::Entry = loaded.builder.object("model_entry").unwrap();
            let bootstrap_spin: gtk::SpinButton = loaded.builder.object("bootstrap_spin").unwrap();
            let threads_spin: gtk::SpinButton = loaded.builder.object("threads_spin").unwrap();
            let bootstrap_combo: gtk::DropDown = loaded.builder.object("bootstrap_combo").unwrap();
            let free_rate_check: gtk::CheckButton =
                loaded.builder.object("free_rate_check").unwrap();
            let asc_check: gtk::CheckButton = loaded.builder.object("asc_check").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(model_entry.text(), "Auto");
            assert_eq!(bootstrap_spin.value(), 1000.0);
            assert_eq!(threads_spin.value(), 0.0);
            assert_eq!(bootstrap_combo.selected(), 0);
            assert!(!free_rate_check.is_active());
            assert!(!asc_check.is_active());

            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[MLTree] Error: select an input FASTA file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text("");
            model_entry.set_text("GTR+G");
            threads_spin.set_value(4.0);
            bootstrap_combo.set_selected(1);
            free_rate_check.set_active(true);
            asc_check.set_active(true);
            run_button.emit_clicked();
            let prefix = work_dir.join("input.MLTree");
            let expected = format!(
                "# One Step Build a ML Tree\nModel: GTR+G+R+ASC\nBootstrap: 1000 (Standard)\nThreads: 4\nAlignment: {}.aln\nTrimmed: {}.trimAl.fa\nTree: {}.IQtree.treefile\n\n(A:1,B:1);\n",
                prefix.display(),
                prefix.display(),
                prefix.display(),
            );
            let result = wait_for_result(&result_view, |text| text.contains("Tree:"));
            assert_eq!(result, expected);
            let tree = work_dir.join("input.MLTree.IQtree.treefile");
            assert!(tree.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[MLTree] Done."));
            assert!(log.contains("[MUSCLE] In-process muscle 5.3.0:"), "{log:?}");
            assert!(log.contains("[trimAL] trimAL stub ok"), "{log:?}");
            assert!(
                log.contains("[IQ-TREE] IQ-TREE stub model GTR+G+R+ASC"),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Layout Heatmap: default LayoutHeatMap.png output with a layout file,
        // renaming map and missing-sample log, then layout and renaming
        // validation errors.
        {
            let loaded = load_page_in(&["Graphics", "HeatMap Illustrator"], "Layout Heatmap");
            super::setup(&loaded.builder, &window, "Layout Heatmap")
                .expect("Layout Heatmap setup should find all widgets");
            let work_dir = temp_path("layout-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let matrix = work_dir.join("layout.tsv");
            std::fs::write(
                &matrix,
                "gene\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
            )
            .unwrap();
            let layout = work_dir.join("layout.txt");
            std::fs::write(&layout, "S1\tS2\nS3\t\tS4\nS2\tNOPE\tS1\n").unwrap();
            let renaming = work_dir.join("rename.txt");
            std::fs::write(&renaming, "S1\tLeaf\nS2\tStem\nS3\tRoot\nS4\tFlower\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let layout_entry: gtk::Entry = loaded.builder.object("layout_entry").unwrap();
            let renaming_entry: gtk::Entry = loaded.builder.object("renaming_entry").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(title_entry.text().as_str(), "Layout HeatMap");
            input_entry.set_text(&matrix.to_string_lossy());
            layout_entry.set_text(&layout.to_string_lossy());
            renaming_entry.set_text(&renaming.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Layout rows: 3"));
            let output_png = work_dir.join("LayoutHeatMap.png");
            assert_eq!(
                result,
                format!(
                    "# Layout HeatMap\nGenes: 5\nSamples: 6\nLayout rows: 3\nOutput: {}\n",
                    output_png.display()
                )
            );
            assert!(output_png.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[LayoutHeatMap] Done."));
            assert!(
                log.contains("[LayoutHeatMap] Sample not in matrix: NOPE"),
                "{log:?}"
            );
            assert!(
                log.contains("[LayoutHeatMap] 6 sample(s), 3 layout row(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[LayoutHeatMap] Wrote {}", output_png.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            layout_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[LayoutHeatMap] Error: select a sample layout file.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            layout_entry.set_text(&layout.to_string_lossy());
            renaming_entry.set_text(&work_dir.join("missing-rename.txt").to_string_lossy());
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[LayoutHeatMap] Error: renaming map not found.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Basic PCA Analysis: default active checkboxes and PCAplot.png
        // output, then an unscaled run with labels off and suffix completion,
        // then missing-input and malformed-matrix errors.
        {
            let loaded = load_page_in(&["Graphics"], "Basic PCA Analysis");
            super::setup(&loaded.builder, &window, "Basic PCA Analysis")
                .expect("Basic PCA Analysis setup should find all widgets");
            let work_dir = temp_path("pca-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let matrix = work_dir.join("pca.tsv");
            std::fs::write(
                &matrix,
                "feature\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let row_names_check: gtk::CheckButton =
                loaded.builder.object("row_names_check").unwrap();
            let col_names_check: gtk::CheckButton =
                loaded.builder.object("col_names_check").unwrap();
            let scale_check: gtk::CheckButton = loaded.builder.object("scale_check").unwrap();
            let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(row_names_check.is_active());
            assert!(col_names_check.is_active());
            assert!(scale_check.is_active());
            assert!(labels_check.is_active());
            input_entry.set_text(&matrix.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("PC1: 60.10%"));
            let output_png = work_dir.join("PCAplot.png");
            assert_eq!(
                result,
                format!(
                    "# Basic PCA Analysis\nSamples: 4\nFeatures: 5\nPC1: 60.10%\nPC2: 38.55%\nOutput: {}\n",
                    output_png.display()
                )
            );
            assert!(output_png.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[PCA] Done."));
            assert!(
                log.contains(&format!("[PCA] Analysing {} ...", matrix.display())),
                "{log:?}"
            );
            assert!(log.contains("[PCA] 4 sample(s), 5 feature(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[PCA] Wrote {}", output_png.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            scale_check.set_active(false);
            labels_check.set_active(false);
            let custom_output = work_dir.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("PC1: 64.61%"));
            assert_eq!(
                result,
                format!(
                    "# Basic PCA Analysis\nSamples: 4\nFeatures: 5\nPC1: 64.61%\nPC2: 33.93%\nOutput: {}\n",
                    custom_output.with_extension("png").display()
                )
            );
            assert!(custom_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[PCA] Error: select a numeric matrix.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let invalid = work_dir.join("invalid.tsv");
            std::fs::write(&invalid, "feature\tS1\tS2\nG1\t1\n").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Basic PCA Analysis\n\nError:\nRow 2 has 1 value(s), expected 2.\n"
            );
            assert!(
                read_view(&log_view).contains("[PCA] Error: Row 2 has 1 value(s), expected 2.")
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // HeatMap: default HeatMap.png output, then scaled output with a
        // selected colormap and suffix completion, then missing-input and
        // malformed-matrix errors.
        {
            let loaded = load_page_in(&["Graphics", "HeatMap Illustrator"], "HeatMap");
            super::setup(&loaded.builder, &window, "HeatMap")
                .expect("HeatMap setup should find all widgets");
            let work_dir = temp_path("heatmap-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let matrix = work_dir.join("matrix.tsv");
            std::fs::write(
                &matrix,
                "gene\tS1\tS2\tS3\nG1\t1\t2\t3\nG2\t3\t2\t1\nG3\t2\t2\t2\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let scale_check: gtk::CheckButton = loaded.builder.object("scale_check").unwrap();
            let colormap_dropdown: gtk::DropDown =
                loaded.builder.object("colormap_dropdown").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(colormap_dropdown.selected(), 0);
            assert!(!scale_check.is_active());
            assert_eq!(title_entry.text(), "HeatMap");
            input_entry.set_text(&matrix.to_string_lossy());
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Rows: 3"));
            let default_output = work_dir.join("HeatMap.png");
            assert_eq!(
                result,
                format!(
                    "# HeatMap\nRows: 3\nColumns: 3\nRow scaling: off\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[HeatMap] Done."));
            assert!(
                log.contains(&format!("[HeatMap] Drawing {} ...", matrix.display())),
                "{log:?}"
            );
            assert!(log.contains("[HeatMap] 3 row(s) x 3 column(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[HeatMap] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            scale_check.set_active(true);
            colormap_dropdown.set_selected(2);
            title_entry.set_text("Scaled HeatMap");
            let scaled_output = work_dir.join("scaled");
            output_entry.set_text(&scaled_output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Row scaling: on"));
            assert_eq!(
                result,
                format!(
                    "# HeatMap\nRows: 3\nColumns: 3\nRow scaling: on\nOutput: {}\n",
                    scaled_output.with_extension("png").display()
                )
            );
            assert!(scaled_output.with_extension("png").is_file());
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[HeatMap] Error: select a numeric matrix.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let invalid = work_dir.join("invalid.tsv");
            std::fs::write(&invalid, "gene\tS1\nG1\tnope\n").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(result, "# HeatMap\n\nError:\nNon-numeric value on row 2.\n");
            assert!(read_view(&log_view).contains("[HeatMap] Error: Non-numeric value on row 2."));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // DEGs Dist Plot: default DEGsDistPlot.png output, custom number
        // formatting, up/down totals, skip logs, missing-input validation and
        // the no-data error path.
        {
            let loaded = load_page_in(&["Graphics", "Omic Data Viz"], "DEGs Dist Plot");
            super::setup(&loaded.builder, &window, "DEGs Dist Plot")
                .expect("DEGs Dist Plot setup should find all widgets");
            let work_dir = temp_path("degs-dist-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let table = work_dir.join("degs.tsv");
            std::fs::write(&table, "Comp1\t10\t5\nComp2\t20\t7\n").unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let format_entry: gtk::Entry = loaded.builder.object("format_entry").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert_eq!(format_entry.text(), "%.0f");
            assert_eq!(title_entry.text(), "DEGs Dist Plot");
            input_entry.set_text(&table.to_string_lossy());
            format_entry.set_text("%.1f");
            title_entry.set_text("GTK DEGs");
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Comparisons: 2"));
            let output_png = work_dir.join("DEGsDistPlot.png");
            assert_eq!(
                result,
                format!(
                    "# DEGs Dist Plot\nComparisons: 2\nTotal up: 30\nTotal down: 12\nOutput: {}\n",
                    output_png.display()
                )
            );
            assert!(output_png.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[DEGsDist] Done."));
            assert!(
                log.contains(&format!("[DEGsDist] Drawing {} ...", table.display())),
                "{log:?}"
            );
            assert!(log.contains("[DEGsDist] 2 comparison(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[DEGsDist] Wrote {}", output_png.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[DEGsDist] Error: select a DEG count table.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let invalid = work_dir.join("invalid.tsv");
            std::fs::write(&invalid, "# only comments\nshort\t1\n").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# DEGs Dist Plot\n\nError:\nNo data rows found (need group<TAB>up<TAB>down).\n"
            );
            let log = read_view(&log_view);
            assert!(log.contains("[DEGsDist] Skip short line 2"), "{log:?}");
            assert!(
                log.contains("[DEGsDist] Error: No data rows found (need group<TAB>up<TAB>down)."),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Volcano Plot: the full UI moved to the active Omic Data Viz menu
        // path, default VolcanoPlot.png output, up/down/NS counts, log text,
        // missing-input validation and the non-numeric error path.
        {
            let loaded = load_page_in(&["Graphics", "Omic Data Viz"], "Volcano Plot");
            super::setup(&loaded.builder, &window, "Volcano Plot")
                .expect("Volcano Plot setup should find all widgets");
            let work_dir = temp_path("volcano-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let table = work_dir.join("volcano.tsv");
            std::fs::write(
                &table,
                "gene\tFC\tp\nG1\t4\t0.001\nG2\t0.25\t0.0001\nG3\t1.5\t0.02\nG4\t0.125\t0.005\nG5\t2\t0.01\nG6\t0.5\t0.00001\nG7\t8\t0.003\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let log2_check: gtk::CheckButton = loaded.builder.object("log2_check").unwrap();
            let neglogp_check: gtk::CheckButton = loaded.builder.object("neglogp_check").unwrap();
            let pcut_spin: gtk::SpinButton = loaded.builder.object("pcut_spin").unwrap();
            let fccut_spin: gtk::SpinButton = loaded.builder.object("fccut_spin").unwrap();
            let top_spin: gtk::SpinButton = loaded.builder.object("top_spin").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            assert!(neglogp_check.is_active());
            input_entry.set_text(&table.to_string_lossy());
            log2_check.set_active(true);
            pcut_spin.set_value(0.01);
            fccut_spin.set_value(2.0);
            top_spin.set_value(2.0);
            output_entry.set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Points: 7"));
            let output_png = work_dir.join("VolcanoPlot.png");
            assert_eq!(
                result,
                format!(
                    "# Volcano Plot\nPoints: 7\nUp: 2\nDown: 2\nNot significant: 3\nOutput: {}\n",
                    output_png.display()
                )
            );
            assert!(output_png.is_file());
            let log = wait_for_result(&log_view, |text| text.contains("[Volcano] Done."));
            assert!(
                log.contains(&format!("[Volcano] Plotting {} ...", table.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[Volcano] Up: 2, down: 2, not significant: 3"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Volcano] Wrote {}", output_png.display())),
                "{log:?}"
            );
            assert!(run_button.is_sensitive());

            result_view.buffer().set_text("");
            input_entry.set_text("");
            run_button.emit_clicked();
            let _ = wait_for_result(&log_view, |text| {
                text.contains("[Volcano] Error: select a data table.")
            });
            assert_eq!(read_view(&result_view), "");
            assert!(run_button.is_sensitive());

            let invalid = work_dir.join("invalid.tsv");
            std::fs::write(&invalid, "gene\tFC\tp\nG1\t2\tbad\n").unwrap();
            input_entry.set_text(&invalid.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Error"));
            assert_eq!(
                result,
                "# Volcano Plot\n\nError:\nNon-numeric value on line 2.\n"
            );
            assert!(read_view(&log_view).contains("[Volcano] Error: Non-numeric value on line 2."));
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
        }

        // Expression Calculate: default output path with RPKM, then an
        // explicit output file with TPM.
        {
            let loaded = load_page_in(
                &["Others", "Gene Expression"],
                "Expression Calculate (RPKM/FPKM/TPM)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Expression Calculate (RPKM/FPKM/TPM)",
            )
            .expect("Expression Calculate setup should find all widgets");
            let work_dir = temp_path("exprcalc-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let counts = work_dir.join("counts.tsv");
            let lengths = temp_path("exprcalc-lengths.tsv");
            let tpm_output = temp_path("exprcalc-tpm.tab");
            std::fs::write(
                &counts,
                "GeneID\tS1\tS2\tS3\nG1\t10\t20\t30\nG2\t5\t0\t15\nG3\t100\t50\t0\n",
            )
            .unwrap();
            std::fs::write(&lengths, "G1\t1000\nG2\t500\nG3\t2000\n").unwrap();
            let counts_entry: gtk::Entry = loaded.builder.object("counts_entry").unwrap();
            counts_entry.set_text(&counts.to_string_lossy());
            let length_entry: gtk::Entry = loaded.builder.object("length_entry").unwrap();
            length_entry.set_text(&lengths.to_string_lossy());
            let mode_combo: gtk::ComboBoxText = loaded.builder.object("mode_combo").unwrap();
            assert_eq!(mode_combo.active(), Some(0));
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let default_output = work_dir.join("Expression_Normalized.tab");
            assert_eq!(
                result,
                format!(
                    "# Expression Calculate (RPKM)\nGenes: 3\nSamples: 3\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&default_output).unwrap(),
                "GeneID\tS1\tS2\tS3\nG1\t86956.52173913043\t285714.28571428574\t666666.6666666666\nG2\t86956.52173913043\t0.0\t666666.6666666666\nG3\t434782.60869565216\t357142.85714285716\t0.0\n"
            );
            let log = read_view(&log_view);
            assert!(log.contains("[ExprCalc] Calculating RPKM ..."), "{log:?}");
            assert!(
                log.contains("[ExprCalc] RPKM: 3 gene(s), 3 sample(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ExprCalc] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ExprCalc] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            mode_combo.set_active(Some(1));
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            output_entry.set_text(&tpm_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Expression Calculate (TPM)\nGenes: 3\nSamples: 3\nOutput: {}\n",
                    tpm_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&tpm_output).unwrap(),
                "GeneID\tS1\tS2\tS3\nG1\t142857.14285714287\t444444.44444444444\t500000.0\nG2\t142857.14285714287\t0.0\t500000.0\nG3\t714285.7142857143\t555555.5555555555\t0.0\n"
            );
            let log = read_view(&log_view);
            assert!(log.contains("[ExprCalc] Calculating TPM ..."), "{log:?}");
            assert!(
                log.contains("[ExprCalc] TPM: 3 gene(s), 3 sample(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[ExprCalc] Wrote {}", tpm_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ExprCalc] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
            let _ = std::fs::remove_file(lengths);
            let _ = std::fs::remove_file(tpm_output);
        }

        // Expression Correlation: default output and preview, then an
        // explicit output file.
        {
            let loaded = load_page_in(&["Others", "HTS Data"], "Expression Correlation Calc");
            super::setup(&loaded.builder, &window, "Expression Correlation Calc")
                .expect("Expression Correlation setup should find all widgets");
            let work_dir = temp_path("exprcorr-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let matrix = work_dir.join("matrix.tsv");
            let explicit_output = temp_path("exprcorr-explicit.tab");
            std::fs::write(
                &matrix,
                "GeneID\tS1\tS2\tS3\nG1\t1\t5\t2\nG2\t2\t4\t8\nG3\t3\t3\t5\nG4\t4\t2\t1\nG5\t5\t1\t9\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&matrix.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let expected_output =
                "\tS1\tS2\tS3\nS1\t1.0\t-1.0\t.313\nS2\t-1.0\t1.0\t-.313\nS3\t.313\t-.313\t1.0\n";
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let default_output = work_dir.join("CorrelationMatrix.tab");
            assert_eq!(
                result,
                format!(
                    "# Expression Correlation Calc\nGenes: 5\nSamples: 3\nOutput: {}\n\n{expected_output}",
                    default_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&default_output).unwrap(),
                expected_output
            );
            let log = read_view(&log_view);
            assert!(
                log.contains("[ExprCorr] Calculating correlations ..."),
                "{log:?}"
            );
            assert!(log.contains("[ExprCorr] 5 gene(s), 3 sample(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[ExprCorr] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ExprCorr] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            output_entry.set_text(&explicit_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Expression Correlation Calc\nGenes: 5\nSamples: 3\nOutput: {}\n\n{expected_output}",
                    explicit_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&explicit_output).unwrap(),
                expected_output
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[ExprCorr] Wrote {}", explicit_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[ExprCorr] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
            let _ = std::fs::remove_file(explicit_output);
        }

        // Simple q-PCR Summary: default output and preview, then an explicit
        // output file.
        {
            let loaded = load_page_in(&["Others", "Web-Lab"], "Simple q-PCR Summary");
            super::setup(&loaded.builder, &window, "Simple q-PCR Summary")
                .expect("Simple q-PCR Summary setup should find all widgets");
            let work_dir = temp_path("qpcr-dir");
            std::fs::create_dir_all(&work_dir).unwrap();
            let table = work_dir.join("qpcr.tsv");
            let explicit_output = temp_path("qpcr-explicit.tab");
            std::fs::write(
                &table,
                "A\t20\t25\nA\t20.5\t26\nB\t21\t27\nB\t21.5\t27.5\nC\t22\t28\n",
            )
            .unwrap();
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            input_entry.set_text(&table.to_string_lossy());
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let expected_output = "Sample\tMean\tStdev\nA\t1.0606601717798214\t0.5\nB\t0.6035533905932737\t0.14644660940672627\nC\t0.5946035575013605\t0.0\n";
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            let default_output = work_dir.join("qPCR_Summary.tab");
            assert_eq!(
                result,
                format!(
                    "# Simple q-PCR Summary\nSamples: 3\nOutput: {}\n\n{expected_output}",
                    default_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&default_output).unwrap(),
                expected_output
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[qPCR] Summarising {} ...", table.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[qPCR] 3 sample(s), 5 measurement(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[qPCR] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[qPCR] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            output_entry.set_text(&explicit_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| !text.is_empty());
            assert_eq!(
                result,
                format!(
                    "# Simple q-PCR Summary\nSamples: 3\nOutput: {}\n\n{expected_output}",
                    explicit_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&explicit_output).unwrap(),
                expected_output
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[qPCR] Wrote {}", explicit_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[qPCR] Done."), "{log:?}");
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(work_dir);
            let _ = std::fs::remove_file(explicit_output);
        }

        // GO & KEGG: the first shared GO batch (Term Parse, Level Count and
        // Level Compare), including OBO parsing, ancestor propagation, the
        // generated tables/charts and the page wiring.
        {
            let work = temp_path("go-work");
            std::fs::create_dir_all(&work).unwrap();
            let obo = work.join("go-basic.obo");
            let query = work.join("query2GO.tsv");
            let second = work.join("second.tsv");
            std::fs::write(
                &obo,
                "format-version: 1.2\n\n[Term]\nid: GO:0008150\nname: biological_process\nnamespace: biological_process\n\n[Term]\nid: GO:0003674\nname: molecular_function\nnamespace: molecular_function\n\n[Term]\nid: GO:0005575\nname: cellular_component\nnamespace: cellular_component\n\n[Term]\nid: GO:0000001\nname: gene one\nnamespace: biological_process\nis_a: GO:0008150 ! biological_process\n\n[Term]\nid: GO:0000002\nname: gene two\nnamespace: biological_process\nis_a: GO:0000001 ! gene one\nrelationship: part_of GO:0000001 ! gene one\n\n[Term]\nid: GO:0000003\nname: obsolete one\nnamespace: biological_process\nis_obsolete: true\n\n[Typedef]\nid: part_of\nname: part of\n",
            )
            .unwrap();
            std::fs::write(
                &query,
                "A\tGO:0000002\nB\tGO:0000001,GO:0000002\nC\t0000002;0000003;GO:0000003\n",
            )
            .unwrap();
            std::fs::write(&second, "A\tGO:0000002\nB\tGO:0000002\n").unwrap();

            // GO Term Parse
            {
                let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Term Parse");
                super::setup(&loaded.builder, &window, "GO Term Parse")
                    .expect("GO Term Parse setup should find all widgets");
                let obo_entry: gtk::Entry = loaded.builder.object("obo_entry").unwrap();
                let query2go_entry: gtk::Entry = loaded.builder.object("query2go_entry").unwrap();
                let output_dir_entry: gtk::Entry =
                    loaded.builder.object("output_dir_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                obo_entry.set_text(&obo.to_string_lossy());
                query2go_entry.set_text(&query.to_string_lossy());
                output_dir_entry.set_text(&work.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(
                        "# GO Term Parse\nGenes: 3\nTerms: 4\nGene-to-GO rows: 10\nGO-to-gene rows: 10\n"
                    ),
                    "{result:?}"
                );
                assert!(
                    result.contains("A\tGO:0000001\tbiological_process\tgene one\t\n"),
                    "{result:?}"
                );
                let log = read_view(&log_view);
                assert!(
                    log.contains("[TermParse] Done: 3 genes, 4 terms."),
                    "{log:?}"
                );
                assert!(run_button.is_sensitive());
            }

            // GO Level Count with its log-scale chart.
            {
                let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Level Count");
                super::setup(&loaded.builder, &window, "GO Level Count")
                    .expect("GO Level Count setup should find all widgets");
                let obo_entry: gtk::Entry = loaded.builder.object("obo_entry").unwrap();
                let query2go_entry: gtk::Entry = loaded.builder.object("query2go_entry").unwrap();
                let output_dir_entry: gtk::Entry =
                    loaded.builder.object("output_dir_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                obo_entry.set_text(&obo.to_string_lossy());
                query2go_entry.set_text(&query.to_string_lossy());
                output_dir_entry.set_text(&work.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                let table = work.join("query2GO.tsv.Level2.count.xls");
                let chart = work.join("query2GO.tsv.Level2.count.xls.png");
                assert_eq!(
                    result,
                    format!(
                        "# GO Level Count\nGO level: 2\nTerms at level: 1\nTotal terms: 4\nTotal annotated genes: 3\nTable: {}\nChart: {}\n\nGOid\tDescription\tClass\tCounts\tTotalGOid\tTotalGeneAnnotated\nGO:0000001\tgene one\tbiological_process\t3\t4\t3\n",
                        table.display(),
                        chart.display()
                    )
                );
                assert!(chart.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[LevelCount] Done: 1 terms at level 2."),
                    "{log:?}"
                );
                assert!(run_button.is_sensitive());
            }

            // GO Level Compare across two query2GO files.
            {
                let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Level Compare");
                super::setup(&loaded.builder, &window, "GO Level Compare")
                    .expect("GO Level Compare setup should find all widgets");
                let obo_entry: gtk::Entry = loaded.builder.object("obo_entry").unwrap();
                let files_view: gtk::TextView = loaded.builder.object("files_textview").unwrap();
                let labels_view: gtk::TextView = loaded.builder.object("labels_textview").unwrap();
                let output_dir_entry: gtk::Entry =
                    loaded.builder.object("output_dir_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                obo_entry.set_text(&obo.to_string_lossy());
                files_view
                    .buffer()
                    .set_text(&format!("{}\n{}", query.display(), second.display()));
                labels_view.buffer().set_text("First\nSecond");
                output_dir_entry.set_text(&work.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                let table = work.join("GOcompare.at.Level.2.xls");
                let chart = work.join("GOcompare.at.Level.2.png");
                assert_eq!(
                    result,
                    format!(
                        "# GO Level Compare\nGO level: 2\nFiles: 2\nRows: 2\nTable: {}\nChart: {}\n\nGOid\tDescription\tClass\tCounts\tSpecies\tAnnotatedGeneCounts\nGO:0000001\tgene one\tbiological_process\t2\tSecond\t2\nGO:0000001\tgene one\tbiological_process\t3\tFirst\t3\n",
                        table.display(),
                        chart.display()
                    )
                );
                assert!(chart.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[LevelCompare] Done: 2 files, 2 rows."),
                    "{log:?}"
                );
                assert!(run_button.is_sensitive());
            }

            // GO Enrichment: shared OBO/ancestor backend, namespace result files
            // and the merged final table.
            {
                let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Enrichment");
                super::setup(&loaded.builder, &window, "GO Enrichment")
                    .expect("GO Enrichment setup should find all widgets");
                let obo_entry: gtk::Entry = loaded.builder.object("obo_entry").unwrap();
                let query2go_entry: gtk::Entry = loaded.builder.object("query2go_entry").unwrap();
                let selection_textview: gtk::TextView =
                    loaded.builder.object("selection_textview").unwrap();
                let output_dir_entry: gtk::Entry =
                    loaded.builder.object("output_dir_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                obo_entry.set_text(&obo.to_string_lossy());
                query2go_entry.set_text(&query.to_string_lossy());
                selection_textview.buffer().set_text("A\nB");
                output_dir_entry.set_text(&work.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(
                        "# GO Enrichment\nBackground genes: 3\nBackground GO terms: 3\nSelected genes: 2 (annotated: 2)\n"
                    ),
                    "{result:?}"
                );
                assert!(result.contains("Merged rows: 0"), "{result:?}");
                let log = read_view(&log_view);
                assert!(log.contains("[GOEnrich] Done: 0 merged rows"), "{log:?}");
                assert!(run_button.is_sensitive());
            }

            // BiNGO formatter.
            {
                let loaded = load_page_in(
                    &["GO & KEGG", "Gene Ontology"],
                    "Prepare GO Annotation for BiNGO in Cytoscape",
                );
                super::setup(
                    &loaded.builder,
                    &window,
                    "Prepare GO Annotation for BiNGO in Cytoscape",
                )
                .expect("BiNGO setup should find all widgets");
                let query2go_entry: gtk::Entry = loaded.builder.object("query2go_entry").unwrap();
                let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let bingo_path = work.join("bingo.txt");
                query2go_entry.set_text(&query.to_string_lossy());
                output_entry.set_text(&bingo_path.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(&format!(
                        "# Prepare GO Annotation for BiNGO in Cytoscape\nRows: 4\nGene records: 3\nSkipped entries: 1\nOutput: {}\n\n",
                        bingo_path.display()
                    )),
                    "{result:?}"
                );
                let bingo = std::fs::read_to_string(&bingo_path).unwrap();
                assert!(bingo.contains("A = 0000002\n"));
                assert!(bingo.contains("B = 0000001\nB = 0000002\n"));
                assert!(bingo.contains("C = \n"));
                let log = read_view(&log_view);
                assert!(log.contains("[BiNGO] Done: 4 rows, 3 genes."), "{log:?}");
                assert!(run_button.is_sensitive());
            }

            // eggNOG-mapper Helper.
            {
                let loaded = load_page_in(&["GO & KEGG", "Common Tools"], "eggNOG-mapper Helper");
                super::setup(&loaded.builder, &window, "eggNOG-mapper Helper")
                    .expect("eggNOG Helper setup should find all widgets");
                let annotation_path = work.join("test.emapper.annotations");
                std::fs::write(
                    &annotation_path,
                    "#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\ttax_ceiling\tfarthest_donor_lineage\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs\nq1\tK00001\t1e-5\t10.0\t-\t-\t-\tdesc\tPref\tGO:0000001,GO:0000002\t1.1.1.1\tko:K00001\tmap00010\t-\t-\t-\t-\t-\t-\t-\tPF00001\n",
                )
                .unwrap();
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let output_dir_entry: gtk::Entry =
                    loaded.builder.object("output_dir_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                input_entry.set_text(&annotation_path.to_string_lossy());
                output_dir_entry.set_text(&work.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(
                        "# eggNOG-mapper Helper\nRecords: 1\nSkipped rows: 0\n\nOutput files:\n"
                    ),
                    "{result:?}"
                );
                assert!(result.contains("description:"), "{result:?}");
                assert!(result.contains("pfam:"), "{result:?}");
                assert!(work.join("test.emapper.annotations.GO.txt").is_file());
                let log = read_view(&log_view);
                assert!(log.contains("[EggNOGHelper] Done: 1 record(s)."), "{log:?}");
                assert!(run_button.is_sensitive());
            }

            // Simple Enrich.
            {
                let loaded = load_page_in(&["GO & KEGG", "Common Tools"], "Simple Enrich");
                super::setup(&loaded.builder, &window, "Simple Enrich")
                    .expect("Simple Enrich setup should find all widgets");
                let counts_path = work.join("counts.tsv");
                std::fs::write(
                    &counts_path,
                    "Term\tSelectedHits\tSelectedAnno\tTotalHits\tTotalAnno\nA\t5\t10\t20\t100\nB\t4\t10\t20\t100\n",
                )
                .unwrap();
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
                let selected_hit_spin: gtk::SpinButton =
                    loaded.builder.object("selected_hit_spin").unwrap();
                let selected_anno_spin: gtk::SpinButton =
                    loaded.builder.object("selected_anno_spin").unwrap();
                let total_hit_spin: gtk::SpinButton =
                    loaded.builder.object("total_hit_spin").unwrap();
                let total_anno_spin: gtk::SpinButton =
                    loaded.builder.object("total_anno_spin").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let output_path = work.join("simple.tsv");
                input_entry.set_text(&counts_path.to_string_lossy());
                output_entry.set_text(&output_path.to_string_lossy());
                selected_hit_spin.set_value(1.0);
                selected_anno_spin.set_value(2.0);
                total_hit_spin.set_value(3.0);
                total_anno_spin.set_value(4.0);
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(&format!(
                        "# Simple Enrich\nRows: 2\nHeader: yes\nOutput: {}\n\n",
                        output_path.display()
                    )),
                    "{result:?}"
                );
                assert!(output_path.is_file());
                let log = read_view(&log_view);
                assert!(log.contains("[SimpleEnrich] Done: 2 row(s)."), "{log:?}");
                assert!(run_button.is_sensitive());
            }

            // Enrichment Bar Plot.
            {
                let loaded = load_page_in(&["GO & KEGG", "Common Tools"], "Enrichment Bar Plot");
                super::setup(&loaded.builder, &window, "Enrichment Bar Plot")
                    .expect("Enrichment Bar Plot setup should find all widgets");
                let table_path = work.join("enrich.tsv");
                std::fs::write(
                    &table_path,
                    "Term\tClass\tP\nA\tBP\t0.01\nB\tMF\t0\nC\tBP\t0.5\n",
                )
                .unwrap();
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
                let term_entry: gtk::Entry = loaded.builder.object("term_entry").unwrap();
                let class_entry: gtk::Entry = loaded.builder.object("class_entry").unwrap();
                let pvalue_entry: gtk::Entry = loaded.builder.object("pvalue_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let output_path = work.join("bar.png");
                input_entry.set_text(&table_path.to_string_lossy());
                output_entry.set_text(&output_path.to_string_lossy());
                term_entry.set_text("Term");
                class_entry.set_text("Class");
                pvalue_entry.set_text("P");
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(&format!(
                        "# Enrichment Bar Plot\nTerms plotted: 3\nMax terms filter: all\nGraph mode: Normal\nClasses: 2\nOutput: {}\n",
                        output_path.display()
                    )),
                    "{result:?}"
                );
                assert!(output_path.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[EnrichBar] Done: 3 term(s), 2 class(es)."),
                    "{log:?}"
                );
                assert!(run_button.is_sensitive());
            }

            // KEGG Pathway Map Illustrate.
            {
                let loaded = load_page_in(&["GO & KEGG", "KEGG"], "KEGG Pathway Map Illustrate");
                super::setup(&loaded.builder, &window, "KEGG Pathway Map Illustrate")
                    .expect("KEGG Map setup should find all widgets");
                let map_dir = work.join("maps");
                std::fs::create_dir_all(&map_dir).unwrap();
                std::fs::write(
                    map_dir.join("map00010.html"),
                    "<html><head><title>KEGG PATHWAY: Glycolysis - Reference pathway</title></head><body>\n\
                     <area shape=\"rect\" coords=\"10,10,50,30\" href=\"https://www.kegg.jp/kegg-bin/show_pathway?map00010+K00001+K00002\">\n\
                     </body></html>\n",
                )
                .unwrap();
                {
                    use gtk::cairo::{Context, Format, ImageSurface};
                    let surface = ImageSurface::create(Format::ARgb32, 120, 50).unwrap();
                    let context = Context::new(&surface).unwrap();
                    context.set_source_rgb(1.0, 1.0, 1.0);
                    let _ = context.paint();
                    drop(context);
                    surface.flush();
                    let mut file = std::fs::File::create(map_dir.join("map00010.png")).unwrap();
                    surface.write_to_png(&mut file).unwrap();
                }
                let gene2ko = work.join("gene2ko.tsv");
                std::fs::write(&gene2ko, "g1\tK00001\ng2\tK00002\n").unwrap();
                let values = work.join("values.tsv");
                std::fs::write(&values, "g1\t2.5\ng2\t-1.5\n").unwrap();
                let map_dir_entry: gtk::Entry = loaded.builder.object("map_dir_entry").unwrap();
                let gene2ko_entry: gtk::Entry = loaded.builder.object("gene2ko_entry").unwrap();
                let value_entry: gtk::Entry = loaded.builder.object("value_entry").unwrap();
                let output_dir_entry: gtk::Entry =
                    loaded.builder.object("output_dir_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let out_dir = work.join("map-out");
                map_dir_entry.set_text(&map_dir.to_string_lossy());
                gene2ko_entry.set_text(&gene2ko.to_string_lossy());
                value_entry.set_text(&values.to_string_lossy());
                output_dir_entry.set_text(&out_dir.to_string_lossy());
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| !text.is_empty());
                assert!(
                    result.starts_with(&format!(
                        "# KEGG Pathway Map Illustrate\nMaps painted: 1\nMaps with genes: 1\nColour mode: log2 fold change\nOutput directory: {}\nSummaries: 000.TBtools.Path2Gene.summary.html, 000.TBtools.Gene2Path.summary.html\n",
                        out_dir.display()
                    )),
                    "{result:?}"
                );
                assert!(out_dir.join("map00010.png").is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[KEGGMap] Done: 1 map(s) painted, 1 with selected genes."),
                    "{log:?}"
                );
                assert!(run_button.is_sensitive());
            }

            // Setup and validation for pages that use the built-in eggNOG
            // engine or the KEGG REST service.
            {
                let empty_db = work.join("empty-eggnog-db");
                std::fs::create_dir_all(&empty_db).unwrap();
                let _db_env = TestEnvGuard::set("GNTOOLS_EGGNOG_DB_DIR", empty_db.as_os_str());

                {
                    let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Annotation");
                    super::setup(&loaded.builder, &window, "GO Annotation")
                        .expect("GO Annotation setup should find all widgets");
                    let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                    let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                    run_button.emit_clicked();
                    let log = read_view(&log_view);
                    assert!(
                        log.contains("[GOAnno] Error: input FASTA file not found: (not set)"),
                        "{log:?}"
                    );
                }
                {
                    let loaded =
                        load_page_in(&["GO & KEGG", "Common Tools"], "eggNOG-mapper (local)");
                    super::setup(&loaded.builder, &window, "eggNOG-mapper (local)")
                        .expect("eggNOG local setup should find all widgets");
                    let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                    let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                    run_button.emit_clicked();
                    let log = read_view(&log_view);
                    assert!(
                        log.contains("[EggNOG] Error: set a valid protein FASTA file."),
                        "{log:?}"
                    );
                }
                {
                    let loaded = load_page_in(&["GO & KEGG", "KEGG"], "KEGG Enrichment Analyse");
                    super::setup(&loaded.builder, &window, "KEGG Enrichment Analyse")
                        .expect("KEGG Enrichment setup should find all widgets");
                    let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                    let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                    run_button.emit_clicked();
                    let log = read_view(&log_view);
                    assert!(
                        log.contains("[KEGGEnrich] Error: set a KEGG organism code."),
                        "{log:?}"
                    );
                }
            }

            // Cached GO Annotation pages re-check their eggNOG status when
            // they are mapped again (tab switch or reopen).
            {
                let db = work.join("refresh-db");
                std::fs::create_dir_all(&db).unwrap();
                for name in [
                    "eggnog.db",
                    "eggnog_proteins.dmnd",
                    "eggnog.taxa.db",
                    "eggnog.taxa.db.traverse.pkl",
                ] {
                    std::fs::write(db.join(name), "").unwrap();
                }
                let _refresh_env = TestEnvGuard::set("GNTOOLS_EGGNOG_DB_DIR", db.as_os_str());
                let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Annotation");
                super::setup(&loaded.builder, &window, "GO Annotation")
                    .expect("GO Annotation setup should find all widgets");
                let page_root: gtk::Widget = loaded.builder.object("page_root").unwrap();
                let db_status: gtk::Label = loaded.builder.object("db_status_label").unwrap();

                let page_window = gtk::Window::new();
                let notebook = gtk::Notebook::new();
                notebook.append_page(&page_root, Some(&gtk::Label::new(Some("GO Annotation"))));
                let other = gtk::Label::new(Some("other"));
                notebook.append_page(&other, Some(&gtk::Label::new(Some("Other"))));
                page_window.set_child(Some(&notebook));
                page_window.present();
                assert!(
                    wait_until(|| db_status.label().as_str().contains("installed at")),
                    "initial database status did not resolve: {:?}",
                    db_status.label()
                );

                notebook.set_current_page(Some(1));
                assert!(
                    wait_until(|| !page_root.is_mapped()),
                    "page root should be unmapped while another tab is selected"
                );
                std::fs::remove_file(db.join("eggnog.db")).unwrap();
                notebook.set_current_page(Some(0));
                assert!(
                    wait_until(|| db_status.label().as_str().contains("incomplete")),
                    "cached database status did not refresh: {:?}",
                    db_status.label()
                );
                page_window.close();
                let _ = std::fs::remove_dir_all(&db);
            }

            // Cached GO Enrichment pages re-check the local go-basic.obo
            // status when they are mapped again.
            {
                let home = work.join("refresh-obo-home");
                let obo_dir = home.join(".local").join("share").join("gntools");
                std::fs::create_dir_all(&obo_dir).unwrap();
                let obo = obo_dir.join("go-basic.obo");
                std::fs::write(&obo, "format-version: 1.2\ndata-version: test-1\n").unwrap();
                let _home_env = TestEnvGuard::set("HOME", home.as_os_str());

                let loaded = load_page_in(&["GO & KEGG", "Gene Ontology"], "GO Enrichment");
                super::setup(&loaded.builder, &window, "GO Enrichment")
                    .expect("GO Enrichment setup should find all widgets");
                let page_root: gtk::Widget = loaded.builder.object("page_root").unwrap();
                let obo_status: gtk::Label = loaded.builder.object("obo_status_label").unwrap();

                let page_window = gtk::Window::new();
                let notebook = gtk::Notebook::new();
                notebook.append_page(&page_root, Some(&gtk::Label::new(Some("GO Enrichment"))));
                let other = gtk::Label::new(Some("other"));
                notebook.append_page(&other, Some(&gtk::Label::new(Some("Other"))));
                page_window.set_child(Some(&notebook));
                page_window.present();
                assert!(
                    wait_until(|| obo_status.label().as_str().contains("test-1")),
                    "initial OBO status did not resolve: {:?}",
                    obo_status.label()
                );

                notebook.set_current_page(Some(1));
                assert!(
                    wait_until(|| !page_root.is_mapped()),
                    "page root should be unmapped while another tab is selected"
                );
                std::fs::remove_file(&obo).unwrap();
                notebook.set_current_page(Some(0));
                assert!(
                    wait_until(|| obo_status.label().as_str().contains("not downloaded")),
                    "cached OBO status did not refresh: {:?}",
                    obo_status.label()
                );

                std::fs::write(&obo, "format-version: 1.2\ndata-version: test-2\n").unwrap();
                notebook.set_current_page(Some(1));
                assert!(
                    wait_until(|| !page_root.is_mapped()),
                    "page root should be unmapped while another tab is selected"
                );
                notebook.set_current_page(Some(0));
                assert!(
                    wait_until(|| obo_status.label().as_str().contains("test-2")),
                    "restored OBO status did not refresh: {:?}",
                    obo_status.label()
                );
                page_window.close();
                let _ = std::fs::remove_dir_all(&home);
            }

            let _ = std::fs::remove_dir_all(&work);
        }

        // Color Palette: ColorPicker live colour conversion and copy logging.
        {
            let loaded = load_page_in(&["Graphics", "Color Palette"], "ColorPicker");
            super::setup(&loaded.builder, &window, "ColorPicker")
                .expect("ColorPicker setup should find all widgets");
            let hex_entry: gtk::Entry = loaded.builder.object("hex_entry").unwrap();
            let rgb_entry: gtk::Entry = loaded.builder.object("rgb_entry").unwrap();
            let normalised_entry: gtk::Entry = loaded.builder.object("normalised_entry").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let container: gtk::Box = loaded.builder.object("color_container").unwrap();
            let button = container
                .first_child()
                .and_then(|child| child.downcast::<gtk::ColorDialogButton>().ok())
                .expect("ColorPicker should add a colour button");

            assert_eq!(hex_entry.text(), "#000000");
            assert_eq!(rgb_entry.text(), "0,0,0");
            assert_eq!(normalised_entry.text(), "0.0000,0.0000,0.0000");
            assert_eq!(
                read_view(&result_view),
                "# ColorPicker\n\nHEX: #000000\nRGB (0-255): 0,0,0\nRGB (0-1): 0.0000, 0.0000, 0.0000\n"
            );

            button.set_rgba(&gtk::gdk::RGBA::new(1.0, 0.5, 0.0, 1.0));
            assert_eq!(hex_entry.text(), "#FF8000");
            assert_eq!(rgb_entry.text(), "255,128,0");
            assert_eq!(normalised_entry.text(), "1.0000,0.5000,0.0000");
            let copy_hex: gtk::Button = loaded.builder.object("copy_hex_btn").unwrap();
            copy_hex.emit_clicked();
            let copy_rgb: gtk::Button = loaded.builder.object("copy_rgb_btn").unwrap();
            copy_rgb.emit_clicked();
            assert_eq!(
                read_view(&log_view),
                "[ColorPicker] Copied #FF8000\n[ColorPicker] Copied 255,128,0\n"
            );
        }

        // Color Palette: Discrete Color Scheme Generator output, defaults and
        // validation.
        {
            let work = temp_path("color-scheme");
            std::fs::create_dir_all(&work).unwrap();
            let input = work.join("counts.tsv");
            std::fs::write(&input, "A\tx\n\nB\ty\nA\tx\nshort\n").unwrap();
            let explicit = work.join("colored.tsv");
            let loaded = load_page_in(
                &["Graphics", "Color Palette"],
                "Discrete Color Scheme Generator",
            );
            super::setup(&loaded.builder, &window, "Discrete Color Scheme Generator")
                .expect("Discrete Color Scheme setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let column_spin: gtk::SpinButton = loaded.builder.object("column_spin").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&explicit.to_string_lossy());
            column_spin.set_value(1.0);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Discrete Color Scheme")
            });
            let expected = "A\tx\t242,85,85\n\nB\ty\t58,110,234\nA\tx\t242,85,85\nshort\n";
            assert_eq!(std::fs::read_to_string(&explicit).unwrap(), expected);
            assert!(
                result.starts_with(&format!(
                    "# Discrete Color Scheme\nOutput: {}\n\n",
                    explicit.display()
                )),
                "{result:?}"
            );
            assert!(result.contains(expected), "{result:?}");
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[ColorScheme] Annotating {} ...", input.display())),
                "{log:?}"
            );
            assert!(log.contains("[ColorScheme] Skip short line 5"), "{log:?}");
            assert!(
                log.contains(&format!("[ColorScheme] Wrote {}", explicit.display())),
                "{log:?}"
            );
            assert!(log.contains("[ColorScheme] 2 unique value(s)"), "{log:?}");
            assert!(log.contains("[ColorScheme] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            output_entry.set_text("");
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let default_output = work.join("counts_colored.tsv");
            let result = wait_for_result(&result_view, |text| {
                text.contains(&default_output.display().to_string())
            });
            assert!(
                result.contains(&format!("Output: {}\n", default_output.display())),
                "{result:?}"
            );
            assert_eq!(std::fs::read_to_string(&default_output).unwrap(), expected);

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let log = read_view(&log_view);
            assert!(
                log.contains("[ColorScheme] Error: select a table file."),
                "{log:?}"
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // SeqLogo: default output, molecule selection, custom output suffix
        // and missing-input validation.
        {
            let work = temp_path("seqlogo");
            std::fs::create_dir_all(&work).unwrap();
            let input = work.join("aligned.fa");
            std::fs::write(&input, ">a\nACGT\n>b\nACGA\n>c\nACGC\n>d\nACGG\n").unwrap();
            let loaded = load_page_in(&["Graphics"], "SeqLogo");
            super::setup(&loaded.builder, &window, "SeqLogo")
                .expect("SeqLogo setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let molecule_dropdown: gtk::DropDown =
                loaded.builder.object("molecule_dropdown").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(title_entry.text(), "Sequence Logo");
            assert_eq!(molecule_dropdown.selected(), 0);

            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("SeqLogo.png");
            let result = wait_for_result(&result_view, |text| text.starts_with("# SeqLogo"));
            assert_eq!(
                result,
                format!(
                    "# SeqLogo\nSequences: 4\nPositions: 4\nMolecule: DNA\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[SeqLogo] Drawing {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[SeqLogo] 4 sequence(s) of length 4"),
                "{log:?}"
            );
            assert!(
                log.contains("[SeqLogo] Molecule: DNA, positions: 4"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[SeqLogo] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[SeqLogo] Done."), "{log:?}");
            assert!(run_button.is_sensitive());

            molecule_dropdown.set_selected(2);
            let custom_output = work.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Molecule: Protein"));
            let expected_output = custom_output.with_extension("png");
            assert_eq!(
                result,
                format!(
                    "# SeqLogo\nSequences: 4\nPositions: 4\nMolecule: Protein\nOutput: {}\n",
                    expected_output.display()
                )
            );
            assert!(expected_output.is_file());

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[SeqLogo] Error: select an aligned FASTA file.")
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Browse Matrix: aligned pages, paging buttons and invalid input.
        {
            let work = temp_path("browse-matrix");
            std::fs::create_dir_all(&work).unwrap();
            let input = work.join("matrix.tsv");
            std::fs::write(
                &input,
                "#comment\nname\tvalue\textra\nalpha\t1\nbeta\t22\tx\ngamma\t3\textra-long\n",
            )
            .unwrap();
            let loaded = load_page_in(&["Graphics"], "Browse Matrix (Design Matrix Explorer)");
            super::setup(
                &loaded.builder,
                &window,
                "Browse Matrix (Design Matrix Explorer)",
            )
            .expect("Browse Matrix setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let rows_spin: gtk::SpinButton = loaded.builder.object("rows_spin").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let prev_button: gtk::Button = loaded.builder.object("prev_button").unwrap();
            let next_button: gtk::Button = loaded.builder.object("next_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            rows_spin.set_value(2.0);
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Browse Matrix — page 1")
            });
            assert_eq!(
                result,
                "# Browse Matrix — page 1\n\nname   value  extra\nalpha  1\nbeta   22     x\n"
            );
            assert!(!prev_button.is_sensitive());
            assert!(next_button.is_sensitive());
            let log = read_view(&log_view);
            assert!(log.contains("[BrowseMatrix] Page 1 ..."), "{log:?}");
            assert!(
                log.contains("[BrowseMatrix] Page 1 shown (more available)."),
                "{log:?}"
            );

            next_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Browse Matrix — page 2")
            });
            assert_eq!(
                result,
                "# Browse Matrix — page 2\n\nname   value  extra\ngamma  3      extra-long\n"
            );
            assert!(prev_button.is_sensitive());
            assert!(!next_button.is_sensitive());

            prev_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Browse Matrix — page 1")
            });
            assert!(result.starts_with("# Browse Matrix — page 1\n\n"));

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert_eq!(read_view(&log_view), "Error: select an existing file.\n");
            let _ = std::fs::remove_dir_all(&work);
        }

        // Grouped Distribution Plot: Bar/Box output, option changes and
        // missing-input validation.
        {
            let work = temp_path("grouped-dist");
            std::fs::create_dir_all(&work).unwrap();
            let input = work.join("groups.tsv");
            std::fs::write(
                &input,
                "group\tvalue\nA\t1\nA\t2\nA\t3\nB\t2\nB\t3\nB\t4\nC\t5\nC\t6\nC\t7\n",
            )
            .unwrap();
            let loaded = load_page_in(&["Graphics"], "Grouped Distribution Plot");
            super::setup(&loaded.builder, &window, "Grouped Distribution Plot")
                .expect("Grouped Distribution setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
            let order_dropdown: gtk::DropDown = loaded.builder.object("order_dropdown").unwrap();
            let type_dropdown: gtk::DropDown = loaded.builder.object("type_dropdown").unwrap();
            let error_dropdown: gtk::DropDown = loaded.builder.object("error_dropdown").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            header_check.set_active(true);
            run_button.emit_clicked();
            let default_output = work.join("GroupedDistribution.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Grouped Distribution Plot")
            });
            assert_eq!(
                result,
                format!(
                    "# Grouped Distribution Plot\nGroups: 3\nValues: 9\nPlot type: Bar\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[GroupedDist] Plotting {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[GroupedDist] 3 group(s), Bar plot"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[GroupedDist] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[GroupedDist] Done."), "{log:?}");

            order_dropdown.set_selected(1);
            type_dropdown.set_selected(1);
            error_dropdown.set_selected(1);
            let custom_output = work.join("box");
            output_entry.set_text(&custom_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Plot type: Box"));
            let expected_output = custom_output.with_extension("png");
            assert_eq!(
                result,
                format!(
                    "# Grouped Distribution Plot\nGroups: 3\nValues: 9\nPlot type: Box\nOutput: {}\n",
                    expected_output.display()
                )
            );
            assert!(expected_output.is_file());

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(read_view(&log_view).contains("[GroupedDist] Error: select a data table."));
            let _ = std::fs::remove_dir_all(&work);
        }

        // Prepare TGA Info. Files: default/custom outputs and validation.
        {
            let work = temp_path("tga-info");
            std::fs::create_dir_all(&work).unwrap();
            let tga = work.join("sample.tga");
            super::efp_common::write_test_tga(
                &tga,
                2,
                2,
                &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 0, 0]],
            );
            let loaded = load_page_in(
                &["Graphics", "HeatMap Illustrator", "Super HeatMap Browser"],
                "Prepare TGA Info. Files",
            );
            super::setup(&loaded.builder, &window, "Prepare TGA Info. Files")
                .expect("Prepare TGA Info. Files setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let tab_entry: gtk::Entry = loaded.builder.object("tab_entry").unwrap();
            let png_entry: gtk::Entry = loaded.builder.object("png_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&tga.to_string_lossy());
            run_button.emit_clicked();
            let default_tab = work.join("ColorCode.tab.xls");
            let default_png = work.join("ColorCode.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Prepare TGA Info. Files")
            });
            assert_eq!(
                result,
                format!(
                    "# Prepare TGA Info. Files\nColours: 3\nTable: {}\nPreview: {}\n",
                    default_tab.display(),
                    default_png.display()
                )
            );
            assert!(default_tab.is_file());
            assert!(default_png.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[TGA] Reading colours ...")),
                "{log:?}"
            );
            assert!(log.contains("[TGA] 3 unique colour(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[TGA] Wrote {}", default_tab.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[TGA] Wrote {}", default_png.display())),
                "{log:?}"
            );
            assert!(log.contains("[TGA] Done."), "{log:?}");

            let custom_tab = work.join("custom.tab");
            let custom_png = work.join("custom.png");
            tab_entry.set_text(&custom_tab.to_string_lossy());
            png_entry.set_text(&custom_png.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("custom.tab"));
            assert_eq!(
                result,
                format!(
                    "# Prepare TGA Info. Files\nColours: 3\nTable: {}\nPreview: {}\n",
                    custom_tab.display(),
                    custom_png.display()
                )
            );
            assert!(custom_tab.is_file());
            assert!(custom_png.is_file());

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[TGA] Error: select the TGA image."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // eFP Browser: gene listing, default image/legend outputs and validation.
        {
            let work = temp_path("efp");
            std::fs::create_dir_all(&work).unwrap();
            let tga = work.join("samples.tga");
            super::efp_common::write_test_tga(
                &tga,
                2,
                2,
                &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 255, 0]],
            );
            let colors = work.join("colors.tsv");
            std::fs::write(
                &colors,
                "SampleA\t#ff0000\nSampleB\t0,255,0\nSampleC\t255,255,0\n",
            )
            .unwrap();
            let expression = work.join("expression.tsv");
            std::fs::write(&expression, "gene\tSampleA\tSampleB\tSampleC\nG1\t0\t10\n").unwrap();
            let loaded = load_page_in(
                &["Graphics", "HeatMap Illustrator", "Super HeatMap Browser"],
                "eFP Browser",
            );
            super::setup(&loaded.builder, &window, "eFP Browser")
                .expect("eFP Browser setup should find all widgets");
            let tga_entry: gtk::Entry = loaded.builder.object("tga_entry").unwrap();
            let color_entry: gtk::Entry = loaded.builder.object("color_entry").unwrap();
            let expression_entry: gtk::Entry = loaded.builder.object("expression_entry").unwrap();
            let gene_entry: gtk::Entry = loaded.builder.object("gene_entry").unwrap();
            let min_entry: gtk::Entry = loaded.builder.object("min_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let list_button: gtk::Button = loaded.builder.object("list_button").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            expression_entry.set_text(&expression.to_string_lossy());
            list_button.emit_clicked();
            let listed = read_view(&result_view);
            assert_eq!(
                listed,
                "# eFP Browser\nGenes: 1\nSamples: SampleA, SampleB, SampleC\n\nG1"
            );

            tga_entry.set_text(&tga.to_string_lossy());
            color_entry.set_text(&colors.to_string_lossy());
            gene_entry.set_text("G1");
            output_entry.set_text("");
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let default_output = work.join("G1_eFP.png");
            let default_legend = work.join("G1_eFP.png.legend.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# eFP Browser\nGene:")
            });
            assert_eq!(
                result,
                format!(
                    "# eFP Browser\nGene: G1\nRecoloured pixels: 2\nLegend range: 0 - 10\nImage: {}\nLegend: {}\n",
                    default_output.display(),
                    default_legend.display()
                )
            );
            assert!(default_output.is_file());
            assert!(default_legend.is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[eFP] Painting G1 ..."), "{log:?}");
            assert!(log.contains("[eFP] 3 sample colour(s)"), "{log:?}");
            assert!(log.contains("[eFP] 1 gene(s), 3 sample(s)"), "{log:?}");
            assert!(
                log.contains("[eFP] 1 pixel(s) had no expression value"),
                "{log:?}"
            );
            assert!(log.contains("[eFP] Recoloured 2 pixel(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[eFP] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[eFP] Wrote {}", default_legend.display())),
                "{log:?}"
            );
            assert!(log.contains("[eFP] Done."), "{log:?}");

            min_entry.set_text("not-a-number");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[eFP] Error: legend bounds must be numbers."),
                "{:?}",
                read_view(&log_view)
            );

            tga_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[eFP] Error: select the TGA image."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Multiple eFP Browser: default all-gene run, gene-list filtering and
        // missing-input validation.
        {
            let work = temp_path("multiple-efp");
            std::fs::create_dir_all(&work).unwrap();
            let tga = work.join("samples.tga");
            super::efp_common::write_test_tga(
                &tga,
                2,
                2,
                &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 0, 0]],
            );
            let colors = work.join("colors.tsv");
            std::fs::write(&colors, "SampleA\t#ff0000\nSampleB\t0,255,0\n").unwrap();
            let expression = work.join("expression.tsv");
            std::fs::write(
                &expression,
                "gene\tSampleA\tSampleB\nG1\t0\t10\nG2\t10\t0\n",
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "HeatMap Illustrator", "Super HeatMap Browser"],
                "Multiple eFP Browser",
            );
            super::setup(&loaded.builder, &window, "Multiple eFP Browser")
                .expect("Multiple eFP Browser setup should find all widgets");
            let tga_entry: gtk::Entry = loaded.builder.object("tga_entry").unwrap();
            let color_entry: gtk::Entry = loaded.builder.object("color_entry").unwrap();
            let expression_entry: gtk::Entry = loaded.builder.object("expression_entry").unwrap();
            let genes_entry: gtk::TextView = loaded.builder.object("genes_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            tga_entry.set_text(&tga.to_string_lossy());
            color_entry.set_text(&colors.to_string_lossy());
            expression_entry.set_text(&expression.to_string_lossy());
            run_button.emit_clicked();
            let default_dir = work.join("eFP_Images");
            let default_summary = default_dir.join("Multiple_eFP_summary.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Multiple eFP Browser\nImages:")
            });
            assert_eq!(
                result,
                format!(
                    "# Multiple eFP Browser\nImages: 2\nFolder: {}\nSummary: {}\n",
                    default_dir.display(),
                    default_summary.display()
                )
            );
            assert!(default_dir.join("G1_eFP.png").is_file());
            assert!(default_dir.join("G2_eFP.png").is_file());
            assert!(default_summary.is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[MultiEFP] Painting genes ..."), "{log:?}");
            assert!(log.contains("[eFP] 2 sample colour(s)"), "{log:?}");
            assert!(log.contains("[eFP] 2 gene(s), 2 sample(s)"), "{log:?}");
            assert!(
                log.contains(&format!(
                    "[MultiEFP] G1: 3 pixel(s) -> {}",
                    default_dir.join("G1_eFP.png").display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[MultiEFP] 2 image(s)"), "{log:?}");
            assert!(
                log.contains(&format!("[MultiEFP] Wrote {}", default_summary.display())),
                "{log:?}"
            );
            assert!(log.contains("[MultiEFP] Done."), "{log:?}");

            genes_entry.buffer().set_text("G2\nUnknown\n");
            let filtered_dir = work.join("filtered");
            output_entry.set_text(&filtered_dir.to_string_lossy());
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let filtered_summary = filtered_dir.join("Multiple_eFP_summary.png");
            let result = wait_for_result(&result_view, |text| text.contains("Images: 1"));
            assert_eq!(
                result,
                format!(
                    "# Multiple eFP Browser\nImages: 1\nFolder: {}\nSummary: {}\n",
                    filtered_dir.display(),
                    filtered_summary.display()
                )
            );
            assert!(!filtered_dir.join("G1_eFP.png").exists());
            assert!(filtered_dir.join("G2_eFP.png").is_file());
            assert!(filtered_summary.is_file());
            assert!(
                read_view(&log_view).contains("[MultiEFP] Skipped unknown gene(s): Unknown"),
                "{:?}",
                read_view(&log_view)
            );

            tga_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[MultiEFP] Error: select the TGA image."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Parse MAST XML File: default stem outputs, directory outputs and
        // missing-input validation.
        {
            let work = temp_path("mast-parse");
            std::fs::create_dir_all(&work).unwrap();
            let xml = work.join("result.xml");
            std::fs::write(
                &xml,
                r#"<MAST version="5"><sequences>
<sequence name="seq1" length="100"><seg from="1" to="100">
<hit pos="10" idx="1" match="ACGT"/><hit pos="20" idx="2" match="ACGTAC"/>
</seg></sequence>
<sequence name="seq2" length="bad"><seg>
<hit pos="5" idx="3" match="A"/>
</seg></sequence>
<sequence name="no_hits" length="50"/>
</sequences><motifs>
<motif db="db" id="m1" alt="m1" length="4" nsites="2" evalue="1e-5"/>
<motif db="db" id="bad" length="x" nsites="1" evalue="0"/>
</motifs></MAST>"#,
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Parse MAST XML File",
            );
            super::setup(&loaded.builder, &window, "Parse MAST XML File")
                .expect("Parse MAST XML setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let region_entry: gtk::Entry = loaded.builder.object("region_entry").unwrap();
            let sequence_entry: gtk::Entry = loaded.builder.object("sequence_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&xml.to_string_lossy());
            run_button.emit_clicked();
            let default_region = work.join("result_MotifRegion.tab");
            let default_sequence = work.join("result_SequenceInfo.tab");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Parse MAST XML File")
            });
            assert_eq!(
                result,
                format!(
                    "# Parse MAST XML File\nSequence hits: 3\nMotif regions: 3\nMotifs: 1\nMotif region table: {}\nSequence info table: {}\n",
                    default_region.display(),
                    default_sequence.display()
                )
            );
            assert!(default_region.is_file());
            assert!(default_sequence.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[MastParse] Parsing {} ...", xml.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[MastParse] 3 sequence(s), 1 motif(s), 3 hit(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[MastParse] Wrote {}", default_region.display())),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[MastParse] Wrote {}", default_sequence.display())),
                "{log:?}"
            );
            assert!(log.contains("[MastParse] Done."), "{log:?}");

            region_entry.set_text(&work.to_string_lossy());
            sequence_entry.set_text(&work.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let directory_region = work.join("MastMotifRegion.tab");
            let directory_sequence = work.join("MastSequenceInfo.tab");
            let result = wait_for_result(&result_view, |text| text.contains("MastMotifRegion.tab"));
            assert_eq!(
                result,
                format!(
                    "# Parse MAST XML File\nSequence hits: 3\nMotif regions: 3\nMotifs: 1\nMotif region table: {}\nSequence info table: {}\n",
                    directory_region.display(),
                    directory_sequence.display()
                )
            );
            assert!(directory_region.is_file());
            assert!(directory_sequence.is_file());

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[MastParse] Error: select a MAST XML file."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Simple PlantCARE Classify: default/custom outputs and validation.
        {
            let work = temp_path("plantcare");
            std::fs::create_dir_all(&work).unwrap();
            let input = work.join("plantcare.tab");
            std::fs::write(
                &input,
                concat!(
                    "a\tb\tc\td\te\tf\tg\tauxin-responsive element\n",
                    "h\ti\tj\tk\tl\tm\tn\tunknown element\n",
                    "short\trow\n",
                ),
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Simple PlantCARE Classify",
            );
            super::setup(&loaded.builder, &window, "Simple PlantCARE Classify")
                .expect("Simple PlantCARE Classify setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&input.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("PlantCARE_Classified.tab");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Simple PlantCARE Classify")
            });
            assert_eq!(
                result,
                format!(
                    "# Simple PlantCARE Classify\nRows: 3\nUnmatched: 1\nShort rows: 1\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert_eq!(
                std::fs::read_to_string(&default_output).unwrap(),
                concat!(
                    "a\tb\tc\td\te\tf\tg\tauxin-responsive element\tPhytohormone\tAuxin\n",
                    "h\ti\tj\tk\tl\tm\tn\tunknown element\tNA\tNA\n",
                    "short\trow\tNA\tNA\n",
                )
            );
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[PlantCARE] Classifying {} ...", input.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[PlantCARE] 3 row(s) classified (1 unmatched, 1 short)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[PlantCARE] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[PlantCARE] Done."), "{log:?}");

            let custom_output = work.join("custom.tab");
            output_entry.set_text(&custom_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("custom.tab"));
            assert_eq!(
                result,
                format!(
                    "# Simple PlantCARE Classify\nRows: 3\nUnmatched: 1\nShort rows: 1\nOutput: {}\n",
                    custom_output.display()
                )
            );
            assert!(custom_output.is_file());

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[PlantCARE] Error: select a PlantCARE result table."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Basic Biosequence View: sequence/domain rendering, output option
        // wiring and validation.
        {
            let work = temp_path("bioseq-view");
            std::fs::create_dir_all(&work).unwrap();
            let sequences = work.join("sequences.tsv");
            std::fs::write(&sequences, "A\t100\nB\t80\n").unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Basic Biosequence View",
            );
            super::setup(&loaded.builder, &window, "Basic Biosequence View")
                .expect("Basic Biosequence View setup should find all widgets");
            let sequence_entry: gtk::Entry = loaded.builder.object("sequence_entry").unwrap();
            let domain_entry: gtk::Entry = loaded.builder.object("domain_entry").unwrap();
            let domain_textview: gtk::TextView = loaded.builder.object("domain_textview").unwrap();
            let line_combo: gtk::ComboBoxText = loaded.builder.object("line_combo").unwrap();
            let shape_combo: gtk::ComboBoxText = loaded.builder.object("shape_combo").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(title_entry.text(), "Basic Biosequence View");

            sequence_entry.set_text(&sequences.to_string_lossy());
            domain_textview.buffer().set_text("A 20 40 DomainA\n");
            run_button.emit_clicked();
            let default_output = work.join("BiosequenceView.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Basic Biosequence View")
            });
            assert_eq!(
                result,
                format!(
                    "# Basic Biosequence View\nSequences: 2\nDomains: 1\nLongest sequence: 100\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[Bioseq] Drawing ..."), "{log:?}");
            assert!(
                log.contains("[Bioseq] 2 sequence(s), 1 domain(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[Bioseq] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[Bioseq] Done."), "{log:?}");

            line_combo.set_active(Some(1));
            shape_combo.set_active(Some(1));
            let custom_output = work.join("custom");
            output_entry.set_text(&custom_output.to_string_lossy());
            result_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("custom.png"));
            assert_eq!(
                result,
                format!(
                    "# Basic Biosequence View\nSequences: 2\nDomains: 1\nLongest sequence: 100\nOutput: {}\n",
                    work.join("custom.png").display()
                )
            );
            assert!(work.join("custom.png").is_file());

            domain_entry.set_text(&work.join("missing.tsv").to_string_lossy());
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[Bioseq] Error: domain file not found."),
                "{:?}",
                read_view(&log_view)
            );

            sequence_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[Bioseq] Error: select a sequence file."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Visualize Domain Pattern (NCBI Batch-CDD): all/filtered output and
        // validation.
        {
            let work = temp_path("cdd-view");
            std::fs::create_dir_all(&work).unwrap();
            let fasta = work.join("protein.fa");
            std::fs::write(
                &fasta,
                format!(
                    ">A first\n{}\n>B\n{}\n>C\n{}\n",
                    "A".repeat(10),
                    "B".repeat(20),
                    "C".repeat(30)
                ),
            )
            .unwrap();
            let cdd = work.join("hits.txt");
            std::fs::write(
                &cdd,
                concat!(
                    "Query\tx\n",
                    "Q#1 - >A\tc1\tc2\t1\t5\tc5\tc6\tc7\tKinase\n",
                    "Q#2 - >A\tc1\tc2\t6\t9\tc5\tc6\tc7\tKinase\n",
                    "Q#3 - >B\tc1\tc2\t1\t10\tc5\tc6\tc7\tOther\n",
                    "bad\n",
                ),
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Visualize Domain Pattern (from NCBI Batch-CDD)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Visualize Domain Pattern (from NCBI Batch-CDD)",
            )
            .expect("CDD Domain View setup should find all widgets");
            let fasta_entry: gtk::Entry = loaded.builder.object("fasta_entry").unwrap();
            let cdd_entry: gtk::Entry = loaded.builder.object("cdd_entry").unwrap();
            let domain_entry: gtk::Entry = loaded.builder.object("domain_entry").unwrap();
            let keep_check: gtk::CheckButton = loaded.builder.object("keep_check").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            fasta_entry.set_text(&fasta.to_string_lossy());
            cdd_entry.set_text(&cdd.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("CDDDomainPattern.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Visualize Domain Pattern (from NCBI Batch-CDD)")
            });
            assert_eq!(
                result,
                format!(
                    "# Visualize Domain Pattern (from NCBI Batch-CDD)\nSequences: 3\nDomains: 3\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[CDDView] Drawing ..."), "{log:?}");
            assert!(log.contains("[CDDView] 3 domain hit(s)"), "{log:?}");
            assert!(
                log.contains("[CDDView] 3 sequence(s), 3 domain(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[CDDView] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[CDDView] Done."), "{log:?}");

            domain_entry.set_text("Kinase");
            keep_check.set_active(false);
            let filtered_output = work.join("filtered");
            output_entry.set_text(&filtered_output.to_string_lossy());
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Sequences: 1"));
            assert_eq!(
                result,
                format!(
                    "# Visualize Domain Pattern (from NCBI Batch-CDD)\nSequences: 1\nDomains: 2\nOutput: {}\n",
                    work.join("filtered.png").display()
                )
            );
            assert!(work.join("filtered.png").is_file());
            assert!(
                read_view(&log_view).contains("[CDDView] 2 domain hit(s)"),
                "{:?}",
                read_view(&log_view)
            );

            fasta_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[CDDView] Error: select the protein FASTA."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Visualize Pfam Result (InterPro Web): all/filtered output and
        // validation.
        {
            let work = temp_path("pfam-view");
            std::fs::create_dir_all(&work).unwrap();
            let tsv = work.join("interpro.tsv");
            std::fs::write(
                &tsv,
                concat!(
                    "#comment\n",
                    "A\tc1\t100\tc3\tc4\tKinase\t10\t20\n",
                    "A\tc1\t100\tc3\tc4\tKinase\t30\t40\n",
                    "B\tc1\t80\tc3\tc4\tOther\t5\t15\n",
                    "C\tc1\t50\tc3\tc4\t\t1\t5\n",
                    "D\tc1\t70\tc3\tc4\t\t1\t5\tc8\tc9\tc10\tFallback\n",
                ),
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Visualize Pfam Result (from InterPro Web)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Visualize Pfam Result (from InterPro Web)",
            )
            .expect("Pfam Result setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let domain_entry: gtk::Entry = loaded.builder.object("domain_entry").unwrap();
            let keep_check: gtk::CheckButton = loaded.builder.object("keep_check").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();

            input_entry.set_text(&tsv.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("InterProPfamPattern.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Visualize Pfam Result (from InterPro Web)")
            });
            assert_eq!(
                result,
                format!(
                    "# Visualize Pfam Result (from InterPro Web)\nSequences: 4\nDomains: 5\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(log.contains("[PfamView] Drawing ..."), "{log:?}");
            assert!(
                log.contains("[PfamView] 4 sequence track(s), 5 hit(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!("[PfamView] Wrote {}", default_output.display())),
                "{log:?}"
            );
            assert!(log.contains("[PfamView] Done."), "{log:?}");

            domain_entry.set_text("Kinase");
            keep_check.set_active(false);
            let filtered_output = work.join("filtered");
            output_entry.set_text(&filtered_output.to_string_lossy());
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Sequences: 1"));
            assert_eq!(
                result,
                format!(
                    "# Visualize Pfam Result (from InterPro Web)\nSequences: 1\nDomains: 2\nOutput: {}\n",
                    work.join("filtered.png").display()
                )
            );
            assert!(work.join("filtered.png").is_file());
            assert!(
                read_view(&log_view).contains("[PfamView] 1 sequence track(s), 2 hit(s)"),
                "{:?}",
                read_view(&log_view)
            );

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[PfamView] Error: select the TSV file."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Visualize Gene Structure (GTF/GFF3): default output, gene filtering
        // and validation.
        {
            let work = temp_path("gene-structure");
            std::fs::create_dir_all(&work).unwrap();
            let gff = work.join("annotation.gff3");
            std::fs::write(
                &gff,
                concat!(
                    "##gff-version 3\n",
                    "chr1\t.\tgene\t100\t900\t.\t+\t.\tID=G1\n",
                    "chr1\t.\tmRNA\t100\t900\t.\t+\t.\tID=T1;Parent=G1\n",
                    "chr1\t.\texon\t100\t200\t.\t+\t.\tParent=T1\n",
                    "chr1\t.\texon\t300\t900\t.\t+\t.\tParent=T1\n",
                    "chr1\t.\tmRNA\t100\t900\t.\t+\t.\tID=T2;Parent=G1\n",
                    "chr1\t.\texon\t100\t350\t.\t+\t.\tParent=T2\n",
                    "chr1\t.\texon\t500\t900\t.\t+\t.\tParent=T2\n",
                    "chr2\t.\tgene\t50\t400\t.\t-\t.\tID=G2\n",
                    "chr2\t.\tmRNA\t50\t400\t.\t-\t.\tID=T3;Parent=G2\n",
                    "chr2\t.\texon\t50\t200\t.\t-\t.\tParent=T3\n",
                    "chr2\t.\texon\t250\t400\t.\t-\t.\tParent=T3\n",
                ),
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Visualize Gene Structure (from GTF/GFF3 File)",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Visualize Gene Structure (from GTF/GFF3 File)",
            )
            .expect("Gene Structure GTF/GFF setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let ids_textview: gtk::TextView = loaded.builder.object("ids_textview").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(title_entry.text(), "Gene Structure");

            input_entry.set_text(&gff.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("GeneStructure.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Visualize Gene Structure (from GTF/GFF3 File)")
            });
            assert_eq!(
                result,
                format!(
                    "# Visualize Gene Structure (from GTF/GFF3 File)\nGenes: 2\nTranscripts: 3\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[GeneStructure] Reading {} ...", gff.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[GeneStructure] 2 gene(s), 3 transcript(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[GeneStructure] Wrote {}",
                    default_output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[GeneStructure] Done."), "{log:?}");

            ids_textview.buffer().set_text("G2\n");
            let filtered_output = work.join("filtered");
            output_entry.set_text(&filtered_output.to_string_lossy());
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Genes: 1"));
            assert_eq!(
                result,
                format!(
                    "# Visualize Gene Structure (from GTF/GFF3 File)\nGenes: 1\nTranscripts: 1\nOutput: {}\n",
                    work.join("filtered.png").display()
                )
            );
            assert!(work.join("filtered.png").is_file());

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[GeneStructure] Error: select a GTF/GFF annotation."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Gene Structure View (Advanced): domain-track output, option defaults
        // and validation.
        {
            let work = temp_path("gene-advanced");
            std::fs::create_dir_all(&work).unwrap();
            let gff = work.join("annotation.gff3");
            std::fs::write(
                &gff,
                concat!(
                    "##gff-version 3\n",
                    "chr1\t.\tgene\t1000\t2000\t.\t+\t.\tID=G1\n",
                    "chr1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=T1;Parent=G1\n",
                    "chr1\t.\texon\t1000\t1200\t.\t+\t.\tParent=T1\n",
                    "chr1\t.\texon\t1401\t1800\t.\t+\t.\tParent=T1\n",
                ),
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Gene Structure View (Advanced)",
            );
            super::setup(&loaded.builder, &window, "Gene Structure View (Advanced)")
                .expect("Gene Structure Advanced setup should find all widgets");
            let gxf_entry: gtk::Entry = loaded.builder.object("gxf_entry").unwrap();
            let exon_check: gtk::CheckButton = loaded.builder.object("exon_check").unwrap();
            let strand_check: gtk::CheckButton = loaded.builder.object("strand_check").unwrap();
            let gradient_check: gtk::CheckButton = loaded.builder.object("gradient_check").unwrap();
            let domain_textview: gtk::TextView = loaded.builder.object("domain_textview").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(title_entry.text(), "Gene Structure (Advanced)");
            assert!(exon_check.is_active());
            assert!(strand_check.is_active());
            assert!(gradient_check.is_active());

            gxf_entry.set_text(&gff.to_string_lossy());
            domain_textview.buffer().set_text("T1 10 50 D1\n");
            run_button.emit_clicked();
            let default_output = work.join("GeneStructureAdvanced.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Gene Structure View (Advanced)")
            });
            assert_eq!(
                result,
                format!(
                    "# Gene Structure View (Advanced)\nGenes: 1\nDomains: 1\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains("[GeneStructureAdvanced] Drawing ..."),
                "{log:?}"
            );
            assert!(
                log.contains("[GeneStructureAdvanced] 1 gene(s), 1 domain(s)"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[GeneStructureAdvanced] Wrote {}",
                    default_output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[GeneStructureAdvanced] Done."), "{log:?}");

            gxf_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[GeneStructureAdvanced] Error: select an annotation."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Visualize Motif Pattern: MAST output, option changes and validation.
        {
            let work = temp_path("motif-pattern");
            std::fs::create_dir_all(&work).unwrap();
            let xml = work.join("mast.xml");
            std::fs::write(
                &xml,
                concat!(
                    "<MAST version=\"5\"><sequences>",
                    "<sequence name=\"SeqA\" length=\"100\"><seg>",
                    "<hit pos=\"10\" idx=\"1\" match=\"ACGT\"/>",
                    "<hit pos=\"30\" idx=\"2\" match=\"AC\"/>",
                    "</seg></sequence>",
                    "<sequence name=\"SeqB\" length=\"80\"><seg>",
                    "<hit pos=\"5\" idx=\"0\" match=\"A\"/>",
                    "</seg></sequence>",
                    "</sequences></MAST>"
                ),
            )
            .unwrap();
            let loaded = load_page_in(
                &["Graphics", "BioSequence Structure Illustrator"],
                "Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))",
            );
            super::setup(
                &loaded.builder,
                &window,
                "Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))",
            )
            .expect("Motif Pattern setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let max_spin: gtk::SpinButton = loaded.builder.object("max_spin").unwrap();
            let numbers_check: gtk::CheckButton = loaded.builder.object("numbers_check").unwrap();
            let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(title_entry.text(), "Motif Pattern");
            assert!(numbers_check.is_active());
            assert!(labels_check.is_active());
            assert_eq!(max_spin.value(), 26.0);

            input_entry.set_text(&xml.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("MotifPattern.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Visualize Motif Pattern")
            });
            assert_eq!(
                result,
                format!(
                    "# Visualize Motif Pattern\nSequences: 2\nMotif hits: 3\nMotifs: 3\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(&format!("[MotifPattern] Drawing {} ...", xml.display())),
                "{log:?}"
            );
            assert!(
                log.contains("[MotifPattern] 2 sequence(s), 3 motif(s)"),
                "{log:?}"
            );
            assert!(
                log.contains("[MotifPattern] 3 motif hit(s) drawn"),
                "{log:?}"
            );
            assert!(
                log.contains(&format!(
                    "[MotifPattern] Wrote {}",
                    default_output.display()
                )),
                "{log:?}"
            );
            assert!(log.contains("[MotifPattern] Done."), "{log:?}");

            max_spin.set_value(1.0);
            numbers_check.set_active(false);
            labels_check.set_active(false);
            title_entry.set_text("Custom");
            output_entry.set_text(&work.join("custom").to_string_lossy());
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let custom_output = work.join("custom.png");
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Visualize Motif Pattern")
            });
            assert_eq!(
                result,
                format!(
                    "# Visualize Motif Pattern\nSequences: 2\nMotif hits: 2\nMotifs: 3\nOutput: {}\n",
                    custom_output.display()
                )
            );
            assert!(custom_output.is_file());
            assert!(
                read_view(&log_view).contains("[MotifPattern] 2 motif hit(s) drawn"),
                "{:?}",
                read_view(&log_view)
            );

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[MotifPattern] Error: select a MEME or MAST XML file."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Show Genes on Chromosome: table views, GXF features, advanced
        // extras, basic circos and BLAST-based genome mapping.
        {
            let work = temp_path("show-genes");
            std::fs::create_dir_all(&work).unwrap();
            let table = work.join("genes.tsv");
            std::fs::write(
                &table,
                "chr\tstart\tend\tid\nchr1\t100\t900\tGeneA\nchr1\t2000\t2600\tGeneB\nchr2\t300\t700\tGeneC\n",
            )
            .unwrap();
            let gff = work.join("annotation.gff3");
            std::fs::write(
                &gff,
                concat!(
                    "##gff-version 3\n",
                    "chr1\t.\tgene\t100\t900\t.\t+\t.\tID=G1\n",
                    "chr1\t.\tmRNA\t100\t900\t.\t+\t.\tID=T1;Parent=G1\n",
                    "chr1\t.\tmRNA\t300\t700\t.\t+\t.\tID=T2;Parent=G1\n",
                    "chr2\t.\tgene\t50\t400\t.\t-\t.\tID=G2\n"
                ),
            )
            .unwrap();
            let lengths = work.join("lengths.tsv");
            std::fs::write(
                &lengths,
                "chr\tlength\nchr1\t5000\nchr2\t3000\nchr3\t1500\n",
            )
            .unwrap();
            let colors = work.join("colors.tsv");
            std::fs::write(&colors, "GeneA\t#ff0000\nGeneB\t00ff00\n").unwrap();
            let gene_links = work.join("gene-links.tsv");
            std::fs::write(&gene_links, "GeneA\tGeneC\n").unwrap();
            let heat = work.join("heat.tsv");
            std::fs::write(&heat, "chr1\t100\t1000\t0.2\nchr2\t200\t600\t0.9\n").unwrap();
            let chromosomes = work.join("chromosomes.tsv");
            std::fs::write(&chromosomes, "chr1\t5000\nchr2\t3000\nchr3\t1500\n").unwrap();
            let features = work.join("features.tsv");
            std::fs::write(&features, "chr1\t100\t500\nchr2\t1000\t1800\n").unwrap();
            let circos_links = work.join("circos-links.tsv");
            std::fs::write(&circos_links, "chr1\t200\t400\tchr2\t800\t1200\n").unwrap();
            let gene_sequence = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGACCTGCTAGCTTGGATCCATGCTAGCATCGATCGTAGCTAGGCTAACCGTTAGCATCGATCGTACCTGAGACT";
            let genes_fasta = work.join("genes.fa");
            std::fs::write(&genes_fasta, format!(">GeneA\n{gene_sequence}\n")).unwrap();
            let genome_fasta = work.join("genome.fa");
            std::fs::write(
                &genome_fasta,
                format!(
                    ">chr1\nTTTTT{gene_sequence}GGGGG\n>chr2\n{}\n",
                    "C".repeat(100)
                ),
            )
            .unwrap();

            // Gene Location Visualize (Basic).
            {
                let loaded = load_page_in(
                    &["Graphics", "Show Genes on Chromosome"],
                    "Gene Location Visualize (Basic)",
                );
                super::setup(&loaded.builder, &window, "Gene Location Visualize (Basic)")
                    .expect("Gene Location Basic setup should find all widgets");
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
                let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
                let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                assert_eq!(title_entry.text(), "Gene Location");
                assert!(header_check.is_active());
                assert!(labels_check.is_active());

                input_entry.set_text(&table.to_string_lossy());
                run_button.emit_clicked();
                let default_output = work.join("GeneLocation.png");
                let result = wait_for_result(&result_view, |text| {
                    text.starts_with("# Gene Location Visualize (Basic)")
                });
                assert_eq!(
                    result,
                    format!(
                        "# Gene Location Visualize (Basic)\nGenes: 3\nChromosomes: 2\nOutput: {}\n",
                        default_output.display()
                    )
                );
                assert!(default_output.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains(&format!("[GeneLocation] Drawing {} ...", table.display())),
                    "{log:?}"
                );
                assert!(
                    log.contains("[GeneLocation] 3 gene(s) on 2 chromosome(s)"),
                    "{log:?}"
                );
                assert!(
                    log.contains(&format!(
                        "[GeneLocation] Wrote {}",
                        default_output.display()
                    )),
                    "{log:?}"
                );
                assert!(log.contains("[GeneLocation] Done."), "{log:?}");

                input_entry.set_text("");
                log_view.buffer().set_text("");
                run_button.emit_clicked();
                assert!(
                    read_view(&log_view).contains("[GeneLocation] Error: select a gene table."),
                    "{:?}",
                    read_view(&log_view)
                );
            }

            // Circle Gene View.
            {
                let loaded = load_page_in(
                    &["Graphics", "Show Genes on Chromosome"],
                    "Circle Gene View",
                );
                super::setup(&loaded.builder, &window, "Circle Gene View")
                    .expect("Circle Gene View setup should find all widgets");
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let header_check: gtk::CheckButton = loaded.builder.object("header_check").unwrap();
                let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
                let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                assert_eq!(title_entry.text(), "Circle Gene View");
                assert!(header_check.is_active());
                assert!(labels_check.is_active());

                input_entry.set_text(&table.to_string_lossy());
                run_button.emit_clicked();
                let default_output = work.join("CircleGeneView.png");
                let result =
                    wait_for_result(&result_view, |text| text.starts_with("# Circle Gene View"));
                assert_eq!(
                    result,
                    format!(
                        "# Circle Gene View\nGenes: 3\nChromosomes: 2\nOutput: {}\n",
                        default_output.display()
                    )
                );
                assert!(default_output.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[CircleGeneView] 3 gene(s) on 2 chromosome(s)"),
                    "{log:?}"
                );
                assert!(
                    log.contains(&format!(
                        "[CircleGeneView] Wrote {}",
                        default_output.display()
                    )),
                    "{log:?}"
                );
                assert!(log.contains("[CircleGeneView] Done."), "{log:?}");
            }

            // Gene Location Visualize from GTF/GFF.
            {
                let loaded = load_page_in(
                    &["Graphics", "Show Genes on Chromosome"],
                    "Gene Location Visualize from GTF/GFF",
                );
                super::setup(
                    &loaded.builder,
                    &window,
                    "Gene Location Visualize from GTF/GFF",
                )
                .expect("Gene Location GXF setup should find all widgets");
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let feature_dropdown: gtk::DropDown =
                    loaded.builder.object("feature_dropdown").unwrap();
                let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
                let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
                let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                assert_eq!(title_entry.text(), "Gene Location");
                assert!(labels_check.is_active());

                input_entry.set_text(&gff.to_string_lossy());
                run_button.emit_clicked();
                let default_output = work.join("GeneLocationGXF.png");
                let result = wait_for_result(&result_view, |text| {
                    text.starts_with("# Gene Location Visualize from GTF/GFF")
                });
                assert_eq!(
                    result,
                    format!(
                        "# Gene Location Visualize from GTF/GFF\nFeatures: 2\nChromosomes: 2\nOutput: {}\n",
                        default_output.display()
                    )
                );
                assert!(default_output.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains(&format!("[GeneLocationGXF] Reading {} ...", gff.display())),
                    "{log:?}"
                );
                assert!(
                    log.contains("[GeneLocationGXF] 2 feature(s) on 2 chromosome(s)"),
                    "{log:?}"
                );
                assert!(log.contains("[GeneLocationGXF] Done."), "{log:?}");

                feature_dropdown.set_selected(2);
                let custom_output = work.join("custom_gxf");
                output_entry.set_text(&custom_output.to_string_lossy());
                result_view.buffer().set_text("");
                log_view.buffer().set_text("");
                run_button.emit_clicked();
                let result = wait_for_result(&result_view, |text| {
                    text.starts_with("# Gene Location Visualize from GTF/GFF")
                });
                assert_eq!(
                    result,
                    format!(
                        "# Gene Location Visualize from GTF/GFF\nFeatures: 4\nChromosomes: 2\nOutput: {}\n",
                        custom_output.with_extension("png").display()
                    )
                );
                assert!(custom_output.with_extension("png").is_file());
            }

            // Gene Location Visualize (Advanced).
            {
                let loaded = load_page_in(
                    &["Graphics", "Show Genes on Chromosome"],
                    "Gene Location Visualize (Advanced)",
                );
                super::setup(
                    &loaded.builder,
                    &window,
                    "Gene Location Visualize (Advanced)",
                )
                .expect("Gene Location Advanced setup should find all widgets");
                let table_entry: gtk::Entry = loaded.builder.object("table_entry").unwrap();
                let length_entry: gtk::Entry = loaded.builder.object("length_entry").unwrap();
                let color_entry: gtk::Entry = loaded.builder.object("color_entry").unwrap();
                let link_entry: gtk::Entry = loaded.builder.object("link_entry").unwrap();
                let heat_entry: gtk::Entry = loaded.builder.object("heat_entry").unwrap();
                let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                assert_eq!(title_entry.text(), "Gene Location (Advanced)");

                table_entry.set_text(&table.to_string_lossy());
                length_entry.set_text(&lengths.to_string_lossy());
                color_entry.set_text(&colors.to_string_lossy());
                link_entry.set_text(&gene_links.to_string_lossy());
                heat_entry.set_text(&heat.to_string_lossy());
                run_button.emit_clicked();
                let default_output = work.join("GeneLocationAdvanced.png");
                let result = wait_for_result(&result_view, |text| {
                    text.starts_with("# Gene Location Visualize (Advanced)")
                });
                assert_eq!(
                    result,
                    format!(
                        "# Gene Location Visualize (Advanced)\nChromosomes: 3\nGenes: 3\nLinks: 1\nOutput: {}\n",
                        default_output.display()
                    )
                );
                assert!(default_output.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[GeneLocationAdv] 3 chromosome(s), 3 gene(s), 1 link(s)"),
                    "{log:?}"
                );
                assert!(
                    log.contains(&format!(
                        "[GeneLocationAdv] Wrote {}",
                        default_output.display()
                    )),
                    "{log:?}"
                );
                assert!(log.contains("[GeneLocationAdv] Done."), "{log:?}");

                length_entry.set_text(&work.join("missing.tsv").to_string_lossy());
                log_view.buffer().set_text("");
                run_button.emit_clicked();
                assert!(
                    read_view(&log_view)
                        .contains("[GeneLocationAdv] Error: chromosome length file not found."),
                    "{:?}",
                    read_view(&log_view)
                );
            }

            // Basic Circos.
            {
                let loaded =
                    load_page_in(&["Graphics", "Show Genes on Chromosome"], "Basic Circos");
                super::setup(&loaded.builder, &window, "Basic Circos")
                    .expect("Basic Circos setup should find all widgets");
                let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
                let feature_entry: gtk::Entry = loaded.builder.object("feature_entry").unwrap();
                let link_entry: gtk::Entry = loaded.builder.object("link_entry").unwrap();
                let gap_spin: gtk::SpinButton = loaded.builder.object("gap_spin").unwrap();
                let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                assert_eq!(title_entry.text(), "Basic Circos");
                assert_eq!(gap_spin.value(), 2.0);

                input_entry.set_text(&chromosomes.to_string_lossy());
                feature_entry.set_text(&features.to_string_lossy());
                link_entry.set_text(&circos_links.to_string_lossy());
                run_button.emit_clicked();
                let default_output = work.join("BasicCircos.png");
                let result =
                    wait_for_result(&result_view, |text| text.starts_with("# Basic Circos"));
                assert_eq!(
                    result,
                    format!(
                        "# Basic Circos\nChromosomes: 3\nFeatures: 2\nLinks: 1\nOutput: {}\n",
                        default_output.display()
                    )
                );
                assert!(default_output.is_file());
                let log = read_view(&log_view);
                assert!(
                    log.contains("[BasicCircos] 3 chromosome(s), 2 feature(s), 1 link(s)"),
                    "{log:?}"
                );
                assert!(
                    log.contains(&format!("[BasicCircos] Wrote {}", default_output.display())),
                    "{log:?}"
                );
                assert!(log.contains("[BasicCircos] Done."), "{log:?}");
            }

            // Map Genes on Genome from Sequence Files.
            {
                let loaded = load_page_in(
                    &["Graphics", "Show Genes on Chromosome"],
                    "Map Genes on Genome from Sequence Files",
                );
                super::setup(
                    &loaded.builder,
                    &window,
                    "Map Genes on Genome from Sequence Files",
                )
                .expect("Map Genes setup should find all widgets");
                let genes_entry: gtk::Entry = loaded.builder.object("genes_entry").unwrap();
                let genome_entry: gtk::Entry = loaded.builder.object("genome_entry").unwrap();
                let table_entry: gtk::Entry = loaded.builder.object("table_entry").unwrap();
                let evalue_entry: gtk::Entry = loaded.builder.object("evalue_entry").unwrap();
                let labels_check: gtk::CheckButton = loaded.builder.object("labels_check").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                assert!(labels_check.is_active());

                let hits_path = work.join("hits.tsv");
                genes_entry.set_text(&genes_fasta.to_string_lossy());
                genome_entry.set_text(&genome_fasta.to_string_lossy());
                table_entry.set_text(&hits_path.to_string_lossy());
                run_button.emit_clicked();
                let default_output = work.join("GenesOnGenome.png");
                let result = wait_for_result(&result_view, |text| {
                    text.starts_with("# Map Genes on Genome from Sequence Files")
                });
                let prefix = format!(
                    "# Map Genes on Genome from Sequence Files\nGenes mapped: 1\nImage: {}\nTable: {}\n\n",
                    default_output.display(),
                    hits_path.display()
                );
                assert!(result.starts_with(&prefix), "{result:?}");
                assert!(result.contains("GeneA\tchr1\t"), "{result:?}");
                assert!(default_output.is_file());
                assert!(hits_path.is_file());
                let log = read_view(&log_view);
                assert!(log.contains("[MapGenes] Running BLAST ..."), "{log:?}");
                assert!(log.contains("[MapGenes] 1 gene(s) mapped"), "{log:?}");
                assert!(
                    log.contains(&format!("[MapGenes] Wrote {}", hits_path.display())),
                    "{log:?}"
                );
                assert!(
                    log.contains(&format!("[MapGenes] Wrote {}", default_output.display())),
                    "{log:?}"
                );
                assert!(log.contains("[MapGenes] Done."), "{log:?}");

                evalue_entry.set_text("not-a-number");
                log_view.buffer().set_text("");
                run_button.emit_clicked();
                assert!(
                    read_view(&log_view).contains("[MapGenes] Error: invalid E-value."),
                    "{:?}",
                    read_view(&log_view)
                );
            }

            let _ = std::fs::remove_dir_all(&work);
        }

        // Advanced Circos: new page rendering with tracks, features and links.
        {
            let work = temp_path("advanced-circos");
            std::fs::create_dir_all(&work).unwrap();
            let chromosomes = work.join("chromosomes.tsv");
            std::fs::write(&chromosomes, "chr1\t5000\nchr2\t3000\n").unwrap();
            let track = work.join("track.tsv");
            std::fs::write(&track, "chr1\t100\t500\t0.2\n").unwrap();
            let features = work.join("features.tsv");
            std::fs::write(&features, "chr1\tGeneA\t100\t500\t255,0,0\n").unwrap();
            let links = work.join("links.tsv");
            std::fs::write(&links, "chr1\t200\t400\tchr2\t800\t1200\n").unwrap();
            let loaded = load_page_in(&["Graphics"], "Advanced Circos");
            super::setup(&loaded.builder, &window, "Advanced Circos")
                .expect("Advanced Circos setup should find all widgets");
            let chr_entry: gtk::Entry = loaded.builder.object("chr_entry").unwrap();
            let track_textview: gtk::TextView = loaded.builder.object("track_textview").unwrap();
            let feature_entry: gtk::Entry = loaded.builder.object("feature_entry").unwrap();
            let link_entry: gtk::Entry = loaded.builder.object("link_entry").unwrap();
            let title_entry: gtk::Entry = loaded.builder.object("title_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(title_entry.text(), "Advanced Circos");

            chr_entry.set_text(&chromosomes.to_string_lossy());
            track_textview.buffer().set_text(&track.to_string_lossy());
            feature_entry.set_text(&features.to_string_lossy());
            link_entry.set_text(&links.to_string_lossy());
            run_button.emit_clicked();
            let default_output = work.join("AdvancedCircos.png");
            let result =
                wait_for_result(&result_view, |text| text.starts_with("# Advanced Circos"));
            assert_eq!(
                result,
                format!(
                    "# Advanced Circos\nChromosomes: 2\nTracks: 1\nFeatures: 1\nLinks: 1\nOutput: {}\n",
                    default_output.display()
                )
            );
            assert!(default_output.is_file());
            let log = read_view(&log_view);
            assert!(
                log.contains(
                    "[AdvancedCircos] 2 chromosome(s), 1 track(s), 1 feature(s), 1 link(s)"
                ),
                "{log:?}"
            );
            assert!(log.contains("[AdvancedCircos] Done."), "{log:?}");

            chr_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view)
                    .contains("[AdvancedCircos] Error: select a chromosome length table."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        // Comparative Genomics + MCScanX: every new page loads its UI and
        // wires its controller.
        {
            for title in [
                "PPI Predict",
                "Genome Length Filter",
                "Genome Analysis Init",
                "Quick Run MCScanX Wrapper",
                "One Step MCScanX",
                "Dual Systemy Plot for MCscanX",
                "Text Merge for MCScanX",
                "Multiple Synteny Plot",
                "Text Transformat for Micro-Synteny View",
                "Multiple Micro-synteny View",
                "Unlimited Synteny Plot for MCScanX",
                "Find Gene Block Evolutionary Path by Gene Pairs",
                "Pseudo Synteny Gene Block",
                "Genome Gene Dotplot",
                "PAF Viz",
                "PAF Ref. Cov Calc",
                "GFA Viz",
            ] {
                assert!(super::is_implemented(title), "{title} must be implemented");
                let loaded = load_page_in(&["Graphics", "Comparative Genomics"], title);
                super::setup(&loaded.builder, &window, title)
                    .unwrap_or_else(|error| panic!("{title} setup failed: {error}"));
            }

            let title = "Quick Run MCScanX Wrapper";
            {
                let loaded = load_page_in(&["Graphics", "Comparative Genomics"], title);
                super::setup(&loaded.builder, &window, title).unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                run_button.emit_clicked();
                assert!(
                    read_view(&log_view)
                        .contains("[MCScanX] Error: select the merged BLAST table."),
                    "{title}: {:?}",
                    read_view(&log_view)
                );
            }
            let title = "One Step MCScanX";
            {
                let loaded = load_page_in(&["Graphics", "Comparative Genomics"], title);
                super::setup(&loaded.builder, &window, title).unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                run_button.emit_clicked();
                assert!(
                    read_view(&log_view).contains(
                        "[MCScanX] Error: select the two genome FASTA files and the two GFF3/GTF annotations."
                    ),
                    "{title}: {:?}",
                    read_view(&log_view)
                );
            }
        }

        // Graphics closeout: Random Item/Figure Select performs its short
        // animated draw and writes the selected item to the Result tab.
        {
            let loaded = load_page_in(&["Graphics"], "Random Item/Figure Select");
            super::setup(&loaded.builder, &window, "Random Item/Figure Select")
                .expect("Random Item/Figure Select setup should find all widgets");
            let items_view: gtk::TextView = loaded.builder.object("items_textview").unwrap();
            let result_label: gtk::Label = loaded.builder.object("result_label").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let select_button: gtk::Button = loaded.builder.object("select_btn").unwrap();
            items_view.buffer().set_text("alpha\nbeta\n");
            select_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Random Item Select")
            });
            assert!(result.starts_with("# Random Item Select\n\n"), "{result:?}");
            let chosen = result_label.label().to_string();
            assert!(
                matches!(chosen.as_str(), "alpha" | "beta"),
                "unexpected selection {chosen:?}"
            );
            assert!(result.contains(&chosen), "{result:?}");
            assert!(
                read_view(&log_view).contains(&format!("[Random] Selected: {chosen}")),
                "{:?}",
                read_view(&log_view)
            );
            assert!(select_button.is_sensitive());
        }

        // Graphics closeout: both AB1 pages read the fixture traces and write
        // PNG figures through the shared ABIF reader.
        {
            let fixture_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ab1");
            let read1 = fixture_dir.join("read1.ab1");
            let read2 = fixture_dir.join("read2.ab1");
            let work = temp_path("ab1-pages");
            std::fs::create_dir_all(&work).unwrap();
            let paths = format!("{}\n{}\n", read1.display(), read2.display());

            {
                let loaded = load_page_in(&["Graphics", "Multi. Ab1 Viz"], "Multi. Ab1 View");
                super::setup(&loaded.builder, &window, "Multi. Ab1 View")
                    .expect("Multi. Ab1 View setup should find all widgets");
                let files_view: gtk::TextView = loaded.builder.object("files_textview").unwrap();
                let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                files_view.buffer().set_text(&paths);
                output_entry.set_text(&work.join("Ab1View.png").to_string_lossy());
                run_button.emit_clicked();
                let result =
                    wait_for_result(&result_view, |text| text.starts_with("# Multi. Ab1 View"));
                assert!(result.contains("Reads: 2\n"), "{result:?}");
                assert!(work.join("Ab1View.png").is_file());
                assert!(
                    read_view(&log_view).contains("[Ab1View] Done."),
                    "{:?}",
                    read_view(&log_view)
                );
                assert!(run_button.is_sensitive());
            }
            {
                let loaded = load_page_in(&["Graphics", "Multi. Ab1 Viz"], "Multi. Ab1 Align");
                super::setup(&loaded.builder, &window, "Multi. Ab1 Align")
                    .expect("Multi. Ab1 Align setup should find all widgets");
                let files_view: gtk::TextView = loaded.builder.object("files_textview").unwrap();
                let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
                let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
                let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
                let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
                files_view.buffer().set_text(&paths);
                output_entry.set_text(&work.join("Ab1Align.png").to_string_lossy());
                run_button.emit_clicked();
                let result =
                    wait_for_result(&result_view, |text| text.starts_with("# Multi. Ab1 Align"));
                assert!(result.contains("Reads: 2\n"), "{result:?}");
                assert!(result.contains("Columns: 13\n"), "{result:?}");
                assert!(work.join("Ab1Align.png").is_file());
                assert!(
                    read_view(&log_view).contains("[Ab1Align] Done."),
                    "{:?}",
                    read_view(&log_view)
                );
                assert!(run_button.is_sensitive());
            }
            let _ = std::fs::remove_dir_all(&work);
        }

        // Graphics closeout: Tree Annotation reads a Newick tree and optional
        // label table, then writes an annotated PNG.
        {
            let work = temp_path("tree-annotation");
            std::fs::create_dir_all(&work).unwrap();
            let newick = work.join("tree.nwk");
            let annotations = work.join("annotations.tsv");
            let output = work.join("tree.png");
            std::fs::write(&newick, "((A:1,B:2)AB:3,(C:2,D:1):1,E:4);").unwrap();
            std::fs::write(
                &annotations,
                "label\tannotation\tcolour\nA\tGroup A\t#26a269\nB\tGroup A\nC\tGroup B\nAB\tClade AB\t#1c71d8\n",
            )
            .unwrap();
            let loaded = load_page_in(&["Graphics"], "Tree Annotation");
            super::setup(&loaded.builder, &window, "Tree Annotation")
                .expect("Tree Annotation setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let annotation_entry: gtk::Entry = loaded.builder.object("annotation_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            input_entry.set_text(&newick.to_string_lossy());
            annotation_entry.set_text(&annotations.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result =
                wait_for_result(&result_view, |text| text.starts_with("# Tree Annotation"));
            assert!(result.contains("Leaves: 5\n"), "{result:?}");
            assert!(result.contains("Annotations: 4\n"), "{result:?}");
            assert!(output.is_file());
            assert!(
                read_view(&log_view).contains("[TreeAnnotation] Done."),
                "{:?}",
                read_view(&log_view)
            );
            assert!(run_button.is_sensitive());
            let _ = std::fs::remove_dir_all(&work);
        }

        // Simple Ka/Ks Calculator: the AXT selector, method/code dropdowns,
        // output and optional details fields drive the external kaks release.
        #[cfg(unix)]
        {
            let work = temp_path("simple-kaks");
            std::fs::create_dir_all(&work).unwrap();
            let program = super::simple_ka_ks_calculator::install_test_tool(&work).unwrap();
            let _guard = TestEnvGuard::set("GNTOOLS_KAKS", program.as_os_str());
            let input =
                PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/kaks/tiny.axt");
            let output = work.join("first.kaks");
            let loaded = load_page_in(&["Others"], "Simple Ka/Ks Calculator");
            super::setup(&loaded.builder, &window, "Simple Ka/Ks Calculator")
                .expect("Simple Ka/Ks Calculator setup should find all widgets");
            let input_entry: gtk::Entry = loaded.builder.object("input_entry").unwrap();
            let method_dropdown: gtk::DropDown = loaded.builder.object("method_dropdown").unwrap();
            let code_dropdown: gtk::DropDown = loaded.builder.object("code_dropdown").unwrap();
            let details_entry: gtk::Entry = loaded.builder.object("details_entry").unwrap();
            let output_entry: gtk::Entry = loaded.builder.object("output_entry").unwrap();
            let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();
            let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
            let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
            assert_eq!(method_dropdown.selected(), 0);
            assert_eq!(code_dropdown.selected(), 0);
            assert_eq!(method_dropdown.model().unwrap().n_items(), 12);
            assert_eq!(code_dropdown.model().unwrap().n_items(), 25);

            input_entry.set_text(&input.to_string_lossy());
            output_entry.set_text(&output.to_string_lossy());
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| {
                text.starts_with("# Simple Ka/Ks Calculator")
            });
            assert!(
                result.contains(&format!("Input: {}\n", input.display())),
                "{result:?}"
            );
            assert!(
                result.contains(&format!("Output: {}\n", output.display())),
                "{result:?}"
            );
            assert!(result.contains("Method: NG\n"), "{result:?}");
            assert!(
                result.contains("Genetic code: 1 - Standard Code\n"),
                "{result:?}"
            );
            assert!(result.contains("Details: (not written)\n"), "{result:?}");
            assert!(result.contains("Result rows: 1\n"), "{result:?}");
            assert!(result.contains("Result columns: 5\n"), "{result:?}");
            assert!(result.contains("pair1\tNG\t0.1\t0.2\t0.5"), "{result:?}");
            assert!(output.is_file());
            assert!(
                read_view(&log_view).contains("[KaKs] Done."),
                "{:?}",
                read_view(&log_view)
            );
            assert!(run_button.is_sensitive());

            let details = work.join("second.details");
            method_dropdown.set_selected(9);
            code_dropdown.set_selected(8);
            details_entry.set_text(&details.to_string_lossy());
            result_view.buffer().set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            let result = wait_for_result(&result_view, |text| text.contains("Method: MS\n"));
            assert!(result.contains("Method: MS\n"), "{result:?}");
            assert!(
                result.contains("Genetic code: 11 - Bacterial/Archaeal/Plant Plastid\n"),
                "{result:?}"
            );
            assert!(
                result.contains(&format!("Details: {}\n", details.display())),
                "{result:?}"
            );
            assert!(details.is_file());
            assert!(
                read_view(&log_view).contains("[KaKs] Done."),
                "{:?}",
                read_view(&log_view)
            );
            assert!(run_button.is_sensitive());

            let calls =
                std::fs::read_to_string(program.parent().unwrap().join("calls.log")).unwrap();
            assert!(calls.contains("-m NG -c 1"), "{calls:?}");
            assert!(calls.contains("-m MS -c 11"), "{calls:?}");
            assert!(
                calls.contains(&format!("-d {}", details.display())),
                "{calls:?}"
            );

            input_entry.set_text("");
            log_view.buffer().set_text("");
            run_button.emit_clicked();
            assert!(
                read_view(&log_view).contains("[KaKs] Error: select an input AXT file."),
                "{:?}",
                read_view(&log_view)
            );
            let _ = std::fs::remove_dir_all(&work);
        }

        crate::window::test_main_window_shell();
    }
}
