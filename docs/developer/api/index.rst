API reference
=============

Generated module reference. Every module listed here is imported from the
source tree by Sphinx; see :doc:`../architecture` and :doc:`../helpers` for the
prose overview.

Regenerate this index with ``python3 update_api_index.py`` (run from ``docs/``)
after adding or renaming a module.

Application modules
-------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   gntools.app_info
   gntools.config
   gntools.page_loader
   gntools.menu_structure

Tool modules
------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   gntools.tools.ab1_align
   gntools.tools.ab1_utils
   gntools.tools.ab1_view
   gntools.tools.admixture_viz
   gntools.tools.bam_state_assessor
   gntools.tools.bam_subset
   gntools.tools.bam_view_wig
   gntools.tools.basic_circos
   gntools.tools.batch_string_replace
   gntools.tools.batch_translate_cds_to_protein
   gntools.tools.big_file_preview
   gntools.tools.biosequence_view
   gntools.tools.blast_anno
   gntools.tools.blast_defaults
   gntools.tools.blast_extra
   gntools.tools.blast_remote
   gntools.tools.blast_wrappers
   gntools.tools.blast_xml_plots
   gntools.tools.blast_xml_tables
   gntools.tools.blast_zone
   gntools.tools.blat_alignment
   gntools.tools.blosum62_data
   gntools.tools.browse_matrix
   gntools.tools.bulk_ncbi_sequence_download_advanced
   gntools.tools.cdd_domain_view
   gntools.tools.circle_gene_view
   gntools.tools.color_picker
   gntools.tools.complete_orf_predict_batch_mode
   gntools.tools.complete_partial_orf_predict_single_mode
   gntools.tools.cubic_heatmap
   gntools.tools.de_comparison_prepare
   gntools.tools.degs_dist_plot
   gntools.tools.discrete_color_scheme
   gntools.tools.dnafull_data
   gntools.tools.dual_synteny_plot
   gntools.tools.efp_browser
   gntools.tools.efp_browser_multiple
   gntools.tools.egel_image
   gntools.tools.eggnog_helper
   gntools.tools.enrichment_bar_plot
   gntools.tools.expression_correlation
   gntools.tools.expression_plot
   gntools.tools.fasta_extract
   gntools.tools.fasta_extract_recommended
   gntools.tools.fasta_get_representative
   gntools.tools.fasta_id_utils
   gntools.tools.fasta_stats
   gntools.tools.fasta_subseq
   gntools.tools.fasta_to_table_convert
   gntools.tools.fasta_window_stat
   gntools.tools.fetch_timetree
   gntools.tools.file_line_count
   gntools.tools.file_md5sum
   gntools.tools.genbank_info_extract
   gntools.tools.genbank_to_fasta
   gntools.tools.gene_dotplot
   gntools.tools.gene_family_structure
   gntools.tools.gene_location_advanced
   gntools.tools.gene_location_basic
   gntools.tools.gene_location_from_gxf
   gntools.tools.gene_structure_advanced
   gntools.tools.gene_structure_gxf
   gntools.tools.genome_analysis_init
   gntools.tools.genome_length_filter
   gntools.tools.genome_walking
   gntools.tools.gfa_viz
   gntools.tools.go_annotation
   gntools.tools.go_bingo
   gntools.tools.go_enrichment
   gntools.tools.go_level_compare
   gntools.tools.go_level_count
   gntools.tools.go_term_parse
   gntools.tools.grouped_distribution
   gntools.tools.gxf_cat
   gntools.tools.gxf_fix
   gntools.tools.gxf_gene_density
   gntools.tools.gxf_gene_position_info_extract
   gntools.tools.gxf_genome_match_test
   gntools.tools.gxf_id_prefix
   gntools.tools.gxf_io
   gntools.tools.gxf_mrna_feature_re_calc
   gntools.tools.gxf_page_base
   gntools.tools.gxf_patch
   gntools.tools.gxf_phase_check
   gntools.tools.gxf_quick_diagnosis
   gntools.tools.gxf_re_build_from_sequences
   gntools.tools.gxf_region_overlap
   gntools.tools.gxf_rename
   gntools.tools.gxf_representative_gxf
   gntools.tools.gxf_representative_id
   gntools.tools.gxf_select
   gntools.tools.gxf_sequences_extract
   gntools.tools.gxf_split
   gntools.tools.gxf_stat
   gntools.tools.gxf_struct_compare
   gntools.tools.heatmap
   gntools.tools.hts_bin_cov
   gntools.tools.id_prefix
   gntools.tools.id_rename
   gntools.tools.id_simplify
   gntools.tools.interpro_pfam_view
   gntools.tools.invalid_char_clean
   gntools.tools.java_collections
   gntools.tools.kegg_enrichment
   gntools.tools.kegg_map
   gntools.tools.layout_heatmap
   gntools.tools.map_genes_on_genome
   gntools.tools.mast_xml_parse
   gntools.tools.mcscanx_text_merge
   gntools.tools.meme_mast_xml_to_tab
   gntools.tools.merge_and_split
   gntools.tools.merge_bam_region
   gntools.tools.micro_synteny_format
   gntools.tools.micro_synteny_plot
   gntools.tools.micro_synteny_view
   gntools.tools.motif_matrix_generate
   gntools.tools.motif_pattern
   gntools.tools.msa_trim
   gntools.tools.msa_viewer
   gntools.tools.multiple_synteny_plot
   gntools.tools.ncbi_sequence_download_basic
   gntools.tools.ncbi_smart_mixed_id_fetch
   gntools.tools.ncbi_utils
   gntools.tools.needleman_wunsch
   gntools.tools.newick_subtree
   gntools.tools.orf_utils
   gntools.tools.paf_ref_cov
   gntools.tools.paf_viz
   gntools.tools.phylo_wrappers
   gntools.tools.plantcare_classes
   gntools.tools.plantcare_classify
   gntools.tools.ppi_predict
   gntools.tools.pretty_table
   gntools.tools.primer_check
   gntools.tools.protein_parameter_calc
   gntools.tools.protein_similarity_matrix
   gntools.tools.pseudo_synteny_block
   gntools.tools.qpcr_summary
   gntools.tools.random_item_select
   gntools.tools.rpkm_tpm_calculate
   gntools.tools.seq_logo
   gntools.tools.sequence_manipulate
   gntools.tools.sequence_pattern_locate
   gntools.tools.sequencing_data_recommend
   gntools.tools.simple_enrich
   gntools.tools.simple_pca
   gntools.tools.simple_tree_view
   gntools.tools.six_frame_translate
   gntools.tools.sra_run_info
   gntools.tools.sra_xml_to_table
   gntools.tools.srr_to_ena_info
   gntools.tools.ssrminer
   gntools.tools.synteny_path
   gntools.tools.table_append
   gntools.tools.table_cast
   gntools.tools.table_collapse
   gntools.tools.table_column_batch_select
   gntools.tools.table_column_collapse
   gntools.tools.table_column_select
   gntools.tools.table_column_unique
   gntools.tools.table_merge
   gntools.tools.table_row_manipulate
   gntools.tools.table_transposition
   gntools.tools.tau_calc
   gntools.tools.text_block_extract
   gntools.tools.tga_color_code
   gntools.tools.trans_value_sum
   gntools.tools.tree_builder
   gntools.tools.tree_visualizer
   gntools.tools.unrooted_tree_view
   gntools.tools.upset_plot
   gntools.tools.upset_plot_batch
   gntools.tools.venn_diagram
   gntools.tools.volcano_plot
   gntools.tools.widgets
   gntools.tools.zip_utils
