# Computational figure / method crosswalk

|Plate|Sources|Actual production entry|
|---|---|---|
|Figures 1–3,5|Frozen main_figure_tsv; Figure 5 uses strict-sciatica donor-specific data, not the obsolete LDH staging slot.|integration_assets/code_release/figures/main_computational.py F1,F2,F3,F5|
|Figure 4|Five-tissue and joint tables, November marker/direction sources, full-cis monocyte tracks, signal pairs, FOCUS weights and signed LD.|Same script F4; external/ and cis/scripts/ in revision_multimethod_20261210; historical scripts/12_post_nomination_extension and 13_publication_update/figure4.py.|
|Figure 6|Frozen spinal display; independently prepared GSE249746 coordinates, subtype eligibility and scDRS sensitivity tables.|Same script F6; derive_display_py.py and atlas/scripts/ production.|
|Figure 7|Nine original CCD pools; CEL, author matrix, Txnl1 contrasts, actual ranked genes and gene-set membership.|Same script F7; derive_display_R.R and core/{prep09.py,formal09.R,cel09.R,pathways09.R}.|
|S9, S19–S22 and key computational tables|Licensed frozen component inputs plus the new branch tables.|integration_assets/code_release/supplements/prepare_tables.py, supp_plots.py, write_tables.mjs and assemble_xlsx.py. Historical experimental PDF assembly is private.|
|Earlier S21–22, now S17–18|Previously assembled marker, direction and descriptive DRG data.|scripts/13_publication_update/supp/plot_S21_S22.py and scripts/12_post_nomination_extension/.|

Set SCIATICA_RESULTS_ROOT, SCIATICA_PANEL_ROOT and SCIATICA_20261128_FIG4 to authorized local inputs; put display derivatives in integration_assets/source_data/figure_inputs. For example: python integration_assets/code_release/figures/main_computational.py 4 7. Supplement paths and frozen inputs are defined in prepare_tables.py. Figure 1 has a schematic label for follow-up only. Figure 8 and experimental datasets/analyses are not distributed. The base and extension releases are not interchangeable.

Dependency groups and versions: manifests/integration_software_versions.tsv; see docs/integration_runbook.md for working directories, relative input/output contracts and separate environments. Rendering uses matplotlib/numpy/pandas/scipy/Pillow; atlas display uses scanpy/anndata, public rat CEL and pathways require oligo/pd.clariom.s.rat/limma/edgeR/DESeq2/fgsea. Spreadsheet export requires compatible @oai/artifact-tool; no proprietary runtime bundled. Data and LD are not included. Do not interpret smoke tests as de novo reruns.

Source-data-only replay: place the numeric panel tables in integration_assets/source_data/main_figures and the keyed figure_inputs under integration_assets/source_data. Set SCIATICA_FIGURE_REPLAY_PACKAGED=1 and optionally SCIATICA_FIGURE_EXPORT_ROOT to a fresh directory. Run main_computational.py 1 2 3 4 5 6 7. The package SHA verification is a release-identity check, independent of scientific validity.
