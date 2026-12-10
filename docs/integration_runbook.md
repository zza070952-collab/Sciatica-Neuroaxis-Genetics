# Post-nomination computational analyses

These programs were used on the authors’ prepared inputs. Syntax and release-contract checks are not a full analysis rerun. The main repository describes the original FinnGen pipeline. This revision adds the computational branches listed in the provenance and data manifests. Datasets, individual genotypes, manuscripts, wet-lab code/data and third-party software are not distributed. Obtain each input and tool from its original provider under its access terms. No new software licence is asserted.

## Prepare before running

Follow the base environment instructions. Use the historical version manifest and upstream documentation for separate MAGMA, LDSC, FUSION, MA-FOCUS, PoPS, coloc/susieR, scDRS, CELLECT, cNMF and Bioconductor environments. Bind the seven input/tool path slots listed in `manifests/integration_path_slots.tsv` with local absolute POSIX paths. Key inherited inputs are the frozen Phase 3 tables (relative to the project), authorized FinnGen GWAS, GTEx prediction weights, EUR/FIN LD references, licensed chain and expression data, and published barcode/age metadata. Create a NEW reconstruction at `$PROJECT_ROOT/revision_multimethod_20261210` with `python scripts/materialize_integration.py "$PROJECT_ROOT/revision_multimethod_20261210"`. Keep `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`. Do not point a replay at an existing production tree.

From the corresponding branch working directory under that tree, use the command sequence below after preparing the contract inputs. Stage-specific output and matrix paths in each script are relative to the working directory or script. Do not run these as an all-in-one clean-install recipe: they use manuscript-specific prepared input tables.

|Stage|Working directory / main production entry|Interpretation / dependency|
|---|---|---|
|M00|core: python audit00.py; python hm3audit.py|Post-nomination ranking + HM3 comparison only; not recovery of historical S9 production.|
|M01|external: python magma_external.py; python external_fusion.py|External UKB resources overlap across releases. Separate risk differences and log odds.|
|M02|external: python pops_run.py|Published PoPS reference and genome-wide discovery input required.|
|M03|external: bash run_full_region.sh|Region-wide GTEx weight contracts and matched LD, null retained. Not a single-gene causal probability.|
|M04–05|cis: Rscript scripts/abf.R; Rscript scripts/susie.R; Rscript scripts/drg_matrixeqtl.R; Rscript scripts/drg_coloc.R|Follow prepare/query helpers and numerical resource contracts first. Unresolved dose allele precludes signed DRG inference.|
|M06–08|atlas: python scripts/prepare.py; python scripts/magma.py; python scripts/scdrs_atlas.py; bash scripts/cellex.sh; bash scripts/sldsc.sh|Run under the appropriate pinned stage environment. Retain non-estimable subtypes. Prepared public atlas object/reference SNP annotations required.|
|M09|core: python prep09.py; Rscript formal09.R; Rscript cel09.R; Rscript pathways09.R|Public rat datasets; matched Clariom S Rat platform. Author matrix and CEL reprocessing reuse nine pools; enrichment within model and library.|
|M10|atlas: bash scripts/cnmf.sh; python scripts/cnmf_finish.py; python scripts/cnmf_project.py|Exploratory program estimates, not independent GWAS verification.|

Staged production script hashes and path adaptations are in `manifests/integration_script_provenance.tsv`. For historical source boundaries see `docs/reproducibility_limitations.md` (where present) and the base repository. No historical missing producer has been invented. The data access manifest lists external data, not permission to redistribute them. The licence remains pending unless a later author release states otherwise.
