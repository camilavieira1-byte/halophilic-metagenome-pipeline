# Biosynthetic potential of the global saline microbiome

Code for the analyses and figures in *[title]*, Vieira et al.

This pipeline (all versions): https://doi.org/10.5281/zenodo.24981770
This release (v1.0.1): https://doi.org/10.5281/zenodo.25011933
Derived data: https://doi.org/10.5281/zenodo.24981730
Viral catalogue: https://doi.org/10.5281/zenodo.23397184
Raw reads: public SRA/ENA accessions listed in
`analysis_metadata_v4_biosamples.csv` (Zenodo).

## Dataset

1,051 sequencing runs from 643 BioSamples across 11 saline
environment types and 121 curated sampling sites, assembled into
95 coassemblies, yielding 2,029 MAGs, 7,163 vOTUs and 14,471 gene
cluster families. Community analyses use the 638 BioSamples that
have coordinates, read counts and a non-zero detection in all
three layers.

## Layout

    scripts/00_qc_assembly/   read QC, coassembly, eukaryote filtering
    scripts/00_binning/       binning, refinement, MAG QC
    scripts/01_bgc/           antiSMASH over the coassemblies
    scripts/02_gcf/           dereplication and BiG-SCAPE clustering
    scripts/03_quant/         read recruitment, pooling validation
    scripts/04_detect/        detection rule, rarefaction, matrices
    scripts/05_community/     PERMANOVA, Mantel, varpart, decay
    scripts/06_phylogeny/     phylogenetic signal, thioamitide tree
    scripts/07_coupling/      MAG-GCF co-occurrence
    scripts/08_figures/       figures 1-4
    env/                      conda environment exports

## Pipeline and software

| Stage | Tool | Script |
|---|---|---|
| Read QC | fastp v0.23.2 | `00_qc_assembly/fastp_array.slurm` |
| Coassembly | MEGAHIT v1.2.9 | `00_qc_assembly/batches/megahit_*.sh` |
| Assembly QC | MetaQUAST v5.2.0 | `00_qc_assembly/submit_metaquast.sh` |
| Eukaryote filter | EukRep v1.1.0 | `00_qc_assembly/drreurep.sh` |
| Mapping for binning | BWA-MEM v0.7.17 | `00_binning/map_bwa_prok.sh` |
| Binning | MetaBAT2 v2.15, MaxBin2 v2.2.7, CONCOCT v1.1.0 | `00_binning/run_*.sh` |
| Bin refinement | DAS Tool v1.1.6 | `00_binning/run_dastool_all.sh` |
| MAG QC | CheckM v1.2.2, CheckM2 v1.1.0 | `00_binning/checkm_*.sh` |
| BGC prediction | antiSMASH v8.0.4 | `01_bgc/as_95_array.sh` |
| BGC clustering | BiG-SCAPE v2.0.3, Pfam 39.0, MIBiG 4.0 | `02_gcf/bs_cluster.sh` |
| Quantification | CoverM v0.6.1 | `03_quant/*_remap.sh` |
| Viral catalogue | geNomad v1.8.0 + PhaBOX v2 (union), CheckV v1.0.1 | (companion repo) |
| Trees | IQ-TREE v3.1.4 | `06_phylogeny/`, `08_figures/` |

`04_detect/build_all.py` applies the detection rule and writes the
abundance matrices. Usage:

    build_all.py <gcf|votu|mag> <sweep|build> [ratio] [floor]

The matrices in the paper use `build <layer> 0.5 300`, a coverage
ratio of 0.5 against expected breadth and 300 aligned bases.
`sweep` reproduces the threshold sensitivity analysis.

## Not in this repository

Three steps ran interactively and have no wrapper script on disk.
The commands and versions are given here so they can be repeated;
their outputs are on Zenodo.

- **dRep v3.3.0** — MAG dereplication before CheckM filtering.
- **GTDB-Tk v2.8.0, release r232** — `classify_wf` for taxonomy and
  the bac120 and ar53 alignments behind every phylogenetic result.
  Only r232 is used; an earlier r226 assignment was superseded and
  is not deposited.
- **MinCED v0.4.2** — CRISPR array detection in the 2,029 MAGs for
  virus-host linking.
The **121 site labels** are curated, not computed. They live in
column `Site` of `analysis_metadata_v4_biosamples.csv` and group
BioSamples by sampling locality where coordinates were rounded or
reported at differing precision between studies. The 191 distinct
coordinate pairs in the same file give the alternative grouping;
the paper reports site-level results on the 121 labels and the
coordinate grouping as a sensitivity analysis. No script
reconstructs the labels: the metadata file is their provenance.

The **viral catalogue** is built in the companion repository
(https://github.com/camilavieira1-byte/virusfromsalineenvironmentscatalog,
archived at https://doi.org/10.5281/zenodo.23397184): viral
contigs identified by the union of geNomad v1.8.0 and PhaBOX v2
calls, contamination and provirus checks with PhaBOX v2, quality
and completeness with CheckV v1.0.1, and species-level clustering
with PhaBOX v2 at 95% ANI over 85% alignment fraction. This study
uses the main catalogue of 7,163 vOTUs unchanged; only the
per-BioSample quantification of it
(`03_quant/votu_remap_collated.sh`) is done here.

## Reproducing

1. Recreate environments from `env/*.yml`.
2. Fetch the derived data from Zenodo into the working directory.
3. Run `04_detect/build_all.py` to rebuild the matrices, or use
   the deposited ones.
4. Run the scripts in `05_community/` in any order; each is
   self-contained and reads the matrices and metadata.
5. Figures: `08_figures/figure1_v6.R` (Fig 1), `figure_bgc.R`
   (Fig 2), `figure3_v1.R` (Fig 3) and `figure4_v1.R` (Fig 4, which
   composites the iTOL tree export with the statistical panels).
   `figure1_v6.R` needs PROJ data; if `sf` reports a missing CRS, set
   `PROJ_DATA` and `GDAL_DATA` to the environment's `share/`
   directories.

Scripts take their paths from two environment variables:

    export SALINE_BASE=/path/to/derived/data     # Zenodo contents
    export READS_BASE=/path/to/trimmed/reads     # assembly stage only

`SALINE_BASE` defaults to the current directory in the R and
Python scripts; the shell scripts require it. Only the assembly
and a few MAG-mapping scripts need `READS_BASE`.

The SLURM wrappers carry `--account=YOUR_SLURM_ACCOUNT` along with
partition and memory settings from the cluster this ran on. They
are examples rather than portable job scripts: adjust them, or run
the underlying commands directly.
