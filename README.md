# Biosynthetic potential of the global saline microbiome

Code for the analyses and figures in *[title]*, Vieira et al.

This pipeline (all versions): https://doi.org/10.5281/zenodo.24981770
Each tagged release is archived under that concept DOI; cite the
version-specific DOI shown on the Zenodo record for the release you used.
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
    scripts/06_phylogeny/     phylogenetic signal, repertoire Mantel,
                              thioamitide tree, iTOL BGC datasets
    scripts/08_figures/       figures
    scripts/09_hostlink/      virus-host linking, iTOL virus datasets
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
| Repertoire Mantel | vegan, ape | `06_phylogeny/mantel_repertoire.R` |
| Virus-host linking | MinCED v0.4.2, BLAST+ v2.17.0 | `09_hostlink/crispr_link.slurm`, `09_hostlink/build_virus_host_links.py` |

`04_detect/build_all.py` applies the detection rule and writes the
abundance matrices. Usage:

    build_all.py <gcf|votu|mag> <sweep|build> [ratio] [floor]

The matrices in the paper use `build <layer> 0.5 300`, a coverage
ratio of 0.5 against expected breadth and 300 aligned bases.
`sweep` reproduces the threshold sensitivity analysis.

## Virus-host links

`09_hostlink/crispr_link.slurm` runs MinCED on the 2,029 MAGs and
BLASTs the resulting spacers against the 7,163 vOTUs;
`09_hostlink/build_virus_host_links.py` merges those hits with
prophage integration calls into `virus_host_links.tsv`; and
`09_hostlink/make_itol_viruslink.py` writes the two iTOL
`DATASET_BINARY` files that mark linked genomes on the trees.
The current build gives 302 links over 177 MAGs and 287 vOTUs
(164 bacterial and 13 archaeal genomes linked).

## Not in this repository

Two steps ran interactively and have no wrapper script on disk.
The commands and versions are given here so they can be repeated;
their outputs are on Zenodo.

- **dRep v3.3.0** — MAG dereplication before CheckM filtering.
- **GTDB-Tk v2.8.0, release r232** — `classify_wf` for taxonomy and
  the bac120 and ar53 alignments behind every phylogenetic result.
  Only r232 is used; an earlier r226 assignment was superseded and
  is not deposited.

The **BioSample-level variance partition** in Figure 3D is carried in
`08_figures/figure3.R` as literal values. `05_community/varpart_all.R`
prints that partition to its SLURM log and writes no table, so the
figure cannot read it back; only the site level, from
`varpart_sites_both.tsv`, is recomputed on each run. Re-running
`varpart_all.R` reproduces the numbers.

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

The **two tree panels of Figure 4** are exported by hand from iTOL
(https://itol.embl.de) after uploading the datasets written by
`06_phylogeny/make_itol_bgc.py` and `09_hostlink/make_itol_viruslink.py`.
Upload them inner ring to outer: phylum strip, BGC class symbols,
virus-host link, BGC count bars — and check that the ring order is
the same on both trees before exporting.
`08_figures/make_figure4.py` takes the two SVG exports from there.

## Reproducing

1. Recreate environments from `env/*.yml`.
2. Fetch the derived data from Zenodo into the working directory.
3. Run `04_detect/build_all.py` to rebuild the matrices, or use
   the deposited ones.
4. Run the scripts in `05_community/` in any order; each is
   self-contained and reads the matrices and metadata.
5. Figures: `08_figures/figure1.R` (Figure 1) and
   `08_figures/figure_bgc.R` (Figure 2) write their files directly.
   `08_figures/figure3.R` (Figure 3) merges the distance-decay fits,
   the variance partition and the two layer-structure panels. It computes
   the pairwise distances on first run and caches them as
   `figure1_pairs.tsv.gz` and `figure1_fits.tsv` — named for the earlier
   layout in which these panels were Figure 1b–d — reusing the cache
   afterwards. It also needs the `bray_{GCF,vOTU,MAG}.rds` matrices from
   `05_community/nmds_three.R`, which must be run first, and reads the
   site-level partition from `varpart_sites_both.tsv`.
   Figure 4 is built in two steps — `08_figures/figure_phylosignal.R`
   draws panels C and D, then

       python3 08_figures/make_figure4.py BAC120.svg AR53.svg \
           legend_panel.svg figure_phylosignal.png Figure4.png

   composites them with the two iTOL tree exports and redraws the key
   at 7 pt, placing the two trees at the same magnification so their
   BGC-count rings are comparable on the page.
   `figure1.R` needs PROJ data; if `sf` reports a missing CRS, set
   `PROJ_DATA` and `GDAL_DATA` to the environment's `share/`
   directories.

Figures 1 and 3 as submitted were finished by hand. The scripts here
draw the figure and write the PNG; that output was then opened in
Inkscape for final layout adjustment and re-exported at 600 dpi as
`figure1ink.png` and `figure3ink.png`. So these scripts reproduce the
analysis and everything plotted — every value, fit and panel — but not
the exact placement of elements in the submitted files. Figures 2 and 4
are the scripts' output unedited.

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
