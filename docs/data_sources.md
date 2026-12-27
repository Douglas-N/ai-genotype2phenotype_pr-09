# Data Sources and Scientific References

## 1. CPTAC-BRCA

Source: LinkedOmics, CPTAC breast cancer prospective cohort.

https://www.linkedomics.org/data_download/CPTAC-BRCA/

Modalities:
- Bulk RNA-seq
- Quantitative proteomics
- Processed somatic mutation data
- Clinical and tumor characteristics

Integrated cohort: 122 tumor samples.

## 2. DepMap 20Q2

Source: Broad Institute Cancer Dependency Map.

https://figshare.com/articles/dataset/DepMap_20Q2_Public/12280541/4

Input files:
- CCLE_expression.csv
- CCLE_mutations.csv
- sample_info.csv

Processed expression and mutation calls were used.
Raw sequencing reads were not analyzed.

## 3. PRISM Repurposing

Source: Broad Institute PRISM drug screening dataset.

https://figshare.com/articles/dataset/PRISM_Repurposing/9393293/4

Input: secondary-screen dose-response curve parameters.

The Nutlin-3 analysis integrates 439 cell lines
with DepMap molecular data.

## 4. Single-cell RNA-seq

BioStudies accession: E-MTAB-13904.

https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13904

Funk et al. (2025), Nature Genetics.

https://doi.org/10.1038/s41588-024-02039-4

Input: splintr.h5ad.

The source dataset contains 41,730 cells.
The genotype-specific analysis uses 6,226 annotated cells.

## 5. Molecular biophysics

Published thermodynamic and kinetic parameters:

Pedrote et al. (2018), Journal of Biological Chemistry.

https://doi.org/10.1074/jbc.RA118.003285

The module implements simplified thermodynamic
and kinetic simulations informed by published
experimental parameters.

## 6. Scientific background

The project builds on the author's previous research
in protein biophysics, p53 biology and the p53-REACT
Marie Sklodowska-Curie Fellowship.

No unpublished or restricted p53-REACT data
are included in this repository.

## 7. Data governance

Input datasets remain subject to their respective
source terms and licensing conditions.

The repository does not redistribute the original
datasets or patient-level processed tables.

The MIT license applies to the project's code,
not to third-party datasets.

Input file sizes and SHA-256 fingerprints are recorded
in results/data_manifest.csv.

Total local input volume: approximately 3.93 GB.
