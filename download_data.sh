#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")"

mkdir -p data/raw/{cptac,depmap,prism,singlecell}

download() {
    local url="$1"
    local target="$2"

    if [ -f "$target" ]; then
        echo "Already available: $target"
        return
    fi

    curl -fL --retry 3 "$url" -o "$target.part"
    mv "$target.part" "$target"
}

BASE="https://www.linkedomics.org/data_download/CPTAC-BRCA"

download "$BASE/HS_CPTAC_BRCA_2018_CLI.tsi" \
    data/raw/cptac/clinical.tsv

download "$BASE/HS_CPTAC_BRCA_2018_MUT_GENE.cbt" \
    data/raw/cptac/mutations.tsv

download "$BASE/HS_CPTAC_BRCA_2018_RNA_GENE.cct" \
    data/raw/cptac/rnaseq.tsv

download "$BASE/HS_CPTAC_BRCA_2018_Proteome_Ratio_Norm_gene_Median.cct" \
    data/raw/cptac/proteomics.tsv

FIGSHARE="https://ndownloader.figshare.com/files"

download "$FIGSHARE/22897976" \
    data/raw/depmap/expression.csv

download "$FIGSHARE/22629110" \
    data/raw/depmap/mutations.csv

download "$FIGSHARE/22629137" \
    data/raw/depmap/sample_info.csv

download "$FIGSHARE/20237739" \
    data/raw/prism/dose_response.csv

download "$FIGSHARE/20238123" \
    data/raw/prism/README.txt

download "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/904/E-MTAB-13904/Files/splintr.h5ad" \
    data/raw/singlecell/splintr.h5ad

echo "All input files available."
