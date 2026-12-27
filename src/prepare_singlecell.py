from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

adata = ad.read_h5ad(
    "data/raw/singlecell/splintr.h5ad",
    backed="r"
)

genes = [
    "TP53", "MDM2", "MDM4", "CDKN1A",
    "BAX", "BBC3", "GADD45A", "PMAIP1",
    "ATM", "CHEK2"
]

selected = sorted([
    (adata.var_names.get_loc(gene + "_hg38"), gene)
    for gene in genes
    if gene + "_hg38" in adata.var_names
])

indices = [item[0] for item in selected]
names = [item[1] for item in selected]

layer = adata.layers["norm10k"]

print("\n--- DATA QUALITY ---")
print("Unique cell IDs:", adata.obs_names.is_unique)
print("Unique feature IDs:", adata.var_names.is_unique)
print("Selected genes:", names)

totals = np.asarray(
    layer[:5, :].sum(axis=1)
).ravel()

print("First five normalized row sums:", totals)

matrix = layer[:, indices]

if sparse.issparse(matrix):
    matrix = matrix.toarray()

expression = pd.DataFrame(
    np.asarray(matrix),
    index=adata.obs_names,
    columns=names
)

metadata = adata.obs[
    [
        "sample", "species", "genotype",
        "clone", "n_genes_by_counts",
        "total_counts", "pct_counts_mt"
    ]
].copy()

data = metadata.join(expression)

print("\n--- SPECIES ---")
print(data["species"].value_counts(dropna=False))

print("\nCells without genotype annotation:")
print(data["genotype"].isna().sum())

data = data[
    data["genotype"].notna()
].copy()

data["treatment"] = data["sample"].astype(str).map({
    "SPLINTR_Spock_DMSO": "DMSO",
    "SPLINTR_Spock_N3A": "Nutlin-3a"
})

print("\n--- GENOTYPE AND TREATMENT ---")
print(pd.crosstab(
    data["genotype"],
    data["treatment"]
))

print("\n--- CLONE COUNTS ---")
print(
    data.groupby(
        ["genotype", "treatment"],
        observed=True
    )["clone"].nunique().to_string()
)

print("\n--- EXPRESSION RANGE ---")
print(data[names].describe().round(4))

output = Path(
    "data/processed/singlecell_tp53_panel.csv"
)

data.to_csv(output)

print("\nAnnotated cells:", len(data))
print("Saved:", output)

adata.file.close()
