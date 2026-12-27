from pathlib import Path
import pandas as pd

RAW = Path("data/raw/cptac")
OUT = Path("data/processed")
OUT.mkdir(parents=True, exist_ok=True)

genes = [
    "TP53", "MDM2", "MDM4", "CDKN1A", "BAX",
    "BBC3", "GADD45A", "PMAIP1", "ATM", "CHEK2"
]

clinical = pd.read_csv(
    RAW / "clinical.tsv",
    sep="\t",
    skiprows=[1],
    index_col=0
)

mutations = pd.read_csv(
    RAW / "mutations.tsv",
    sep="\t",
    index_col=0
)

rna = pd.read_csv(
    RAW / "rnaseq.tsv",
    sep="\t",
    index_col=0
)

protein = pd.read_csv(
    RAW / "proteomics.tsv",
    sep="\t",
    index_col=0
)

shared = clinical.index.intersection(
    mutations.columns
).intersection(
    rna.columns
).intersection(
    protein.columns
)

data = clinical.loc[
    shared, ["Stage", "PAM50", "ER", "PR"]
].copy()

status = pd.to_numeric(mutations.loc["TP53", shared])

if status.isna().any() or not status.isin([0, 1]).all():
    raise ValueError("Unexpected TP53 mutation encoding")

data["TP53_mutation"] = status

for gene in genes:
    if gene in rna.index:
        data[f"RNA_{gene}"] = pd.to_numeric(
            rna.loc[gene, shared]
        )

    if gene in protein.index:
        data[f"PROT_{gene}"] = pd.to_numeric(
            protein.loc[gene, shared]
        )

data.index.name = "sample_id"

output = OUT / "cptac_tp53_panel.csv"
data.to_csv(output)

print("Integrated dataset:", data.shape)
print("\nTP53 mutation status:")
print(data["TP53_mutation"].value_counts())

print("\nClinical subtypes:")
print(data["PAM50"].value_counts(dropna=False))

print("\nMissing values per variable:")
print(data.isna().sum())

print("\nTP53 mutations by clinical subtype:")
print(pd.crosstab(
    data["PAM50"],
    data["TP53_mutation"]
))

print("\nSaved:", output)
