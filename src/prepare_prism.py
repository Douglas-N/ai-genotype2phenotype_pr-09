from pathlib import Path
import pandas as pd

base = Path("data/raw")

genes = [
    "TP53", "MDM2", "MDM4", "CDKN1A",
    "BAX", "BBC3", "GADD45A", "PMAIP1",
    "ATM", "CHEK2"
]

# Gene expression
path = base / "depmap/expression.csv"
header = pd.read_csv(path, nrows=0)

selected = [
    c for c in header.columns
    if c.split(" ")[0] in genes
]

rna = pd.read_csv(
    path,
    usecols=["Unnamed: 0", *selected],
    index_col="Unnamed: 0"
)

rna.columns = [
    "RNA_" + c.split(" ")[0]
    for c in rna.columns
]

# Somatic mutations
mutations = pd.read_csv(
    base / "depmap/mutations.csv",
    sep="\t",
    usecols=[
        "DepMap_ID",
        "Hugo_Symbol",
        "Variant_Classification"
    ],
    low_memory=False
)

profiled = set(mutations["DepMap_ID"].dropna())

functional_classes = [
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Splice_Site",
    "Translation_Start_Site",
    "Nonstop_Mutation"
]

tp53 = mutations[
    mutations["Hugo_Symbol"] == "TP53"
]

print("\nTP53 variant classifications:")
print(tp53["Variant_Classification"].value_counts())

mutant_ids = set(
    tp53.loc[
        tp53["Variant_Classification"].isin(
            functional_classes
        ),
        "DepMap_ID"
    ]
)

# Cell line metadata
metadata = pd.read_csv(
    base / "depmap/sample_info.csv",
    index_col="DepMap_ID"
)

# Drug response
prism = pd.read_csv(
    base / "prism/dose_response.csv",
    usecols=[
        "name", "broad_id", "screen_id",
        "depmap_id", "auc", "passed_str_profiling"
    ],
    low_memory=False
)

drug = prism[
    (prism["name"].str.lower() == "nutlin-3")
    & (prism["screen_id"] == "HTS002")
].dropna(subset=["auc", "depmap_id"]).copy()

print("\nNutlin-3 response records:", len(drug))
print("STR profiling status:")
print(drug["passed_str_profiling"].value_counts(
    dropna=False
))

if drug["depmap_id"].duplicated().any():
    raise ValueError("Duplicate drug response records")

drug = drug.set_index("depmap_id")

# Integration
data = drug[["auc", "passed_str_profiling"]].join(
    metadata[["lineage"]],
    how="inner"
).join(
    rna,
    how="inner"
)

data = data.loc[
    data.index.isin(profiled)
].copy()

data["TP53_mutation"] = (
    data.index.isin(mutant_ids).astype(int)
)

data.index.name = "depmap_id"

output = Path("data/processed/prism_nutlin3_panel.csv")
data.to_csv(output)

print("\nIntegrated dataset:", data.shape)

print("\nTP53 mutation status:")
print(data["TP53_mutation"].value_counts())

print("\nCancer lineages:")
print(data["lineage"].value_counts())

print("\nMissing values:")
print(data.isna().sum())

print("\nAUC descriptive statistics:")
print(data["auc"].describe())

print("\nSaved:", output)
