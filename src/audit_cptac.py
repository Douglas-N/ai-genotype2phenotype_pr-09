from pathlib import Path
import pandas as pd

base = Path("data/raw/cptac")

datasets = {
    "clinical": pd.read_csv(
        base / "clinical.tsv",
        sep="\t",
        skiprows=[1],
        index_col=0
    ),
    "mutations": pd.read_csv(
        base / "mutations.tsv",
        sep="\t",
        index_col=0
    ),
    "rnaseq": pd.read_csv(
        base / "rnaseq.tsv",
        sep="\t",
        index_col=0
    ),
    "proteomics": pd.read_csv(
        base / "proteomics.tsv",
        sep="\t",
        index_col=0
    ),
}

for name, df in datasets.items():
    print(f"\n--- {name.upper()} ---")
    print("Shape:", df.shape)
    print("First index labels:", df.index[:5].tolist())
    print("First columns:", df.columns[:5].tolist())
    print("Duplicate index labels:", df.index.duplicated().sum())
    print("Duplicate columns:", df.columns.duplicated().sum())
    print("Missing values:", df.isna().sum().sum())

    if name != "clinical":
        matches = df.index[
            df.index.astype(str).str.contains(
                r"\bTP53\b|\b7157\b",
                regex=True,
                case=False
            )
        ]
        print("TP53 matches:", matches.tolist())

shared = datasets["clinical"].index

for name in ["mutations", "rnaseq", "proteomics"]:
    shared = shared.intersection(datasets[name].columns)

print("\n--- DATA INTEGRATION ---")
print("Shared sample IDs:", len(shared))
print("Example shared IDs:", shared[:5].tolist())
