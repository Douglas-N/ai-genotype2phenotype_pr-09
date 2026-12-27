from pathlib import Path
import pandas as pd

base = Path("data/raw")

files = {
    "expression": base / "depmap/expression.csv",
    "mutations": base / "depmap/mutations.csv",
    "sample_info": base / "depmap/sample_info.csv",
    "prism": base / "prism/dose_response.csv"
}

for name, path in files.items():
    header = pd.read_csv(path, nrows=0, sep="\t" if name == "mutations" else ",")

    print(f"\n--- {name.upper()} ---")
    print("Number of columns:", len(header.columns))
    print("First columns:", header.columns[:25].tolist())

    if name == "expression":
        genes = [
            "TP53", "MDM2", "MDM4", "CDKN1A",
            "BAX", "BBC3", "GADD45A", "PMAIP1",
            "ATM", "CHEK2"
        ]

        selected = [
            c for c in header.columns
            if c.split(" ")[0] in genes
        ]

        print("Selected gene columns:", selected)

print("\n--- PRISM: MDM2-RELATED COMPOUNDS ---")

header = pd.read_csv(files["prism"], nrows=0)

wanted = [
    "name", "moa", "target", "broad_id",
    "screen_id", "depmap_id", "auc"
]

available = [c for c in wanted if c in header.columns]

prism = pd.read_csv(
    files["prism"],
    usecols=available,
    low_memory=False
)

pattern = (
    r"MDM2|nutlin|idasanutlin|RG7112|"
    r"MI-773|SAR405838|AMG.?232|MK-8242"
)

mask = pd.Series(False, index=prism.index)

for col in ["name", "moa", "target"]:
    if col in prism.columns:
        mask |= prism[col].astype(str).str.contains(
            pattern, case=False, regex=True
        )

selected = prism.loc[mask].copy()

if selected.empty:
    print("No matching compounds found.")

else:
    selected = selected.dropna(subset=["auc"])

    summary = selected.groupby(
        ["name", "broad_id", "screen_id"],
        dropna=False
    ).agg(
        cell_lines=("depmap_id", "nunique"),
        median_auc=("auc", "median")
    )

    print(summary.round(4).to_string())

print("\nAudit completed.")
