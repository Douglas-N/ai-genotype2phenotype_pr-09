from pathlib import Path
import hashlib
import pandas as pd

sources = {
    "CPTAC-BRCA": "data/raw/cptac",
    "DepMap 20Q2": "data/raw/depmap",
    "PRISM Repurposing": "data/raw/prism",
    "E-MTAB-13904": "data/raw/singlecell"
}

rows = []

for dataset, directory in sources.items():

    for path in sorted(Path(directory).glob("*")):

        if not path.is_file():
            continue

        print(f"Registering: {path}")

        digest = hashlib.sha256()

        with path.open("rb") as f:
            for chunk in iter(
                lambda: f.read(1024 * 1024), b""
            ):
                digest.update(chunk)

        rows.append({
            "dataset": dataset,
            "file": str(path),
            "size_bytes": path.stat().st_size,
            "sha256": digest.hexdigest()
        })

manifest = pd.DataFrame(rows)

manifest.to_csv(
    "results/data_manifest.csv",
    index=False
)

print("\n--- DATA MANIFEST ---")
print(manifest[
    ["dataset", "file", "size_bytes"]
].to_string(index=False))

print(
    f"\nTotal data volume: "
    f"{manifest['size_bytes'].sum() / 1e9:.2f} GB"
)
