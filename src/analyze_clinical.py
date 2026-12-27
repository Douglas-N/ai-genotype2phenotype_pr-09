from pathlib import Path
import pandas as pd

df = pd.read_csv(
    "data/processed/cptac_tp53_panel.csv"
)

rows = []

for variable in ["Stage", "ER", "PR", "PAM50"]:

    groups = df[variable].astype("string").fillna("Missing")

    for group, subset in df.groupby(groups):

        n = len(subset)
        mutated = int(subset["TP53_mutation"].sum())

        rows.append({
            "variable": variable,
            "group": group,
            "n_samples": n,
            "n_recorded_mutation": mutated,
            "n_no_recorded_mutation": n - mutated,
            "mutation_frequency_pct": 100 * mutated / n
        })

results = pd.DataFrame(rows)

Path("results").mkdir(exist_ok=True)

results.to_csv(
    "results/cptac_clinical_associations.csv",
    index=False
)

print("\n--- CLINICAL CHARACTERISTICS ---")
print(results.round(2).to_string(index=False))

print("\nClinical analysis completed.")
