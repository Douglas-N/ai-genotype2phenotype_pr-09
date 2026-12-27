import numpy as np
import pandas as pd
from scipy import stats

df = pd.read_csv(
    "data/processed/cptac_tp53_panel.csv"
)

rng = np.random.default_rng(42)
n_permutations = 4999

features = [
    c for c in df.columns
    if c.startswith(("RNA_", "PROT_"))
]

rows = []

for feature in features:
    d = df[
        [feature, "TP53_mutation", "PAM50"]
    ].dropna().copy()

    x = (
        d["TP53_mutation"]
        - d.groupby("PAM50")["TP53_mutation"].transform("mean")
    ).to_numpy(dtype=float)

    y = (
        d[feature]
        - d.groupby("PAM50")[feature].transform("mean")
    ).to_numpy(dtype=float)

    denominator = np.dot(x, x)

    if denominator == 0:
        continue

    observed = np.dot(x, y) / denominator

    groups = [
        np.flatnonzero(d["PAM50"].to_numpy() == subtype)
        for subtype in d["PAM50"].unique()
    ]

    exceedances = 0

    for _ in range(n_permutations):
        xp = x.copy()

        for idx in groups:
            xp[idx] = rng.permutation(x[idx])

        permuted = np.dot(xp, y) / denominator

        if abs(permuted) >= abs(observed) - 1e-12:
            exceedances += 1

    p = (exceedances + 1) / (n_permutations + 1)

    rows.append({
        "feature": feature,
        "n": len(d),
        "adjusted_difference": observed,
        "permutation_p": p
    })

results = pd.DataFrame(rows)

results["fdr_q"] = stats.false_discovery_control(
    results["permutation_p"],
    method="bh"
)

results = results.sort_values("fdr_q")

results.to_csv(
    "results/cptac_subtype_adjusted.csv",
    index=False
)

print("\n--- SUBTYPE-ADJUSTED ANALYSIS ---")
print(results.round(5).to_string(index=False))

print("\nSignificant features (FDR < 0.05):")
print((results["fdr_q"] < 0.05).sum())
