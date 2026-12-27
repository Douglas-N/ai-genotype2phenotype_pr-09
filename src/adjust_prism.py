import numpy as np
import pandas as pd

df = pd.read_csv(
    "data/processed/prism_nutlin3_panel.csv"
)

x = (
    df["TP53_mutation"]
    - df.groupby("lineage")["TP53_mutation"].transform("mean")
).to_numpy()

y = (
    df["auc"]
    - df.groupby("lineage")["auc"].transform("mean")
).to_numpy()

denominator = np.dot(x, x)
observed = np.dot(x, y) / denominator

groups = [
    np.flatnonzero(df["lineage"].to_numpy() == group)
    for group in df["lineage"].unique()
]

rng = np.random.default_rng(42)
exceedances = 0
n_permutations = 4999

for _ in range(n_permutations):
    xp = x.copy()

    for idx in groups:
        xp[idx] = rng.permutation(x[idx])

    coefficient = np.dot(xp, y) / denominator

    if abs(coefficient) >= abs(observed) - 1e-12:
        exceedances += 1

p = (exceedances + 1) / (n_permutations + 1)

result = pd.DataFrame([{
    "n": len(df),
    "adjusted_auc_difference": observed,
    "permutation_p": p
}])

result.to_csv(
    "results/prism_lineage_adjusted.csv",
    index=False
)

print(result.to_string(index=False))
