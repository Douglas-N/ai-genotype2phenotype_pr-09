from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.dummy import DummyRegressor
from sklearn.model_selection import (
    KFold, GroupKFold, cross_val_predict
)
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score
)

df = pd.read_csv(
    "data/processed/prism_nutlin3_panel.csv"
)

y = df["auc"].to_numpy()

rna = [c for c in df.columns if c.startswith("RNA_")]

# Statistical comparison
mutant = df.loc[df.TP53_mutation == 1, "auc"]
nonmutant = df.loc[df.TP53_mutation == 0, "auc"]

u, p = stats.mannwhitneyu(
    mutant, nonmutant,
    alternative="two-sided"
)

effect = 2 * u / (len(mutant) * len(nonmutant)) - 1

association = pd.DataFrame([{
    "n_mutation": len(mutant),
    "n_no_recorded_mutation": len(nonmutant),
    "median_auc_mutation": mutant.median(),
    "median_auc_no_mutation": nonmutant.median(),
    "rank_biserial": effect,
    "p_value": p
}])

association.to_csv(
    "results/prism_tp53_association.csv",
    index=False
)

print("\n--- TP53 ASSOCIATION ---")
print(association.to_string(index=False))

# Predictive models
models = [
    ("Baseline", [], DummyRegressor()),
    ("Lineage", ["lineage"], Ridge(alpha=1)),
    ("Lineage_genotype",
     ["lineage", "TP53_mutation"], Ridge(alpha=1)),
    ("Lineage_RNA",
     ["lineage", *rna], Ridge(alpha=1)),
    ("Multimodal_Ridge",
     ["lineage", "TP53_mutation", *rna], Ridge(alpha=1)),
    ("Multimodal_RandomForest",
     ["lineage", "TP53_mutation", *rna],
     RandomForestRegressor(
         n_estimators=200,
         max_depth=5,
         min_samples_leaf=5,
         random_state=42,
         n_jobs=-1
     ))
]

rows = []

for name, features, estimator in models:

    print(f"\nEvaluating {name}...", flush=True)

    if not features:
        X = np.zeros((len(df), 1))
        model = estimator

    else:
        X = df[features]
        numeric = [f for f in features if f != "lineage"]

        transforms = [
            ("lineage", OneHotEncoder(
                handle_unknown="ignore",
                sparse_output=False
            ), ["lineage"])
        ]

        if numeric:
            transforms.append(
                ("numeric", StandardScaler(), numeric)
            )

        model = Pipeline([
            ("preprocessing", ColumnTransformer(transforms)),
            ("model", estimator)
        ])

    evaluations = [
        (
            "Random_CV",
            KFold(5, shuffle=True, random_state=42),
            None
        ),
        (
            "Lineage_holdout",
            GroupKFold(5),
            df["lineage"]
        )
    ]

    for validation, cv, groups in evaluations:

        predictions = cross_val_predict(
            model, X, y,
            cv=cv,
            groups=groups
        )

        rows.append({
            "model": name,
            "validation": validation,
            "MAE": mean_absolute_error(y, predictions),
            "RMSE": np.sqrt(
                mean_squared_error(y, predictions)
            ),
            "R2": r2_score(y, predictions)
        })

results = pd.DataFrame(rows)

results.to_csv(
    "results/prism_model_performance.csv",
    index=False
)

print("\n--- MODEL PERFORMANCE ---")
print(results.round(4).to_string(index=False))

# Figure 1: genotype and drug response
fig, ax = plt.subplots(figsize=(7, 5))

ax.boxplot(
    [nonmutant, mutant],
    tick_labels=["No recorded mutation", "Mutation"],
    patch_artist=True
)

ax.set_ylabel("Nutlin-3 AUC")
ax.set_title("TP53 mutation status and drug response")

fig.tight_layout()
fig.savefig(
    "figures/prism_tp53_drug_response.png",
    dpi=250
)
plt.close(fig)

# Figure 2: model performance
comparison = results.pivot(
    index="model",
    columns="validation",
    values="RMSE"
)

ax = comparison.plot.bar(
    figsize=(10, 5),
    rot=25
)

ax.set_ylabel("Cross-validated RMSE")
ax.set_xlabel("")
plt.tight_layout()
plt.savefig(
    "figures/prism_model_comparison.png",
    dpi=250
)
plt.close()

print("\nPRISM analysis completed.")
