from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path("results")
FIGURES = Path("figures")

RESULTS.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)

df = pd.read_csv(
    "data/processed/cptac_tp53_panel.csv"
)

features = [
    c for c in df.columns
    if c.startswith(("RNA_", "PROT_"))
]

rows = []

for feature in features:
    mutant = df.loc[
        df.TP53_mutation == 1, feature
    ].dropna()

    nonmutant = df.loc[
        df.TP53_mutation == 0, feature
    ].dropna()

    u, p = stats.mannwhitneyu(
        mutant, nonmutant,
        alternative="two-sided"
    )

    effect = (
        2 * u / (len(mutant) * len(nonmutant)) - 1
    )

    rows.append({
        "feature": feature,
        "n_mutation": len(mutant),
        "n_no_mutation": len(nonmutant),
        "median_mutation": mutant.median(),
        "median_no_mutation": nonmutant.median(),
        "rank_biserial": effect,
        "p_value": p
    })

results = pd.DataFrame(rows)

results["fdr_q"] = stats.false_discovery_control(
    results["p_value"],
    method="bh"
)

results = results.sort_values("fdr_q")

results.to_csv(
    RESULTS / "cptac_group_comparisons.csv",
    index=False
)

print("\n--- GROUP COMPARISONS ---")
print(results.round(4).to_string(index=False))

print("\n--- RNA-PROTEIN CORRELATIONS ---")

correlations = []

for rna in [c for c in features if c.startswith("RNA_")]:
    gene = rna[4:]
    protein = f"PROT_{gene}"

    if protein not in df.columns:
        continue

    pair = df[[rna, protein]].dropna()

    rho, p = stats.spearmanr(
        pair[rna], pair[protein]
    )

    correlations.append({
        "gene": gene,
        "n": len(pair),
        "spearman_rho": rho,
        "p_value": p
    })

corr = pd.DataFrame(correlations)
corr["fdr_q"] = stats.false_discovery_control(
    corr["p_value"], method="bh"
)

corr.to_csv(
    RESULTS / "cptac_rna_protein_correlations.csv",
    index=False
)

print(corr.round(4).to_string(index=False))

# Figure 1: TP53 expression and protein abundance
fig, axes = plt.subplots(1, 2, figsize=(10, 5))

for ax, feature, ylabel in zip(
    axes,
    ["RNA_TP53", "PROT_TP53"],
    ["Relative RNA expression", "Relative protein abundance"]
):
    groups = [
        df.loc[df.TP53_mutation == s, feature].dropna()
        for s in [0, 1]
    ]

    box = ax.boxplot(
        groups,
        tick_labels=["No mutation", "Mutation"],
        patch_artist=True
    )

    for patch, color in zip(
        box["boxes"], ["#86B6D8", "#D98C78"]
    ):
        patch.set_facecolor(color)

    ax.set_title(feature)
    ax.set_ylabel(ylabel)

fig.tight_layout()
fig.savefig(
    FIGURES / "cptac_tp53_expression.png",
    dpi=250
)
plt.close(fig)

# Figure 2: RNA-protein relationship
fig, ax = plt.subplots(figsize=(7, 5))

for status, color, label in [
    (0, "#367FA9", "No recorded mutation"),
    (1, "#C45B42", "Mutation recorded")
]:
    subset = df[df.TP53_mutation == status]

    ax.scatter(
        subset["RNA_TP53"],
        subset["PROT_TP53"],
        alpha=0.75,
        color=color,
        label=label
    )

ax.set_xlabel("Relative TP53 RNA expression")
ax.set_ylabel("Relative TP53 protein abundance")
ax.legend()
fig.tight_layout()
fig.savefig(
    FIGURES / "cptac_tp53_rna_protein.png",
    dpi=250
)
plt.close(fig)

# Figure 3: mutation frequency by molecular subtype
subtypes = pd.crosstab(
    df["PAM50"],
    df["TP53_mutation"]
)

subtypes.columns = [
    "No_recorded_mutation", "Mutation"
]

subtypes.to_csv(
    RESULTS / "cptac_mutation_by_subtype.csv"
)

frequency = (
    subtypes["Mutation"] / subtypes.sum(axis=1)
)

fig, ax = plt.subplots(figsize=(8, 5))
frequency.plot.bar(
    ax=ax,
    color="#367FA9",
    rot=0
)

ax.set_ylabel("Mutation frequency")
ax.set_xlabel("PAM50 molecular subtype")
ax.set_ylim(0, 1)
fig.tight_layout()
fig.savefig(
    FIGURES / "cptac_tp53_subtypes.png",
    dpi=250
)
plt.close(fig)

print("\nAnalysis completed.")
print("Results saved in results/")
print("Figures saved in figures/")
