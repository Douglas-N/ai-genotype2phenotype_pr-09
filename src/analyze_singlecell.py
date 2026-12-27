import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

df = pd.read_csv(
    "data/processed/singlecell_tp53_panel.csv"
)

genes = [
    "TP53", "MDM2", "MDM4", "CDKN1A",
    "BAX", "BBC3", "GADD45A", "PMAIP1",
    "ATM", "CHEK2"
]

genes = [g for g in genes if g in df.columns]

df = df.dropna(
    subset=["genotype", "clone", "treatment"]
)

# Aggregate cells by clone and treatment
keys = ["genotype", "clone", "treatment"]

means = df.groupby(keys)[genes].mean()
counts = df.groupby(keys).size()

clone_data = means.join(
    counts.rename("n_cells")
).reset_index()

# At least three cells per clone and condition
clone_data = clone_data[
    clone_data["n_cells"] >= 3
]

# Match clone labels within genotype
wide = clone_data.pivot(
    index=["genotype", "clone"],
    columns="treatment",
    values=genes
)

paired = wide["TP53"].dropna().index

differences = pd.DataFrame(
    index=paired
)

for gene in genes:
    differences[gene] = (
        wide.loc[paired, (gene, "Nutlin-3a")]
        - wide.loc[paired, (gene, "DMSO")]
    )

summary = differences.groupby(
    level="genotype"
).mean()

clone_counts = differences.groupby(
    level="genotype"
).size()

summary.insert(
    0, "matched_clones", clone_counts
)

summary.to_csv(
    "results/singlecell_genotype_response.csv"
)

print("\n--- MATCHED CLONE ANALYSIS ---")
print(summary.round(4).to_string())

# Heatmap
values = summary[genes]

limit = max(
    np.abs(values.to_numpy()).max(),
    0.01
)

fig, ax = plt.subplots(figsize=(11, 7))

im = ax.imshow(
    values.to_numpy(),
    cmap="RdBu_r",
    vmin=-limit,
    vmax=limit,
    aspect="auto"
)

ax.set_xticks(
    range(len(genes)),
    labels=genes,
    rotation=45,
    ha="right"
)

ax.set_yticks(
    range(len(values)),
    labels=values.index
)

ax.set_title(
    "TP53 genotype-specific transcriptional response"
)

fig.colorbar(
    im, ax=ax,
    label="Mean clone-level difference: Nutlin-3a minus DMSO"
)

fig.tight_layout()
fig.savefig(
    "figures/singlecell_response_heatmap.png",
    dpi=250
)
plt.close(fig)

# Selected p53 pathway markers
markers = ["CDKN1A", "MDM2"]

ax = summary[markers].plot.bar(
    figsize=(10, 5),
    rot=45
)

ax.axhline(0, color="black", linewidth=0.8)
ax.set_ylabel("Mean clone-level expression difference")
ax.set_xlabel("TP53 genotype")
ax.set_title("Transcriptional response to Nutlin-3a")

plt.tight_layout()
plt.savefig(
    "figures/singlecell_pathway_markers.png",
    dpi=250
)
plt.close()

print("\nMatched clone labels:", len(differences))
print("Single-cell analysis completed.")
