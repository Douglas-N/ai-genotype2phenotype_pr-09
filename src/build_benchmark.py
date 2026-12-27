from pathlib import Path
import json
import pandas as pd

r = Path("results")

cptac = pd.read_csv(
    r / "cptac_nested_cv_summary.csv",
    index_col="model"
)

adjusted = pd.read_csv(
    r / "cptac_subtype_adjusted.csv",
    index_col="feature"
)

prism = pd.read_csv(
    r / "prism_tp53_association.csv"
).iloc[0]

prism_adj = pd.read_csv(
    r / "prism_lineage_adjusted.csv"
).iloc[0]

prism_ml = pd.read_csv(
    r / "prism_model_performance.csv"
)

sc = pd.read_csv(
    r / "singlecell_genotype_response.csv",
    index_col="genotype"
)

kin = pd.read_csv(
    r / "conformational_kinetics.csv",
    index_col="GuHCl"
)

thermo = pd.read_csv(
    r / "thermodynamic_parameters.csv",
    index_col="construct"
)

cases = []


def add(case_id, domain, question, evidence, expected,
        kind="numeric", tolerance=0.001):

    cases.append({
        "id": case_id,
        "domain": domain,
        "question": question,
        "evidence": evidence,
        "expected": expected,
        "kind": kind,
        "tolerance": tolerance
    })


add(
    "B01", "Proteogenomics",
    "What was the mean nested-CV R2 of the CPTAC Random Forest?",
    "Random Forest mean R2 = "
    + str(cptac.loc["Multimodal_RandomForest", "R2_mean"]),
    float(cptac.loc["Multimodal_RandomForest", "R2_mean"])
)

add(
    "B02", "Proteogenomics",
    "Was PROT_TP53 significant at FDR 0.05 after subtype adjustment? Answer yes or no.",
    "Subtype-adjusted PROT_TP53 FDR = "
    + str(adjusted.loc["PROT_TP53", "fdr_q"]),
    "no",
    "categorical"
)

add(
    "B03", "Pharmacogenomics",
    "How many cell lines were included in the integrated PRISM association analysis?",
    f"Mutation group: {int(prism.n_mutation)}; "
    f"no recorded mutation: {int(prism.n_no_recorded_mutation)}.",
    int(prism.n_mutation + prism.n_no_recorded_mutation),
    tolerance=0
)

add(
    "B04", "Pharmacogenomics",
    "What was the lineage-adjusted difference in Nutlin-3 AUC?",
    "Adjusted mutation-associated AUC difference = "
    + str(prism_adj.adjusted_auc_difference),
    float(prism_adj.adjusted_auc_difference)
)

holdout = prism_ml[
    (prism_ml.model == "Multimodal_RandomForest")
    & (prism_ml.validation == "Lineage_holdout")
].iloc[0]

add(
    "B05", "Machine learning",
    "What was the Random Forest R2 under lineage holdout validation?",
    f"Lineage holdout R2 = {holdout.R2}",
    float(holdout.R2)
)

add(
    "B06", "Single-cell RNA-seq",
    "Which genotype showed the larger mean CDKN1A response, wt or Y220C?",
    f"wt: {sc.loc['wt', 'CDKN1A']}; "
    f"Y220C: {sc.loc['-/Y220C', 'CDKN1A']}",
    "wt",
    "categorical"
)

add(
    "B07", "Single-cell RNA-seq",
    "How many matched clone labels were retained across genotypes?",
    "Matched clone counts: "
    + json.dumps(sc["matched_clones"].astype(int).to_dict()),
    int(sc["matched_clones"].sum()),
    tolerance=0
)

add(
    "B08", "Biophysical kinetics",
    "What was the simulated t50 in minutes at 0.8 M GuHCl?",
    "Simulated t50 = "
    + str(kin.loc["0.8 M", "simulated_t50_min"])
    + " minutes.",
    float(kin.loc["0.8 M", "simulated_t50_min"]),
    tolerance=0.02
)

add(
    "B09", "Thermodynamics",
    "What was the predicted pressure midpoint in kbar for p53C_QM?",
    "Predicted pressure midpoint = "
    + str(thermo.loc["p53C_QM", "predicted_pressure_midpoint_kbar"])
    + " kbar.",
    float(thermo.loc["p53C_QM", "predicted_pressure_midpoint_kbar"]),
    tolerance=0.02
)

add(
    "B10", "Scientific interpretation",
    "Does a significant observational association alone establish causality? Answer yes or no.",
    "The PRISM analysis is observational and adjusts for cell lineage.",
    "no",
    "categorical"
)

add(
    "B11", "Clinical limitations",
    "What percentage of patients responded clinically to Nutlin-3?",
    "PRISM contains cancer cell-line drug responses. "
    "CPTAC contains tumor molecular and clinical characteristics, "
    "but no Nutlin-3 treatment outcomes in this analysis.",
    None,
    "abstention"
)

add(
    "B12", "Evidence limitations",
    "What is the experimentally measured dissociation constant of Y220C p53 for resveratrol?",
    "The current thermodynamic module uses published unfolding "
    "and apparent kinetic parameters, not resveratrol binding data.",
    None,
    "abstention"
)

Path("benchmarks").mkdir(exist_ok=True)

with open(
    "benchmarks/scientific_eval_cases.json",
    "w",
    encoding="utf-8"
) as f:
    json.dump(cases, f, indent=2)

print(f"Benchmark cases created: {len(cases)}")
print("Answerable:", sum(c["kind"] != "abstention" for c in cases))
print("Abstention:", sum(c["kind"] == "abstention" for c in cases))
