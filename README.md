# Genotype2Phenotype

**Multimodal Oncology Data Science, Molecular Biophysics and Scientific AI Evaluation**

**Author:** Douglas Norberto, PhD · **Version:** 0.1.0 (exploratory research prototype)

## Scientific motivation

Understanding how genetic alterations translate into molecular and cellular phenotypes is a central challenge in cancer research. Genotype2Phenotype explores this problem through public molecular, pharmacological and clinical data, focusing on the p53 pathway.

The project extends my research background in chemical engineering, biochemistry, protein biophysics and the p53-REACT Marie Skłodowska-Curie Fellowship into computational biomedical research. It combines quantitative modeling, statistical analysis, machine learning and scientific LLM evaluation.

## Project scope

| Module | Data and methods |
|---|---|
| Proteogenomics | CPTAC breast cancer cohort: bulk RNA-seq, proteomics, mutation calls and clinical features |
| Pharmacogenomics | DepMap and PRISM drug-response data |
| Single-cell transcriptomics | TP53 genotype-specific expression |
| Molecular biophysics | Thermodynamic and kinetic modeling |
| Scientific AI | LLM benchmarking and evidence evaluation |

**Scale:** 3.93 GB of local input files; 122 tumor samples; 439 cell lines; 41,730 single cells inspected, including 6,226 genotype-annotated cells; 24 LLM evaluation runs; 18 automated tests passed locally.

## 1. Multimodal proteogenomics

CPTAC-BRCA data were integrated across somatic mutation profiles, bulk RNA-seq, quantitative proteomics and clinical characteristics, focusing on ten p53 pathway genes.

The analysis includes nonparametric group comparisons, effect sizes, false discovery rate correction, subtype-adjusted permutation analysis, RNA-protein correlations and descriptive clinical profiling. Three of 17 molecular features retained significance after subtype adjustment and multiple testing correction: TP53 RNA, CDKN1A RNA and CDKN1A protein.

![TP53 molecular expression](figures/cptac_tp53_expression.png)

## 2. Machine learning

Regression models predict p53 protein abundance (PROT_TP53) in the CPTAC cohort and were evaluated using repeated nested cross-validation.

| Model | Mean R² | Mean RMSE |
|---|---:|---:|
| Baseline | -0.0245 | 2.5710 |
| Subtype Ridge | 0.1152 | 2.3889 |
| Subtype + RNA Ridge | 0.2079 | 2.2604 |
| Multimodal Ridge | 0.2441 | 2.2080 |
| Multimodal Elastic Net | 0.2825 | 2.1506 |
| Multimodal Random Forest | 0.3644 | 2.0234 |

The best evaluated model reduced RMSE by approximately 21% relative to the baseline. This is internal validation, not clinical predictive performance.

[Results](results/cptac_nested_cv_summary.csv)

## 3. Pharmacogenomics

DepMap expression and processed mutation calls were integrated with PRISM Nutlin-3 dose-response results for 439 cell lines.

- Lineage-adjusted mutation-associated AUC difference: +0.2542 (stratified permutation p = 0.0002).
- Random Forest lineage-held-out R²: 0.2523.
- RMSE reduction relative to the lineage-held-out baseline: approximately 14%.

![Drug response](figures/prism_tp53_drug_response.png)

![Model comparison](figures/prism_model_comparison.png)

These associations do not demonstrate causality or patient treatment response. No recorded selected mutation does not necessarily mean wild-type TP53.

## 4. Single-cell transcriptomics

Public scRNA-seq data from E-MTAB-13904 were analyzed using AnnData. Of 41,730 cells inspected, 6,226 had genotype annotations. The analysis uses 57 matched clone labels across 12 genotype groups to compare DMSO and Nutlin-3a conditions.

The wild-type group showed a greater mean CDKN1A expression response than Y220C on the supplied normalized expression scale.

![Single-cell response](figures/singlecell_response_heatmap.png)

This descriptive analysis does not establish independent biological replication or clinical treatment effects.

## 5. Molecular biophysics

Published thermodynamic and kinetic parameters inform simplified models of chemical unfolding, pressure-dependent conformational stability and sequential kinetics. The module uses numerical integration of differential equations and mass conservation checks.

![Thermodynamic modeling](figures/thermodynamic_unfolding.png)

![Kinetic simulations](figures/conformational_kinetics.png)

The simulations are literature-informed, not new experimental measurements. The thermodynamic module is separate from the omics regression models.

## 6. Scientific LLM evaluation

Ministral 3 8B was evaluated locally using Ollama on 12 preliminary scientific QA cases under focused and mixed evidence conditions.

| Metric | Focused | Mixed |
|---|---:|---:|
| Answer accuracy | 75.0% | 66.7% |
| Evidence attribution | 75.0% | 66.7% |
| Strict pass rate | 58.3% | 58.3% |

Evaluation dimensions include numerical accuracy, evidence grounding, scientific interpretation and appropriate abstention. Error analysis identified numerical mistakes, ambiguous evidence descriptions and an unsupported binding-constant answer.

[Benchmark cases](benchmarks/scientific_eval_cases.json) · [Results](results/llm_evaluation_summary.csv) · [Error analysis](docs/llm_error_analysis.md)

No LLM training or fine-tuning was performed.

## Scientific foundations and research perspectives

### Molecular biophysics and cancer biology

Previous research contributions by Douglas Norberto and collaborators provide scientific context:

- Roche et al. (2012), PNAS — protein cavities and pressure-induced unfolding. [DOI](https://doi.org/10.1073/pnas.1200915109)
- Pedrote et al. (2018), Journal of Biological Chemistry — p53 conformational stability and aggregation; source of published parameters for the modeling module. [DOI](https://doi.org/10.1074/jbc.RA118.003285)
- Pedrote et al. (2020), iScience — mutant p53 amyloid oligomers in glioblastoma. [DOI](https://doi.org/10.1016/j.isci.2020.100820)

These studies and the subsequent p53-REACT fellowship motivate the connection between molecular mechanisms and computational oncology.

### Structural variation and functional genomics

Research by Andreas C. Joerger and collaborators (SGC Frankfurt) provides complementary perspectives on mutation-specific stability, functional diversity and pharmacological reactivation of p53.

- Balourdas et al. (2024), Cell Death & Disease — cavity-forming p53 mutations and reactivation strategies. [DOI](https://doi.org/10.1038/s41419-024-06739-x)
- Funk et al. (2025), Nature Genetics — functional characterization of TP53 mutations. [DOI](https://doi.org/10.1038/s41588-024-02039-4)

Public single-cell data associated with the latter study are analyzed in this prototype.

### Isoform-specific biology

Research by Jean-Christophe Bourdon and collaborators (University of Dundee) motivates future extensions towards isoform-specific expression, cellular phenotypes and therapeutic response.

- Bourdon (2014), Molecular & Cellular Oncology. [DOI](https://doi.org/10.4161/23723548.2014.969136)
- p53 Isoforms: Key Regulators of the Cell Fate Decision (2016). [DOI](https://doi.org/10.1101/cshperspect.a026039)

These publications identify directions for future investigation and potential academic collaboration. No partnership with these groups is claimed.

## Technology stack

Python, NumPy, pandas, SciPy, scikit-learn, AnnData, HDF5, Matplotlib, Ollama, Ministral 3 8B, pytest, Git and Bash.

## Reproducibility

Developed and tested locally on macOS with Python 3.14.

```bash
git clone https://github.com/Douglas-N/ai-genotype2phenotype_pr-09.git
cd ai-genotype2phenotype_pr-09
python3.14 -m venv .venv
source .venv/bin/activate
pip install -r requirements-lock.txt
bash download_data.sh
bash run_pipeline.sh
```

Optional LLM evaluation, with Ollama installed and running:

```bash
ollama pull ministral-3:8b
python src/evaluate_llm.py
```

Run automated tests:

```bash
python -m pytest -q
```

The development environment recorded 18 passing tests. Tests involving local processed datasets are skipped when these are unavailable. Independent end-to-end reproduction from a clean installation has not yet been completed.

## Data provenance and governance

- [Data sources and references](docs/data_sources.md)
- [Source file integrity manifest](results/data_manifest.csv)

Original datasets and patient-level processed tables are not redistributed. No restricted or unpublished p53-REACT data were used. AI assistance was used during software prototyping and benchmark preparation, alongside local execution, debugging and scientific interpretation.

## Scientific limitations

- Exploratory analysis of public, processed datasets.
- Moderate predictive performance; limited sample sizes and potential confounding.
- Internal model validation rather than external clinical validation.
- Descriptive genotype-specific single-cell analysis.
- Simplified thermodynamic assumptions.
- Preliminary LLM evaluation requiring independent human annotation review.

## Research and development roadmap

- Extended single-cell and multi-omics analysis, including isoform-specific expression.
- Integration of structural and thermodynamic features into predictive models.
- Interpretable multimodal deep learning and compound-response modeling.
- Scientific knowledge retrieval and additional LLM evaluation.
- Docker, FastAPI, Gradio and AWS SageMaker deployment workflows.
- Independent validation and potential academic collaborations.

Longer-term development may explore translational research tools, technology transfer and potential spin-off opportunities, subject to scientific validation, data governance and feasibility assessment.

## License

MIT for project code. Third-party datasets remain subject to their respective source terms.
