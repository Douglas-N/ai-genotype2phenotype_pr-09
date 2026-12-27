# Scientific LLM Evaluation - Error Analysis

## Experimental design

Ministral 3 8B was evaluated locally using Ollama
on 12 preliminary scientific QA cases under two
evidence conditions: focused and mixed context.

The benchmark includes numerical reasoning,
scientific interpretation and abstention cases.

## Findings

| Case | Observation |
|---|---|
| B03 | Failure to aggregate two reported sample counts. |
| B04 | Evidence wording omits the explicit lineage-adjustment context, revealing a benchmark-design limitation. |
| B07 | Counting and arithmetic errors in clone-level aggregation. |
| B10 | Scientifically appropriate reasoning but incorrect structured answer format. |
| B11 | Appropriate abstention without the required structured evidence reference. |
| B12 | Unsupported numerical answer under mixed context, confusing gene expression with a binding constant. |

## Interpretation

Answer correctness, evidence attribution and
structured output compliance are distinct
dimensions of scientific LLM quality.

The B12 error illustrates the importance of
preserving biological context and distinguishing
different physical and molecular quantities.

## Limitations

This is a small, exploratory, AI-assisted benchmark.
Independent human annotation review remains necessary.

Some evidence descriptions require greater specificity.
The original scores are retained without retrospective
adjustment.

The experiment evaluates inference behaviour, not
model training, fine-tuning or clinical performance.
