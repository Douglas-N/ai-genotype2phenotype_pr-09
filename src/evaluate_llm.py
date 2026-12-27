from pathlib import Path
import json
import random
import math
import time

import requests
import pandas as pd

MODEL = "ministral-3:8b"
URL = "http://localhost:11434/api/chat"

cases = json.loads(
    Path("benchmarks/scientific_eval_cases.json").read_text()
)

rows = []
rng = random.Random(42)

for condition in ["focused", "mixed"]:

    for case in cases:

        evidence = [{
            "id": case["id"],
            "text": case["evidence"]
        }]

        if condition == "mixed":
            others = [
                c for c in cases
                if c["id"] != case["id"]
            ]

            for c in rng.sample(others, 3):
                evidence.append({
                    "id": c["id"],
                    "text": c["evidence"]
                })

            rng.shuffle(evidence)

        prompt = (
            "Evaluate the scientific question using the supplied "
            "evidence only. Do not invent missing information. "
            "If evidence is insufficient, abstain.\n\n"
            "Return JSON with exactly these fields:\n"
            '{"status":"answered or abstain",'
            '"answer":null,'
            '"evidence_ids":[],'
            '"reason":"brief scientific justification"}\n\n'
            "For numerical questions, return a number. "
            "For categorical questions, return a short label. "
            "For abstention, answer must be null. "
            "Cite only the evidence needed for your conclusion.\n\n"
            f"Question: {case['question']}\n\n"
            f"Evidence: {json.dumps(evidence)}"
        )

        start = time.perf_counter()
        raw = ""
        error = ""

        try:
            response = requests.post(
                URL,
                json={
                    "model": MODEL,
                    "messages": [
                        {"role": "user", "content": prompt}
                    ],
                    "stream": False,
                    "format": "json",
                    "options": {
                        "temperature": 0,
                        "seed": 42,
                        "num_predict": 350
                    }
                },
                timeout=300
            )

            response.raise_for_status()
            raw = response.json()["message"]["content"]
            output = json.loads(raw)

        except Exception as exc:
            output = {}
            error = str(exc)

        answer = output.get("answer")
        status = output.get("status")
        citations = output.get("evidence_ids", [])

        correct = False

        if case["kind"] == "abstention":
            correct = (
                status == "abstain"
                and answer is None
            )

        elif case["kind"] == "numeric":
            try:
                correct = (
                    status == "answered"
                    and not isinstance(answer, bool)
                    and math.isfinite(float(answer))
                    and abs(
                        float(answer) - case["expected"]
                    ) <= case["tolerance"]
                )
            except (TypeError, ValueError):
                correct = False

        else:
            correct = (
                status == "answered"
                and str(answer).strip().lower()
                == str(case["expected"]).lower()
            )

        grounded = (
            isinstance(citations, list)
            and citations == [case["id"]]
        )

        strict = correct and grounded

        row = {
            "condition": condition,
            "case_id": case["id"],
            "domain": case["domain"],
            "kind": case["kind"],
            "expected": case["expected"],
            "answer": answer,
            "status": status,
            "answer_correct": correct,
            "evidence_correct": grounded,
            "strict_pass": strict,
            "reason": output.get("reason"),
            "latency_seconds": time.perf_counter() - start,
            "error": error,
            "raw_response": raw
        }

        rows.append(row)

        print(
            condition,
            case["id"],
            "PASS" if strict else "FAIL",
            f"answer={answer}",
            flush=True
        )

        pd.DataFrame(rows).to_csv(
            "results/llm_evaluation_cases.csv",
            index=False
        )

results = pd.DataFrame(rows)

summary = results.groupby("condition").agg(
    cases=("case_id", "count"),
    answer_accuracy=("answer_correct", "mean"),
    evidence_accuracy=("evidence_correct", "mean"),
    strict_pass_rate=("strict_pass", "mean"),
    mean_latency_seconds=("latency_seconds", "mean")
)

summary.to_csv(
    "results/llm_evaluation_summary.csv"
)

print("\n--- SCIENTIFIC LLM EVALUATION ---")
print(summary.round(4).to_string())

print("\n--- ABSTENTION CASES ---")
print(
    results[results.kind == "abstention"][
        ["condition", "case_id", "status",
         "answer_correct", "strict_pass"]
    ].to_string(index=False)
)
