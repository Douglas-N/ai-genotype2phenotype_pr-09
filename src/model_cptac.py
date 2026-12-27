import numpy as np
import pandas as pd

from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.linear_model import Ridge
from sklearn.dummy import DummyRegressor
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score
)

df = pd.read_csv(
    "data/processed/cptac_tp53_panel.csv"
).dropna(subset=["PROT_TP53"])

target = df["PROT_TP53"]

cv = KFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

rna_features = [
    c for c in df.columns if c.startswith("RNA_")
]

models = {
    "Baseline": [],
    "Tumor_subtype": ["PAM50"],
    "Subtype_and_genotype": [
        "PAM50", "TP53_mutation"
    ],
    "Multimodal": [
        "PAM50", "TP53_mutation", *rna_features
    ]
}

rows = []

for name, features in models.items():

    if not features:
        X = np.zeros((len(df), 1))
        model = DummyRegressor(strategy="mean")

    else:
        X = df[features]
        numeric = [f for f in features if f != "PAM50"]

        transformers = [
            ("subtype", OneHotEncoder(
                handle_unknown="ignore"
            ), ["PAM50"])
        ]

        if numeric:
            transformers.append((
                "numeric",
                Pipeline([
                    ("imputer", SimpleImputer(strategy="median")),
                    ("scaler", StandardScaler())
                ]),
                numeric
            ))

        model = Pipeline([
            ("preprocessor", ColumnTransformer(transformers)),
            ("regression", Ridge(alpha=1.0))
        ])

    predictions = cross_val_predict(
        model, X, target, cv=cv
    )

    rows.append({
        "model": name,
        "n": len(df),
        "MAE": mean_absolute_error(target, predictions),
        "RMSE": np.sqrt(
            mean_squared_error(target, predictions)
        ),
        "R2": r2_score(target, predictions)
    })

results = pd.DataFrame(rows)

results.to_csv(
    "results/cptac_model_performance.csv",
    index=False
)

print("\n--- CROSS-VALIDATED MODEL PERFORMANCE ---")
print(results.round(4).to_string(index=False))
