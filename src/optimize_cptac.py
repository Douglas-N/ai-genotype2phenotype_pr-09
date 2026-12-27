import numpy as np
import pandas as pd

from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline
from sklearn.linear_model import Ridge, ElasticNet
from sklearn.ensemble import RandomForestRegressor
from sklearn.dummy import DummyRegressor
from sklearn.model_selection import KFold, GridSearchCV
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score
)

df = pd.read_csv(
    "data/processed/cptac_tp53_panel.csv"
).dropna(subset=["PROT_TP53"])

y = df["PROT_TP53"].to_numpy()

rna = [c for c in df.columns if c.startswith("RNA_")]

multimodal = ["PAM50", "TP53_mutation", *rna]

specifications = [
    (
        "Baseline",
        [],
        DummyRegressor(),
        {}
    ),
    (
        "Subtype_Ridge",
        ["PAM50"],
        Ridge(),
        {"model__alpha": [0.1, 1, 10, 100]}
    ),
    (
        "Subtype_RNA_Ridge",
        ["PAM50", *rna],
        Ridge(),
        {"model__alpha": [0.1, 1, 10, 100]}
    ),
    (
        "Multimodal_Ridge",
        multimodal,
        Ridge(),
        {"model__alpha": [0.1, 1, 10, 100]}
    ),
    (
        "Multimodal_ElasticNet",
        multimodal,
        ElasticNet(max_iter=10000),
        {
            "model__alpha": [0.01, 0.1, 1],
            "model__l1_ratio": [0.2, 0.5, 0.8]
        }
    ),
    (
        "Multimodal_RandomForest",
        multimodal,
        RandomForestRegressor(
            n_estimators=100,
            random_state=42,
            n_jobs=-1
        ),
        {
            "model__max_depth": [3, 5, None],
            "model__min_samples_leaf": [3, 5]
        }
    )
]

rows = []

for name, features, estimator, params in specifications:

    print(f"\nEvaluating {name}...", flush=True)

    for repeat in range(3):

        outer = KFold(
            n_splits=5,
            shuffle=True,
            random_state=42 + repeat
        )

        predictions = np.empty(len(y))

        for train, test in outer.split(df):

            if not features:
                model = DummyRegressor()
                X = np.zeros((len(df), 1))
                model.fit(X[train], y[train])
                predictions[test] = model.predict(X[test])
                continue

            X = df[features]
            numeric = [f for f in features if f != "PAM50"]

            transformers = [
                (
                    "subtype",
                    OneHotEncoder(
                        handle_unknown="ignore",
                        sparse_output=False
                    ),
                    ["PAM50"]
                )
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

            pipeline = Pipeline([
                ("preprocessor", ColumnTransformer(transformers)),
                ("model", estimator)
            ])

            inner = KFold(
                n_splits=3,
                shuffle=True,
                random_state=42
            )

            search = GridSearchCV(
                pipeline,
                params,
                cv=inner,
                scoring="neg_root_mean_squared_error",
                n_jobs=1
            )

            search.fit(X.iloc[train], y[train])
            predictions[test] = search.predict(X.iloc[test])

        rows.append({
            "model": name,
            "repeat": repeat + 1,
            "MAE": mean_absolute_error(y, predictions),
            "RMSE": np.sqrt(mean_squared_error(y, predictions)),
            "R2": r2_score(y, predictions)
        })

results = pd.DataFrame(rows)

results.to_csv(
    "results/cptac_nested_cv_runs.csv",
    index=False
)

summary = results.groupby("model").agg(
    MAE_mean=("MAE", "mean"),
    RMSE_mean=("RMSE", "mean"),
    RMSE_sd=("RMSE", "std"),
    R2_mean=("R2", "mean"),
    R2_sd=("R2", "std")
).sort_values("RMSE_mean")

summary.to_csv(
    "results/cptac_nested_cv_summary.csv"
)

print("\n--- NESTED CROSS-VALIDATION ---")
print(summary.round(4).to_string())
