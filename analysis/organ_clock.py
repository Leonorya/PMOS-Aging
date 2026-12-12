"""Organ aging clock for one outer fold: Boruta protein selection, Optuna tuning and LightGBM.

Called by analysis/Figure4_biological_aging.R:
    python analysis/organ_clock.py <input.csv> <predictions.csv> <seed>
input.csv holds chronological age, the training indicator and the scaled proteins of all women with proteomic data.
"""
import sys

import lightgbm as lgb
import numpy as np
import optuna
import pandas as pd
from boruta import BorutaPy
from sklearn.metrics import mean_squared_error
from sklearn.model_selection import KFold

# ---------------- Part 1: settings ----------------
BORUTA_TREES = 300
BORUTA_ITERATIONS = 100
OPTUNA_TRIALS = 50
INNER_FOLDS = 5
THREADS = 10


def main(input_file, output_file, seed):
    data = pd.read_csv(input_file)
    proteins = [c for c in data.columns if c not in ("age", "training")]
    train = data["training"].eq(1).to_numpy()
    x_train, y_train = data.loc[train, proteins].reset_index(drop=True), data.loc[train, "age"].to_numpy()
    base = dict(objective="regression", n_jobs=THREADS, random_state=seed, deterministic=True, verbosity=-1)

    # ---------------- Part 2: Boruta protein selection ----------------
    selector = BorutaPy(
        lgb.LGBMRegressor(**base, n_estimators=BORUTA_TREES, num_leaves=15, max_depth=5, importance_type="gain"),
        n_estimators=BORUTA_TREES, max_iter=BORUTA_ITERATIONS, perc=100, alpha=0.05, random_state=seed)
    selector.fit(x_train.to_numpy(), y_train)
    selected = [p for p, keep in zip(proteins, selector.support_) if keep]

    # ---------------- Part 3: hyperparameter tuning by inner 5-fold cross-validation ----------------
    folds = list(KFold(n_splits=INNER_FOLDS, shuffle=True, random_state=seed).split(x_train))

    def rmse(trial):
        params = dict(
            n_estimators=trial.suggest_int("n_estimators", 200, 1200, step=100),
            learning_rate=trial.suggest_float("learning_rate", 0.01, 0.1, log=True),
            num_leaves=trial.suggest_int("num_leaves", 7, 63),
            min_child_samples=trial.suggest_int("min_child_samples", 20, 200),
            colsample_bytree=trial.suggest_float("colsample_bytree", 0.6, 1.0),
            reg_alpha=trial.suggest_float("reg_alpha", 1e-6, 10.0, log=True),
            reg_lambda=trial.suggest_float("reg_lambda", 1e-6, 10.0, log=True))
        errors = []
        for fit_rows, test_rows in folds:
            model = lgb.LGBMRegressor(**base, **params).fit(x_train.iloc[fit_rows][selected], y_train[fit_rows])
            errors.append(mean_squared_error(y_train[test_rows], model.predict(x_train.iloc[test_rows][selected])))
        return float(np.sqrt(np.mean(errors)))

    study = optuna.create_study(direction="minimize", sampler=optuna.samplers.TPESampler(seed=seed))
    study.optimize(rmse, n_trials=OPTUNA_TRIALS)

    # ---------------- Part 4: final model and predicted age for all women ----------------
    model = lgb.LGBMRegressor(**base, **study.best_params).fit(x_train[selected], y_train)
    pd.DataFrame({"predicted_age": model.predict(data[selected])}).to_csv(output_file, index=False)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
