# Reproduce the two-ion information forecast

The [result](../../notes/2026-12-19-spin-result.md) records the negative
decision. The [plan](../../notes/2026-12-19-spin-plan.md) and
[forecast lock](../../notes/2026-12-19-spin-lock.md) precede it.

## Data

- [Protocol](../../experiments/protocols/spin_prediction.json) gives both
  splits and all thresholds. Inputs are in ordinary MHz and phonons.
- [Forecasts](forecasts.json) contains five training-only ridge fits per
  variant, 96 training rows and 48 test rows counting the two numerical
  controls. The latter have no target. The key is variant, detuning and
  the ordered pair of mean occupations. The spin variables are dimensionless,
  W and B are in bits and R is the ratio of their window means.
- [Targets](targets.json) adds split to the key, late SDs and the maximum
  early, late and summary discrepancies against the complex algorithms.
- [Scores](scores.json) includes every test error, both gain series,
  MAE, RMSE, signed bias, numerical changes and decisions. Order follows
  the JSON detunings, then the two listed preparations. All tables are
  UTF-8 JSON with full precision. Missing rows are errors.

## Fast audit

From the repository root at the result revision with NumPy, SciPy,
Python 3 and OpenSSL 3, run

```sh
python -I tools/verify_notes.py 2026-12-19-spin-plan 2026-12-19-spin-lock 2026-12-19-spin-result
python -I experiments/test_spin_prediction.py
```

The test reconstructs predictors and scores from frozen records. The
original check used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

## Complete numerical replay in scratch space

Keep the original lock, which uses an exact SHA-256 digest. The following
commands create a separate export from the checked-out result commit.
The first stage generates fresh forecasts there. The second stage uses
the published lock so that harmless BLAS differences cannot silently change
the forecasts being evaluated. Both stages use four worker processes.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
root=$PWD
work=$(mktemp -d)
git archive HEAD | tar -xf - -C "$work"
cd "$work"
d=results/spin-prediction
mkdir published
mv "$d"/*.json published/
python -I experiments/spin_predict.py --jobs 4
mv "$d/forecasts.json" replay-forecasts.json
cp published/forecasts.json "$d/"
python -I experiments/spin_targets.py --jobs 4
python -I experiments/spin_score.py
python -I experiments/test_spin_prediction.py
python -I experiments/spin_compare.py
cd "$root"
```

The comparison tolerates absolute differences of 1e-8 for computed
values. Only the new target-file digest may change in a recomputed
score file. The script checks old and new digest links separately.
