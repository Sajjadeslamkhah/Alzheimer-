# Calibration round (title/abstract screening)

- `calibration_sample_100.csv`: 100 records drawn from `data/search/screening_set.csv`
  with `numpy.random.default_rng(20261215).choice(2374, 100, replace=False)`.
- `ai_reviewer_task.md`: the instructions the AI reviewer (reviewer 2) screened with.
- The AI reviewer's decisions were completed on 2026-12-15 before the human reviewer
  started, and are withheld until reviewer 1 finishes, so that reviewer 1 stays blind.
  SHA-256 of the withheld decisions file (`ai_reviewer_decisions.csv`):

  c0de299ea9482c3ad5cfefaa2bad24b454a1f16c863218c68d5a05cf79a06cd3

  When the file is added, `sha256sum ai_reviewer_decisions.csv` must print this value,
  which shows that the decisions were not changed after reviewer 1's decisions were seen.
