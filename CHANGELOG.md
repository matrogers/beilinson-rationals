# Changelog

## 0.1.0 — 2026-12-17

First release.

* `predict` and `numeric` for the families `boyd`, `order3`, `order4`, `order5`, `order6`, `order7`, `hesse`.
* Command line `beilinson-rationals` / `python -m beilinson_rationals`.
* 54 tests comparing the congruence predictions with numerical values and published values.
* Copy of the paper in `paper/`.

Renamed from `boyd-padic` to `beilinson-rationals` (import `beilinson_rationals`, command `beilinson-rationals`) before release.
* Reference tables (`TABLES.md`, `tables/*.csv`, 407 rows) and `scripts/validate_tables.py`; `tables/validation.log` is a full run (`--numeric`).
* Sign convention: `L'(E,0)` is the true derivative `w·N·L(E,2)/(4π²)`, so `r` is negative when the root number `w` is −1,
  as in Boyd's tables. `predict` uses the congruence `r·S_p ≡ ε·M_p` with `S_p = Σ [a/p]/a`, which needs neither the conductor
  nor the root number. Tables have a `root_number` column and signed `r`; `tables/validation.log` is a full run in this convention.
