# Changelog

## 0.2.0 — 2026-12-17

* **Changed (breaking): sign convention.** `L'(E,0)` is now the true derivative `w·N·L(E,2)/(4π²)`, so `r` is negative
  when the root number `w` is −1, as in Boyd's tables. In 0.1.0 `L'(E,0)` meant the positive number `N·L(E,2)/(4π²)` and
  every `r` was positive. Example: `predict('boyd', 13)` is now `-1/4`.
* `predict` uses the congruence `r·S_p ≡ ε·M_p` with `S_p = Σ [a/p]/a`, which needs neither the conductor nor the root
  number.
* Reference tables (`TABLES.md`, `tables/*.csv`, 407 rows) with a `root_number` column and signed `r`.
* `scripts/validate_tables.py` recomputes every row; `tables/validation.log` is a full run (`--numeric`).
* `REFERENCES.md`.
* Renamed from `boyd-padic` to `beilinson-rationals` (import `beilinson_rationals`, command `beilinson-rationals`).

## 0.1.0 — 2026-12-17

First version.

* `predict` and `numeric` for the families `boyd`, `order3`, `order4`, `order5`, `order6`, `order7`, `hesse`.
* Command line and 54 tests comparing the congruence predictions with numerical values and published values.
* Copy of the paper in `paper/`.
