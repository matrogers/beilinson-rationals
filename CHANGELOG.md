# Changelog

## 0.1.0 — 2026-12-17

First release.

* `predict` and `numeric` for the families `boyd`, `order3`, `order4`, `order5`, `order6`, `order7`, `hesse`.
* Command line `beilinson-rationals` / `python -m beilinson_rationals`.
* 54 tests comparing the congruence predictions with numerical values and published values.
* Copy of the paper in `paper/`.

Renamed from `boyd-padic` to `beilinson-rationals` (import `beilinson_rationals`, command `beilinson-rationals`) before release.
* Reference tables (`TABLES.md`, `tables/*.csv`, 407 rows) and `scripts/validate_tables.py`; `tables/validation.log` is a full run (`--numeric`).
* Root-number column in the tables (Boyd's sign is w·r); `validate_tables.py` checks it. `tables/validation.log` predates this column.
