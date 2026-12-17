# beilinson-rationals

[![version](https://img.shields.io/badge/version-0.1.0-blue.svg)](CHANGELOG.md)
[![license: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![python](https://img.shields.io/badge/python-3.9%2B-blue.svg)](pyproject.toml)
[![SageMath](https://img.shields.io/badge/SageMath-10.9-orange.svg)](https://www.sagemath.org)
[![paper](https://img.shields.io/badge/paper-PDF-red.svg)](paper/boyd_congruences.pdf)

Predict the rational numbers in Boyd's Mahler measure conjectures, and in the Bloch–Grayson tables of elliptic
dilogarithms, from congruences modulo primes.

Boyd conjectured identities such as

    m(k + x + 1/x + y + 1/y) = r_k · L'(E_k, 0),      r_k rational,

where `m` is the Mahler measure. Beilinson's conjecture explains why `r_k` should be rational but not what it is.
The accompanying paper ([paper/boyd_congruences.pdf](paper/boyd_congruences.pdf)) observes that `r_k` modulo a prime `p`
is a ratio of two finite sums. This package turns that into a calculator, and provides the classical numerical
computation alongside it as an independent check.

| function | what it uses | result |
|---|---|---|
| `predict(family, a)` | congruences modulo primes, Chinese remainder theorem, rational reconstruction | exact rational |
| `numeric(family, a)` | elliptic dilogarithm (regulator) and `L'(E,0)` in floating point | nearest rational |
| `numeric(family, a, source='mahler')` | Mahler measure by series or numerical integration, and `L'(E,0)` | nearest rational |

**Status of the mathematics.** `predict` assumes the congruences of the paper, which are conjectures supported by
several thousand exact checks. `numeric` recognises a rational number from a floating point value. Neither is a proof
of any identity.

## Families

| name | curve / polynomial | parameter |
|---|---|---|
| `boyd` | `k + x + 1/x + y + 1/y` | integer `k ≥ 1`, `k ≠ 4` |
| `order4` | `y² = x³ + t(t−8)x² + 16t²x`, point of order 4 (`boyd` is `t = k²`) | integer `t ≠ 0, 16` |
| `order5` | `(x+y+1)(x+1)(y+1) + kxy`, point of order 5 | integer `k ≠ 0` |
| `order6` | `(1+x)(1+y)(x+y) − kxy`, point of order 6 | integer `k ≠ 0, −1, 8` |
| `order3` | `y² + kxy + y = x³`, point of order 3 | integer `k ≠ 0, 3` |
| `order7` | `y² + (1+d−d²)xy + (d²−d³)y = x³ + (d²−d³)x²`, point of order 7 | integer `d ≠ 0, 1` |
| `hesse` | `x³ + y³ + 1 − kxy` (Mahler measure) | integer `|k| ≥ 4` |

## Installation

The package needs [SageMath](https://www.sagemath.org) (tested with 10.9) because it uses Sage's elliptic curves,
modular symbols and L-functions. The only other dependency is `mpmath`, which Sage already ships.

### 1. Install SageMath

Pick one.

**conda-forge (Linux, macOS; recommended).** Install [Miniforge](https://github.com/conda-forge/miniforge), then

    mamba create -n sage sage python=3.12
    mamba activate sage

**System package or binary.** On Debian/Ubuntu `sudo apt install sagemath`; on macOS the
[Sage app](https://github.com/3-manifolds/Sage_macOS/releases); on Windows use WSL and follow the Linux instructions.
See the [Sage installation guide](https://doc.sagemath.org/html/en/installation/index.html).

Check that it works:

    sage -c "print(EllipticCurve('15a8').conductor())"        # prints 15

### 2. Create a virtual environment on top of Sage

The virtual environment must be created with Sage's own Python and must see Sage's packages, hence
`--system-site-packages`.

    git clone https://github.com/matrogers/beilinson-rationals.git
    cd beilinson-rationals
    sage -python -m venv --system-site-packages .venv          # in a conda env: python -m venv --system-site-packages .venv
    source .venv/bin/activate
    pip install -e ".[test]"

(Inside a conda environment you can skip the virtual environment and run `pip install -e ".[test]"` directly.)

### 3. Check the installation

    pytest                     # 54 tests, a few seconds
    beilinson-rationals --version

## Running the calculations

### From Python

```python
from beilinson_rationals import predict, numeric

predict('boyd', 13)                         # 1/4   from the congruences
numeric('boyd', 13)                         # 1/4   regulator / L'(E,0)
numeric('boyd', 13, source='mahler')        # 1/4   Mahler measure / L'(E,0)

r, primes = predict('boyd', 13, details=True)
# r = 1/4, primes = [7, 11, 19, 23, 29, 31, 37, 41]

numeric('order7', 6, details=True)
# {'ratio': 0.333333333333333, 'rational': 1/3, 'error': ..., 'conductor': 1230, 'Lprime': ..., 'source': 'regulator'}
```

`examples/example_k13.py` is the example from the paper's appendix:

    python examples/example_k13.py

    predicted r_13 = 1/4
    primes used    = [7, 11, 19, 23, 29, 31, 37, 41]
    conductor      = 663
    regulator/L'   = 0.250000000000001
    Mahler/L'      = 0.250000000000001
    recognised     = 1/4

### From the command line

    beilinson-rationals boyd 7 10 24                # predictions only
    beilinson-rationals order5 -4 --numeric         # prediction and numerical value
    python -m beilinson_rationals order7 6 8 10

### Options

* `predict(..., confirm=6)` – number of further primes on which the reconstructed value must stay unchanged.
* `predict(..., verbose=True)` – print the residue and the current candidate at each prime.
* `numeric(..., digits=20, max_denominator=100000)` – working precision and the bound for rational recognition.

## Reference tables and validation

[TABLES.md](TABLES.md) lists the rational number for every parameter covered in the paper: 407 rows in seven families
(Boyd's family for `k ≤ 70`, the order 3, 4, 5, 6 and 7 families, and the Hesse family). The same data are in
`tables/*.csv` with columns `parameter, conductor, curve, root_number, r`.

Sign convention: `L'(E,0)` here means the positive number `N·L(E,2)/(4π²)`, so every `r` is positive. Boyd uses the true
derivative, which carries the root number `w`; his rational number is `w·r`, negative exactly where `root_number` is −1.

To recompute everything and compare with the tables:

    python scripts/validate_tables.py                  # predictions for all 407 rows
    python scripts/validate_tables.py --numeric -j 4   # also regulator/L' and Mahler/L', 4 processes
    python scripts/validate_tables.py order7 boyd      # selected families
    python scripts/validate_tables.py --max-conductor 100000

It prints one line per row and ends with `PASS` or `FAIL` (nonzero exit status on failure).
`scripts/make_tables_md.py` regenerates `TABLES.md` from the CSV files.

## How `predict` works

For a prime `p ≥ 5` of good reduction the conjectural congruence is

    N · r · S_p + ε · M_p ≡ 0  (mod p)

where `N` is the conductor, `S_p = Σ a·[a/p]` is a sum of minus modular symbols of the curve, `M_p` is a finite sum
attached to the family (a truncated Mahler measure series, equivalently a coefficient of a Frobenius difference), and
`ε` is a normalising constant. Whenever `S_p ≠ 0` this gives `r mod p`. Residues are combined by the Chinese remainder
theorem and `r` is recovered by rational reconstruction; the answer is accepted when `confirm` further primes do not
change it. There is no a priori bound on the height of `r`, so the output is a prediction.

## Limitations

* Parameters must be integers; the congruences fail at non-integral parameters.
* `source='mahler'` is refused where the Mahler measure is not the regulator (for example `order5` with `−11 ≤ k ≤ −1`).
* Mahler measures computed by numerical integration (small parameters) are accurate to about 7 digits only.
* For conductors beyond about 10⁶ the modular symbols and the L-value become slow.
* The genus-2 experiment of the paper is not part of this package.

## Citing

The conjectures come from D. W. Boyd, *Mahler's measure and special values of L-functions*, Experimental Mathematics 7
(1998), 37–82 ([Project Euclid](https://projecteuclid.org/euclid.em/1047674271)); see [REFERENCES.md](REFERENCES.md).

M. Rogers, *Predicting the rational numbers in Beilinson's conjecture for elliptic curves*, draft, December 2026
([paper/](paper/)). The scripts and logs behind the paper are in the repository `boyd-conjectures`.

## Licence

MIT, see [LICENSE](LICENSE).
