"""beilinson_rationals -- predict the rational numbers in Boyd's Mahler measure conjectures and in the Bloch-Grayson tables.

Two independent routes to the rational number r in   regulator = r * L'(E, 0):

    predict(family, a)    finite arithmetic only: congruences modulo primes, Chinese remainder theorem,
                          rational reconstruction.  CONJECTURAL: assumes the congruences of the accompanying paper.
    numeric(family, a)    floating point: elliptic dilogarithm (or Mahler measure) divided by L'(E, 0),
                          then the nearest rational of small denominator.

Here L'(E, 0) is the true derivative, which has the sign of the root number, so r is negative when the root number is -1
(as in Boyd's tables).  Neither is a proof.  Requires SageMath; see the README.
"""
try:
    import sage.all  # noqa: F401
except ImportError as exc:  # pragma: no cover
    raise ImportError("beilinson_rationals needs SageMath: run it with Sage's Python (e.g. `sage -python`) "
                      "or inside a conda/mamba environment that provides the `sage` package.") from exc

from .core import predict, numeric, r_boyd, r_order3, r_order4, r_order5, r_order6, r_order7, r_hesse
from .families import FAMILIES, Family
from .sequences import _franel as franel, _apery as apery, _omega7 as omega7

__version__ = "0.2.0"
__all__ = ["predict", "numeric", "families", "FAMILIES", "Family", "r_boyd", "r_order3", "r_order4", "r_order5",
           "r_order6", "r_order7", "r_hesse", "franel", "apery", "omega7", "__version__"]


def families():
    """Names of the available families."""
    return sorted(FAMILIES)
