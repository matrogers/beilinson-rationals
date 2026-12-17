"""Command line interface:  python -m beilinson_rationals <family> <parameter> [...]"""
import argparse

import mpmath as mp
from sage.all import ZZ

from .core import predict, numeric
from .families import FAMILIES


def main(argv=None):
    ap = argparse.ArgumentParser(prog="beilinson_rationals", description="Rational numbers in Boyd's conjectures and the Bloch-Grayson tables "
                                 "(conjectural predictions from congruences, and numerical values).")
    from . import __version__
    ap.add_argument("--version", action="version", version="beilinson_rationals " + __version__)
    ap.add_argument("family", choices=sorted(FAMILIES))
    ap.add_argument("parameters", type=int, nargs="+", help="integer parameter(s): k, t or d depending on the family")
    ap.add_argument("--numeric", action="store_true", help="also compute regulator/L'(E,0) (and Mahler/L' where it applies)")
    ap.add_argument("--confirm", type=int, default=6, help="number of extra primes that must agree (default 6)")
    args = ap.parse_args(argv)
    for a in args.parameters:
        r, used = predict(args.family, a, confirm=args.confirm, details=True)
        line = "%s %d: predicted r = %s  (primes %d..%d)" % (args.family, a, r, used[0], used[-1])
        if args.numeric:
            d = numeric(args.family, a, details=True)
            line += "   regulator/L' = %s ~ %s" % (mp.nstr(d["ratio"], 15), d["rational"])
            if FAMILIES[args.family].mahler_range(ZZ(a)):
                line += "   Mahler/L' = %s" % mp.nstr(numeric(args.family, a, source="mahler", digits=12, details=True)["ratio"], 10)
        print(line, flush=True)
    return 0
