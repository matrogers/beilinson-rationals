"""The two ways to obtain the rational number: `predict` (congruences) and `numeric` (regulator or Mahler measure over L-value)."""
from fractions import Fraction

import mpmath as mp
from sage.all import QQ, ZZ, RR, GF, Integers, next_prime, crt, pi

from .families import FAMILIES

def predict(family, a, confirm=6, pmax=3000, verbose=False, details=False):
    """Exact rational predicted by the congruence (conjectural).  With details=True returns (r, list of primes used).

    For each prime p >= 5 of good reduction the congruence is   r * S_p = eps * M_p  (mod p),   S_p = sum_b [b/p]/b,
    with [b/p] the minus modular symbols of the curve.  The value is signed: r = regulator / L'(E,0) with the true
    derivative L'(E,0) = w N L(E,2)/(4 pi^2), w the root number, so r < 0 exactly when w = -1."""
    fam = FAMILIES[family]; a = ZZ(a); fam.check(a)
    E, _ = fam.curve(a); N = ZZ(E.conductor()); eps = fam.eps(a, E); ms = E.modular_symbol(sign=-1, implementation='num')
    M0 = ZZ(1); x0 = ZZ(0); last = None; stable = 0; used = []; p = 3
    while p < pmax:
        p = next_prime(p)
        if N % p == 0 or fam.bad(a, p) or eps.denominator() % p == 0:
            continue
        F = GF(p); S = sum(F(ms(QQ(b)/p))/F(b) for b in range(1, p))      # sum of [b/p]/b
        if S == 0:
            continue                               # no information about r at this prime
        rp = F(eps)*fam.Mp(a, p)/S
        x0 = crt(x0, ZZ(rp), M0, ZZ(p)); M0 *= p; used.append(p)
        try:
            cand = QQ(Integers(M0)(x0).rational_reconstruction())
        except Exception:
            cand = None
        if verbose:
            print('   p = %d  r mod p = %s  candidate %s' % (p, rp, cand))
        stable = stable + 1 if (cand is not None and cand == last) else 0
        last = cand
        if stable >= confirm:
            r = cand*fam.factor(a, E)
            return (r, used) if details else r
    raise RuntimeError('no stable value with primes below %d' % pmax)


def numeric(family, a, source='regulator', digits=20, max_denominator=100000, details=False):
    """Floating point ratio (regulator or Mahler measure)/L'(E,0) and the nearest rational.

    L'(E,0) is the true derivative, w N L(E,2)/(4 pi^2) with w the root number; the ratio is negative when w = -1.

    Returns the recognised rational, or with details=True a dict with the float ratio, the rational, the distance between
    them, the conductor and the value of L'(E,0).  source='mahler' is allowed only where the Mahler measure equals the regulator."""
    fam = FAMILIES[family]; a = ZZ(a); fam.check(a); old = mp.mp.dps; mp.mp.dps = digits + 5
    try:
        E, P = fam.curve(a); N = ZZ(E.conductor())
        if source == 'mahler':
            if not fam.mahler_range(a):
                raise ValueError('for %s, parameter %s, the Mahler measure is not the regulator; use source="regulator"' % (family, a))
            top = fam.mahler(a)
        elif source == 'regulator':
            top = fam.mstar(a, E, P)
        else:
            raise ValueError("source must be 'regulator' or 'mahler'")
        bits = int(3.4*digits) + 30
        Lp = E.root_number()*N*RR(E.lseries().dokchitser(prec=bits)(2))/(4*RR(pi)**2)    # = L'(E,0), by the functional equation
        ratio = mp.mpf(str(top))/mp.mpf(str(Lp)); fr = Fraction(str(ratio)).limit_denominator(max_denominator); r = QQ(fr.numerator)/fr.denominator
        err = abs(ratio - mp.mpf(fr.numerator)/fr.denominator)
        if details:
            return dict(ratio=ratio, rational=r, error=float(err), conductor=N, Lprime=Lp, source=source)
        return r
    finally:
        mp.mp.dps = old


def r_boyd(k, **kw): return predict('boyd', k, **kw)
def r_order4(t, **kw): return predict('order4', t, **kw)
def r_order5(k, **kw): return predict('order5', k, **kw)
def r_order6(k, **kw): return predict('order6', k, **kw)
def r_order3(k, **kw): return predict('order3', k, **kw)
def r_order7(d, **kw): return predict('order7', d, **kw)
def r_hesse(k, **kw): return predict('hesse', k, **kw)
