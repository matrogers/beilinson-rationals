"""Integer sequences and finite sums used by the congruences (constant terms, Fermat quotients, the order-7 polynomial)."""
from sage.all import QQ, ZZ, GF, PowerSeriesRing

_FRANEL = [ZZ(1), ZZ(2)]            # sum_j binom(n,j)^3           = CT ((1+x)(1+y)(x+y)/xy)^n
_APERY = [ZZ(1), ZZ(3)]             # sum_j binom(n,j)^2 binom(n+j,j) = CT ((x+y+1)(x+1)(y+1)/xy)^n
_OMEGA7 = [ZZ(1), ZZ(3), ZZ(12), ZZ(59)]   # period series of the X_1(7) family at d = infinity


def _franel(n):
    while len(_FRANEL) <= n:
        m = len(_FRANEL) - 1
        _FRANEL.append(((7*m*m + 7*m + 2)*_FRANEL[m] + 8*m*m*_FRANEL[m - 1])//((m + 1)**2))
    return _FRANEL[n]


def _apery(n):
    while len(_APERY) <= n:
        m = len(_APERY) - 1
        _APERY.append(((11*m*m + 11*m + 3)*_APERY[m] + m*m*_APERY[m - 1])//((m + 1)**2))
    return _APERY[n]


def _omega7(n):
    while len(_OMEGA7) <= n:
        m = len(_OMEGA7)
        _OMEGA7.append(((9*m*m - 9*m + 3)*_OMEGA7[m - 1] - (13*m*m - 26*m + 15)*_OMEGA7[m - 2]
                        + (4*m*m - 12*m + 9)*_OMEGA7[m - 3] + (m - 2)**2*_OMEGA7[m - 4])//(m*m))
    return _OMEGA7[n]


def _fermat_quotient(a, p):
    return GF(p)((ZZ(a)**(p - 1) - 1)//p)


def _truncated(seq, a, p, sign=1):
    """q_p(a) - sum_{n<p} seq(n) (sign/a)^n / n  in F_p."""
    F = GF(p); u = F(sign)/F(a); s = F(0); un = F(1)
    for n in range(1, p):
        un *= u; s += F(seq(n))*un/n
    return _fermat_quotient(a, p) - s


_N7_CACHE = {}


def _R7(u):
    return (16 - 138*u + 160*u**2 - 34*u**3 - 10*u**4)/(1 - 8*u + 5*u**2 + u**3)


def _N7(p):
    """coefficients of the order-7 polynomial N_p(u) = (sum gamma_n u^n)/Omega(u^p) mod p (degree < 2p)."""
    if p not in _N7_CACHE:
        K = 2*p; F = GF(p)
        PZ = PowerSeriesRing(QQ, 'u', default_prec=K + 1); u = PZ.gen()
        c = (PZ([_omega7(n) for n in range(K + 1)]).add_bigoh(K + 1)*_R7(u)).padded_list(K + 1)
        gam = [F(0)]
        for n in range(1, K + 1):
            gam.append(-F(c[n])/F(n) if n % p else F(-(c[n] - c[n//p])/QQ(n)))
        PS = PowerSeriesRing(F, 'u', default_prec=K + 1); v = PS.gen()
        den = PS(sum(F(_omega7(m))*v**(p*m) for m in range(K//p + 1))).add_bigoh(K + 1)
        _N7_CACHE[p] = (PS(gam).add_bigoh(K + 1)/den).padded_list(K + 1)[:2*p]
    return _N7_CACHE[p]
