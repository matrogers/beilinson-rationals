"""The families of elliptic curves: curve, finite sum M_p, normalising constant, regulator and Mahler measure."""
import mpmath as mp
from sage.all import EllipticCurve, QQ, ZZ, GF, PolynomialRing, Jacobian, factorial

from .sequences import _franel, _apery, _fermat_quotient, _truncated, _N7, _R7
from .dilogarithm import _Dq, _q_and_z, _real_components, _jensen_quadratic

class Family:
    """One family: the curve, the finite sum M_p, the constant eps, the regulator m*, and (where valid) the Mahler measure."""
    name = ''; scale = 1          # r(family) = scale(a, E) * [number from the congruence]

    def check(self, a): pass
    def curve(self, a): raise NotImplementedError          # returns (E minimal, P on E or None)
    def eps(self, a, E): raise NotImplementedError
    def Mp(self, a, p): raise NotImplementedError
    def bad(self, a, p): return ZZ(a) % p == 0             # primes to skip besides p | N
    def mstar(self, a, E, P): raise NotImplementedError    # regulator value (elliptic dilogarithms)
    def mahler_range(self, a): return False
    def mahler(self, a): raise NotImplementedError
    def factor(self, a, E): return QQ(1)


class Order4(Family):
    name = 'order4'
    def check(self, t):
        if t in (0, 16): raise ValueError('t = 0, 16 are singular')
    def _C(self, t):
        t = ZZ(t); return EllipticCurve([0, t*(t - 8), 0, 16*t*t, 0])
    def curve(self, t):
        C = self._C(t); E = C.minimal_model(); return E, C.isomorphism_to(E)(C(4*t, 4*t*t))
    def eps(self, t, E):
        C = self._C(t); u = (C.discriminant()/E.discriminant()).nth_root(12); return QQ(_real_components(C))*abs(t)/u
    def Mp(self, t, p):
        F = GF(p); ti = 1/F(t); c = F(1); s = F(0); tp = F(1)
        for n in range(1, (p - 1)//2 + 1):
            c *= F(2*(2*n - 1))/F(n); tp *= ti; s += c*c*tp/(2*n)
        return _fermat_quotient(t, p)/2 - s
    def mstar(self, t, E, P):
        q, z = _q_and_z(E, P, 4*mp.mp.dps + 40); return 4*abs(_Dq(q, z))/mp.pi
    def mahler_range(self, t): return t > 0
    def mahler(self, t):                                    # m(sqrt(t) + x + 1/x + y + 1/y), t > 0
        k = mp.sqrt(t)
        if t > 16:
            s = mp.log(k); term = mp.mpf(1)
            for n in range(1, 100000):
                term *= (mp.mpf(2*n*(2*n - 1))/(n*n))**2/t; s -= term/(2*n)
                if term/(2*n) < mp.mpf(10)**(-mp.mp.dps - 3): break
            return s
        return _jensen_quadratic(lambda X: 1, lambda X: k + X + 1/X, lambda X: 1)


class BoydFamily(Order4):
    name = 'boyd'
    def check(self, k):
        if k < 1 or k == 4: raise ValueError('k must be a positive integer, k != 4')
    def curve(self, k): return Order4.curve(self, ZZ(k)**2)
    def eps(self, k, E): return Order4.eps(self, ZZ(k)**2, E)
    def Mp(self, k, p): return Order4.Mp(self, ZZ(k)**2, p)
    def mstar(self, k, E, P): return Order4.mstar(self, ZZ(k)**2, E, P)
    def mahler_range(self, k): return True
    def mahler(self, k): return Order4.mahler(self, ZZ(k)**2)


class Order5(Family):
    name = 'order5'
    def check(self, k):
        if k == 0: raise ValueError('k = 0 is singular')
    def curve(self, k):
        R = PolynomialRing(QQ, 'x,y,z'); x, y, z = R.gens(); J = Jacobian((x + y + z)*(x + z)*(y + z) + k*x*y*z)
        E = (J if hasattr(J, 'conductor') else EllipticCurve(J)).minimal_model()
        if E.torsion_order() % 5: raise ValueError('no point of order 5 (singular parameter?)')
        return E, None
    def eps(self, k, E): return QQ(abs(k))/2 if -11 <= k <= -1 else QQ(abs(k))
    def Mp(self, k, p): return _truncated(_apery, k, p, sign=-1)
    def mstar(self, k, E, P):
        q, _ = _q_and_z(E, None, 4*mp.mp.dps + 40); D1 = _Dq(q, mp.exp(2j*mp.pi/5)); D2 = _Dq(q, mp.exp(4j*mp.pi/5))
        return 5*(D1 - 2*D2)/mp.pi if k > 0 else 5*(2*D1 + D2)/(2*mp.pi)
    def mahler_range(self, k): return k >= 1 or k <= -12
    def mahler(self, k):
        return _jensen_quadratic(lambda X: X + 1, lambda X: X*X + (k + 3)*X + 2, lambda X: (X + 1)**2)


class Order6(Family):
    name = 'order6'
    def check(self, k):
        if k in (0, -1, 8): raise ValueError('k = 0, -1, 8 are singular')
    def curve(self, k):
        R = PolynomialRing(QQ, 'x,y,z'); x, y, z = R.gens(); J = Jacobian((z + x)*(z + y)*(x + y) - k*x*y*z)
        E = (J if hasattr(J, 'conductor') else EllipticCurve(J)).minimal_model(); T = E.torsion_subgroup()
        if not T.is_cyclic() or T.order() % 6: raise ValueError('torsion group %s is not cyclic of order divisible by 6' % (T.invariants(),))
        return E, T.gens()[0].element()*(T.order()//6)
    def eps(self, k, E): return QQ(abs(k))/2 if (1 <= k <= 7 or k % 8 == 0) else QQ(abs(k))
    def Mp(self, k, p): return _truncated(_franel, k, p)
    def mstar(self, k, E, P):
        q, z = _q_and_z(E, P, 4*mp.mp.dps + 40); return 3*abs(_Dq(q, z) + _Dq(q, z*z))/mp.pi
    def mahler_range(self, k): return k <= -2 or k >= 9
    def mahler(self, k):
        return _jensen_quadratic(lambda X: 1 + X, lambda X: X*X + (2 - k)*X + 1, lambda X: X*(1 + X))


class Order3(Family):
    name = 'order3'
    def check(self, k):
        if k == 3: raise ValueError('k = 3 is singular')
        if k == 0: raise ValueError('k = 0: the finite sum is not defined')
    def curve(self, k):
        C = EllipticCurve([k, 0, 1, 0, 0]); E = C.minimal_model(); return E, C.isomorphism_to(E)(C(0, 0))
    def eps(self, k, E): return QQ(_real_components(E)*abs(k))
    def Mp(self, k, p):
        return _truncated(lambda n: factorial(n)//factorial(n//3)**3 if n % 3 == 0 else 0, k, p)
    def mstar(self, k, E, P):
        q, z = _q_and_z(E, P, 4*mp.mp.dps + 40); return 9*abs(_Dq(q, z))/mp.pi
    def mahler_range(self, k): return abs(k) >= 4
    def mahler(self, k):                                    # this is delta * m(x^3 + y^3 + 1 - kxy)
        return _real_components(EllipticCurve([k, 0, 1, 0, 0]))*self._hesse(k)
    @staticmethod
    def _hesse(k):
        s = mp.log(abs(k)); term = mp.mpf(1); k3 = mp.mpf(k)**3
        for n in range(1, 100000):
            term *= mp.mpf((3*n)*(3*n - 1)*(3*n - 2))/(n**3)/k3; s -= term/(3*n)
            if abs(term) < mp.mpf(10)**(-mp.mp.dps - 3): break
        return s


class Hesse(Order3):
    """m(x^3 + y^3 + 1 - kxy) / L'(E,0), |k| >= 4:  the order-3 number divided by the number of real components."""
    name = 'hesse'
    def check(self, k):
        if abs(k) < 4: raise ValueError('the Mahler measure formula needs |k| >= 4')
    def factor(self, k, E): return QQ(1)/_real_components(E)
    def mahler(self, k): return self._hesse(k)
    def mstar(self, k, E, P): return Order3.mstar(self, k, E, P)/_real_components(E)


class Order7(Family):
    name = 'order7'
    def check(self, d):
        if d in (0, 1): raise ValueError('d = 0, 1 are singular')
    def curve(self, d):
        d = ZZ(d); C = EllipticCurve([1 + d - d*d, d*d - d**3, d*d - d**3, 0, 0]); E = C.minimal_model(); return E, C.isomorphism_to(E)(C(0, 0))
    def eps(self, d, E): return QQ(_real_components(E))*ZZ(d)**2/2
    def bad(self, d, p): return (ZZ(d)*_R7(1/QQ(d)).denominator()) % p == 0
    def Mp(self, d, p):
        F = GF(p); di = 1/F(d); co = _N7(p); return F(_R7(1/QQ(d)))*_fermat_quotient(d, p) + sum(co[m]*di**m for m in range(len(co)))
    def mstar(self, d, E, P):
        q, z = _q_and_z(E, P, 4*mp.mp.dps + 40); return 7*abs(3*_Dq(q, z) - 5*_Dq(q, z*z) + 5*_Dq(q, z**3))/mp.pi


FAMILIES = {f.name: f for f in (BoydFamily(), Order4(), Order5(), Order6(), Order3(), Hesse(), Order7())}
