"""Elliptic dilogarithms, period data and numerical Mahler measures (floating point, mpmath)."""
import mpmath as mp

def _bloch_wigner(w):
    return mp.im(mp.polylog(2, w)) + mp.arg(1 - w)*mp.log(abs(w))


def _Dq(q, w):
    s = _bloch_wigner(w); tol = mp.mpf(10)**(-mp.mp.dps - 4)
    for n in range(1, 100000):
        qn = q**n
        if abs(qn) < tol:
            break
        s += _bloch_wigner(w*qn) - _bloch_wigner(qn/w)
    return s


def _q_and_z(E, P, prec):
    """q = e^(2 pi i tau) for the period lattice (1, tau) of E, and z = e^(2 pi i u) for the point P."""
    L = E.period_lattice(); w1, w2 = L.basis(prec=prec); tau = w2/w1
    if tau.imag() < 0:
        tau = -tau
    q = mp.exp(2j*mp.pi*mp.mpc(str(tau.real()), str(tau.imag())))
    if P is None:
        return q, None
    u = L.elliptic_logarithm(P, prec=prec)/w1
    return q, mp.exp(2j*mp.pi*mp.mpc(str(u.real()), str(u.imag())))


def _real_components(E):
    return 2 if E.discriminant() > 0 else 1


def _jensen_quadratic(A, B, C):
    """Mahler measure of A(x) y^2 + B(x) y + C(x) by Jensen's formula in y and numerical integration in x."""
    def f(th):
        X = mp.exp(1j*th); a, b, c = A(X), B(X), C(X); d = mp.sqrt(b*b - 4*a*c)
        return mp.log(abs(a)) + sum(mp.log(abs(yy)) for yy in ((-b + d)/(2*a), (-b - d)/(2*a)) if abs(yy) > 1)
    pts = mp.linspace(0, mp.pi, 97); pts[-1] = mp.pi - mp.mpf(10)**(-12)
    return mp.quad(f, pts)/mp.pi
