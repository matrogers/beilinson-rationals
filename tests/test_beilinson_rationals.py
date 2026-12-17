"""Tests: the congruence prediction must agree with the numerical value, and with published values."""
import pytest
from sage.all import QQ, binomial

import beilinson_rationals as bp

# r_k = m(P_k)/L'(E_k,0) for k + x + 1/x + y + 1/y (Boyd 1998 and later numerical work); negative when the root number is -1
BOYD = {1: '1', 2: '1', 3: '2', 5: '6', 6: '1/2', 7: '1/2', 8: '4', 9: '1/2', 10: '-1/8', 12: '2', 13: '-1/4', 16: '11', 20: '1/2', 24: '1/8'}

SAMPLE = [('order4', -9, '5'), ('order4', -2, '3/2'), ('order4', 18, '5/2'), ('order4', 27, '3/4'),
          ('order5', -11, '25/2'), ('order5', -4, '1/2'), ('order5', 1, '7'), ('order5', 7, '-1'),
          ('order6', -8, '10'), ('order6', 2, '1/2'), ('order6', 7, '6'), ('order6', 16, '3'),
          ('order3', -6, '3'), ('order3', 2, '3'), ('order3', 5, '14'),
          ('hesse', 5, '7'), ('hesse', -8, '1'),
          ('order7', 2, '5'), ('order7', 3, '1'), ('order7', 6, '1/3'), ('order7', 8, '-2')]


def test_sequences():
    for n in range(12):
        assert bp.franel(n) == sum(binomial(n, j)**3 for j in range(n + 1))
        assert bp.apery(n) == sum(binomial(n, j)**2*binomial(n + j, j) for j in range(n + 1))
    assert bp.predict('boyd', 13) == QQ('-1/4') and bp.predict('boyd', 7) == QQ('1/2')      # root numbers -1, +1
    assert [bp.omega7(n) for n in range(6)] == [1, 3, 12, 59, 325, 1908]


@pytest.mark.parametrize('k,value', sorted(BOYD.items()))
def test_boyd_predict(k, value):
    assert bp.predict('boyd', k) == QQ(value)


@pytest.mark.parametrize('family,a,value', SAMPLE)
def test_predict(family, a, value):
    assert bp.predict(family, a) == QQ(value)


@pytest.mark.parametrize('family,a,value', SAMPLE[::3] + [('boyd', 7, '1/2'), ('boyd', 13, '-1/4')])
def test_numeric_agrees(family, a, value):
    d = bp.numeric(family, a, details=True)
    assert d['rational'] == QQ(value) and d['error'] < 1e-12


@pytest.mark.parametrize('family,a', [('boyd', 13), ('order5', 2), ('order6', 10), ('hesse', 5)])
def test_mahler_agrees(family, a):
    r = bp.predict(family, a)
    d = bp.numeric(family, a, source='mahler', digits=12, details=True)
    assert abs(float(d['ratio']) - float(r)) < 1e-6*max(1.0, abs(float(r)))


def test_errors():
    with pytest.raises(ValueError):
        bp.predict('boyd', 4)
    with pytest.raises(ValueError):
        bp.numeric('order5', -4, source='mahler')      # Mahler measure is not the regulator in the gap
    with pytest.raises(KeyError):
        bp.predict('nosuchfamily', 1)


@pytest.mark.slow
@pytest.mark.parametrize('family,a,value', [('boyd', 33, '-1/204'), ('boyd', 37, '-1/208'), ('order7', -6, '1/49'), ('order5', 30, '1/411')])
def test_large(family, a, value):
    assert bp.predict(family, a) == QQ(value)
