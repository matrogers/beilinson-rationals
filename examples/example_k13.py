"""r_13 for Boyd's family k + x + 1/x + y + 1/y, in two independent ways."""
from beilinson_rationals import predict, numeric

# from the congruence: finite arithmetic only
r, primes = predict('boyd', 13, details=True)
print('predicted r_13 =', r)
print('primes used    =', primes)

# from the regulator (elliptic dilogarithm) and from the Mahler measure, divided by L'(E_13, 0)
reg = numeric('boyd', 13, details=True)
mah = numeric('boyd', 13, source='mahler', details=True)
print('conductor      =', reg['conductor'])
print("regulator/L'   =", reg['ratio'])
print("Mahler/L'      =", mah['ratio'])
print('recognised     =', reg['rational'])
