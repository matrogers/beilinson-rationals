"""Fill in Cremona labels and the hesse table, and write TABLES.md from tables/*.csv."""
import csv, os
from sage.all import QQ, ZZ
import beilinson_rationals as br
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T = os.path.join(ROOT, 'tables')
TITLE = {'boyd': ('Boyd: `k + x + 1/x + y + 1/y`', 'k', "m(P_k) / L'(E_k,0)"),
         'order4': ('Order 4: `y² = x³ + t(t−8)x² + 16t²x`', 't', "(4/π)|D(P)| / L'(E,0);  Bloch–Grayson's number is r/4"),
         'order5': ('Order 5: `(x+y+1)(x+1)(y+1) + kxy`', 'k', "m*_k / L'(E,0)"),
         'order6': ('Order 6: `(1+x)(1+y)(x+y) − kxy`', 'k', "(3/π)|D(P)+D(2P)| / L'(E,0)"),
         'order3': ('Order 3: `y² + kxy + y = x³`', 'k', "(9/π)|D(P)| / L'(E,0)"),
         'hesse': ('Hesse: `x³ + y³ + 1 − kxy`', 'k', "m(x³+y³+1−kxy) / L'(E,0), |k| ≥ 4"),
         'order7': ('Order 7: `y² + (1+d−d²)xy + (d²−d³)y = x³ + (d²−d³)x²`', 'd', "(7/π)|3D(P) − 5D(2P) + 5D(3P)| / L'(E,0)")}
def read(f):
    return list(csv.DictReader(open(os.path.join(T, f + '.csv'))))
def write(f, rows):
    with open(os.path.join(T, f + '.csv'), 'w', newline='') as h:
        w = csv.DictWriter(h, ['parameter', 'conductor', 'curve', 'root_number', 'r']); w.writeheader(); w.writerows(rows)
def label(fam, a):
    try: return br.FAMILIES[fam].curve(ZZ(a))[0].cremona_label()
    except Exception: return ''
for fam in ('boyd', 'order4', 'order5', 'order6', 'order3', 'order7'):
    rows = read(fam)
    for r in rows:
        r['curve'] = r['curve'] or label(fam, int(r['parameter']))
        r['root_number'] = str(br.FAMILIES[fam].curve(ZZ(int(r['parameter'])))[0].root_number())
    write(fam, rows)
hes = []
for r in read('order3'):
    k = int(r['parameter'])
    if abs(k) >= 4:
        E = br.FAMILIES['order3'].curve(ZZ(k))[0]; delta = 2 if E.discriminant() > 0 else 1
        hes.append(dict(r, r=str(QQ(r['r'])/delta)))
write('hesse', hes)
out = ['# Reference tables', '',
       'Rational numbers `r` for every parameter covered in the paper. Each value was recognised from a floating point',
       "ratio regulator / L'(E,0) (15–20 digits) and agrees with the value predicted by the congruences.",
       'They are numerical/conjectural values, not theorems, except where an identity has been proved in the literature.',
       'The same data are in `tables/*.csv`; `python scripts/validate_tables.py` rechecks every row.', '',
       'A blank curve means the conductor is beyond the Cremona database shipped with Sage.', '',
       "**Sign convention.** Here `L'(E,0)` means the positive number `N·L(E,2)/(4π²)`, so every `r` is positive. The true",
       "derivative is `w·N·L(E,2)/(4π²)` with `w` the root number, so Boyd's rational number is `w·r`: negative exactly in",
       'the rows with `w = −1`.', '']
for fam in ('boyd', 'order4', 'order5', 'order6', 'order3', 'hesse', 'order7'):
    title, par, what = TITLE[fam]; rows = read(fam)
    out += ['## ' + title, '', '`r` = ' + what + '. %d rows.' % len(rows), '', '| %s | conductor | curve | w | r |' % par, '|---:|---:|:---|---:|:---|']
    out += ['| %s | %s | %s | %s | %s |' % (r['parameter'], r['conductor'], r['curve'], r['root_number'].replace('-', '−'), r['r']) for r in rows] + ['']
open(os.path.join(ROOT, 'TABLES.md'), 'w').write('\n'.join(out))
print('wrote TABLES.md,', sum(len(read(f)) for f in TITLE), 'rows')
