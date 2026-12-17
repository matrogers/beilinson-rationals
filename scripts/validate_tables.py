"""Validate the package against every row of the reference tables in tables/*.csv.

For each row (family, parameter, conductor, r) this checks
  * the conductor and the root number of the curve,
  * predict(family, parameter) == r                      (congruences; always)
  * numeric(family, parameter) == r                      (regulator / L'(E,0); with --numeric)
  * Mahler measure / L'(E,0) agrees with r to 6 digits   (with --numeric, where the Mahler measure applies)

Usage:
    python scripts/validate_tables.py                    # all families, predictions only
    python scripts/validate_tables.py --numeric          # also the floating point route (slower)
    python scripts/validate_tables.py boyd order7 -j 4   # selected families, 4 processes
    python scripts/validate_tables.py --max-conductor 100000

Prints one line per row, a summary per family, then PASS or FAIL; the exit status is nonzero on failure.
"""
import argparse
import csv
import os
import sys
import time
from multiprocessing import Pool

TABLES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'tables')


def load(family):
    with open(os.path.join(TABLES, family + '.csv')) as f:
        return [(family, int(r['parameter']), int(r['conductor']), r['r'], int(r['root_number'])) for r in csv.DictReader(f)]


def check(job):
    family, a, N, r, w, do_numeric = job
    from sage.all import QQ, ZZ
    import beilinson_rationals as br
    t0 = time.time(); notes = []; ok = True
    try:
        E, _ = br.FAMILIES[family].curve(ZZ(a))
        if ZZ(E.conductor()) != N:
            ok = False; notes.append('conductor %s != table %s' % (E.conductor(), N))
        if E.root_number() != w:
            ok = False; notes.append('root number %s != table %s' % (E.root_number(), w))
        p = br.predict(family, a)
        if p != QQ(r):
            ok = False; notes.append('predict gives %s' % p)
        if do_numeric:
            d = br.numeric(family, a, details=True)
            if d['rational'] != QQ(r) or d['error'] > 1e-10:
                ok = False; notes.append('numeric gives %s (distance %.1e)' % (d['rational'], d['error']))
            if br.FAMILIES[family].mahler_range(ZZ(a)):
                m = br.numeric(family, a, source='mahler', digits=12, details=True)
                if abs(float(m['ratio']) - float(QQ(r))) > 1e-6*max(1.0, abs(float(QQ(r)))):
                    ok = False; notes.append('Mahler/L\' = %.10g' % float(m['ratio']))
    except Exception as exc:  # report, do not hide
        ok = False; notes.append('%s: %s' % (type(exc).__name__, exc))
    return family, a, N, r, ok, '; '.join(notes), time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    all_families = sorted(f[:-4] for f in os.listdir(TABLES) if f.endswith('.csv'))
    ap.add_argument('families', nargs='*', default=all_families, help='default: all of %s' % ', '.join(all_families))
    ap.add_argument('--numeric', action='store_true', help="also check regulator/L' and Mahler/L' in floating point")
    ap.add_argument('--max-conductor', type=int, default=None, help='skip rows with larger conductor (they are counted as skipped)')
    ap.add_argument('-j', '--jobs', type=int, default=2)
    args = ap.parse_args()
    jobs = []; skipped = 0
    for fam in args.families:
        for row in load(fam):
            if args.max_conductor and row[2] > args.max_conductor:
                skipped += 1; continue
            jobs.append(row + (args.numeric,))
    stats = {}; bad = []
    with Pool(args.jobs) as pool:
        for family, a, N, r, ok, notes, dt in pool.imap(check, jobs):
            s = stats.setdefault(family, [0, 0]); s[0] += 1; s[1] += ok
            if not ok:
                bad.append((family, a))
            print('%-7s %5d  N = %-8d r = %-8s %s  (%.1f s)%s' % (family, a, N, r, 'ok' if ok else 'MISMATCH', dt, '  ' + notes if notes else ''), flush=True)
    print()
    for fam in args.families:
        if fam in stats:
            print('%-7s %3d rows, %3d ok' % (fam, stats[fam][0], stats[fam][1]))
    if skipped:
        print('skipped %d rows with conductor above %d' % (skipped, args.max_conductor))
    print('checks: predictions%s' % (" + regulator/L' + Mahler/L'" if args.numeric else ''))
    if bad:
        print('mismatches: %s' % bad)
    print('PASS' if not bad and jobs else 'FAIL')
    return 0 if not bad and jobs else 1


if __name__ == '__main__':
    sys.exit(main())
