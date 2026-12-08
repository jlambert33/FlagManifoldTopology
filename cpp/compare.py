"""Compare flag_poincare output with the Sage results in ../results/*.txt.

Usage:  python3 compare.py [E_7 B_7 ...]      (default: all files)
        BIN=./flag_poincare EXTRA=--both python3 compare.py E_6
"""
import re, sys, subprocess, time
import sympy as sp

t = sp.Symbol('t')

def qfact(n, x):
    p = 1
    for k in range(1, n + 1):
        p *= sum(x**j for j in range(k))
    return p

def qmult(n, m, x):
    p = qfact(n, x)
    for i in m:
        p = sp.cancel(p / qfact(i, x))
    return p

def parse_poly(s):
    # ((n,[a, b],t^k))  -> qmultinomial
    def rep(mo):
        n = int(mo.group(1)); m = [int(x) for x in mo.group(2).split(',')]; k = int(mo.group(3))
        return '(' + str(sp.expand(qmult(n, m, t**k))) + ')'
    s = re.sub(r'\(\((\d+),\[([\d, ]+)\],t\^(\d+)\)\)', rep, s)
    s = s.replace('^', '**')
    return sp.Poly(sp.expand(sp.sympify(s, locals={'t': t})), t)

def read_results(path):
    rows = {}
    lines = open(path).read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith('---'))
    for l in lines[i + 1:]:
        if not l.strip():
            continue
        m = re.match(r'(\[[\d, ]*\])\s{2,}(.+?)\s{2,}(True|False.*)$', l)
        if not m:
            m = re.match(r'(\[[\d, ]*\])\s{2,}(.+?)\s*$', l)
        theta = m.group(1)
        rows[theta] = parse_poly(m.group(2).strip())
    return rows

BIN = __import__('os').environ.get('BIN','./flag_poincare')
def run(T, r):
    t0 = time.time()
    out = subprocess.run([BIN, T, str(r), '2147483647', 'all'] + __import__('os').environ.get('EXTRA','').split(), capture_output=True, text=True)
    el = time.time() - t0
    res = {}
    for l in out.stdout.splitlines():
        theta, b = l.split('\t')
        d = {}
        for tok in b.split():
            k, v = tok.split(':'); d[int(k)] = int(v)
        res[theta] = sp.Poly(sum(v * t**k for k, v in d.items()), t)
    return res, el, out.stderr.strip().splitlines()

if __name__ == '__main__':
    import glob, os
    files = sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', '*.txt')))
    only = sys.argv[1:]
    for f in files:
        name = os.path.basename(f)[:-4]
        T, r = name.split('_')
        if only and name not in only:
            continue
        ref = read_results(f)
        mine, el, log = run(T, int(r))
        bad = [th for th in ref if th not in mine or ref[th] != mine[th]]
        print(f'{name:5s} thetas={len(ref):4d}  mismatches={len(bad):3d}  time={el:7.2f}s   | {log[1] if len(log)>1 else ""}', flush=True)
        for th in bad[:5]:
            print('   ', th, ref[th].as_expr(), '|| mine:', mine.get(th).as_expr() if th in mine else None)
