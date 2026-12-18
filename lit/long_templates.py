"""Numerical test of the template exclusions of W. Long, arXiv:2612.26604, Appendices I-Q (numerical, not a proof).
Each row of long_templates.json says: for all X, Y, Z in [0, 1] and all letters satisfying the constraints,
the listed points of that cube (Appendix F; pattern 6 renamed as in Appendix M) do not fit in a cube of side < 1.
CMA-ES minimizes width + 20 * (constraint violation) over X, Y, Z, the letters and the rotation; a result with
zero violation and width < 1 would contradict the row.  Also the four 'six' families of Appendix P.
Usage: python3 lit/long_templates.py [group ...]   (all groups take some minutes on one core)"""
import re, sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cma
from long_widths import width
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'long_templates.json'), encoding='utf-8'))
def conv(e):
    e = e.replace('\u2212', '-').strip()
    e = re.sub(r'([XYZ]) 2', r'\1^2', e).replace(' ', '')
    out = ''
    for ch in e:
        if out and (ch.isalpha() or ch == '(') and (out[-1].isalnum() or out[-1] == ')'): out += '*'
        out += ch
    return out.replace('^', '**')
def parse_cons(s):
    s = re.sub(r'(\w) \u2208 \[([^,\]]*),([^\]]*)\]', lambda m: '%s \u2265 %s, %s \u2264 %s' % (m.group(1), m.group(2), m.group(1), m.group(3)), s)
    cons, pend = [], []
    for it in [x.strip() for x in s.split(',') if x.strip()]:
        if re.fullmatch(r'[a-z]', it): pend.append(it); continue
        parts = re.split(r'\s*(\u2264|\u2265|=)\s*', it)
        if len(parts) == 5:
            for v in pend + [parts[0], parts[2]]: cons.append((v, '=', conv(parts[4])))
        else:
            for v in pend + [parts[0]]: cons.append((conv(v), parts[1], conv(parts[2])))
        pend = []
    return cons
def make(pts, cons):
    toks = pts.split(); letters = sorted(set(c for t in toks for c in t if c.isalpha()))
    subs = {}; pen = []
    for l, op, r in cons:
        if op == '=' and re.fullmatch(r'[a-z]', l) and not re.search(r'[a-z]', r): subs[l] = r
        else: pen.append((l, op, r))
    free = [l for l in letters if l not in subs]
    free += sorted(set(c for l, op, r in pen for c in l + r if c.islower() and c not in letters and c not in subs))
    def f(z):
        env = dict(zip('XYZ', 1 / (1 + np.exp(-z[:3]))))
        for i, l in enumerate(free): env[l] = 1 / (1 + np.exp(-z[3 + i]))
        for l, r in subs.items(): env[l] = eval(r, {}, env)
        p = sum(max(0, -env[v]) + max(0, env[v] - 1) for v in letters)
        for l, op, r in pen:
            a, b = eval(l, {}, env), eval(r, {}, env)
            p += max(0, a - b) if op == '\u2264' else max(0, b - a) if op == '\u2265' else abs(a - b)
        P = np.array([[env[c] if c.isalpha() else float(c) for c in t] for t in toks])
        w = width(P, z[3 + len(free):]); return w + 20 * p, p, w
    return f, 3 + len(free)
def search(f, n, rng, nrest=6):
    best = (9, 9, 9)
    for r in range(nrest):
        x0 = np.concatenate([rng.normal(0, 1.5, n), rng.normal(0, [1e-3, 0.05, 0.3, 1.0][r % 4], 3)])
        es = cma.CMAEvolutionStrategy(x0, 0.5, {'verbose': -9, 'maxfevals': 12000, 'seed': int(rng.integers(1 << 30))})
        es.optimize(lambda z: f(z)[0]); v = f(es.result.xbest)
        if v[0] < best[0]: best = v
    return best
Fq = lambda x: (1 - x) / (1 + x); Gq = lambda x: 2 * x / (1 + x); sg = lambda v: 1 / (1 + np.exp(-v))
def six1(z):
    b, c, d = np.exp(z[:3]) / np.exp(z[:3]).sum(); return np.array([(1,0,0),(1,0,1),(b,0,0),(c,0,1),(d,1,0),(1,.5,1)])
def six2(z):
    a, c, f, _ = np.exp(z[:4]) / np.exp(z[:4]).sum(); return np.array([(1,1,1),(a,0,0),(c,0,1),(a+c+f,0,1),(f,1,1),(1,1,.5)])
def six35(z):
    s, t = sg(z[0]), sg(z[1]); c = Gq(s) + (1 - Gq(s)) * sg(z[2]); d = Fq(s * t) * sg(z[3])
    return np.array([(0,1,1),(1,1,1),(s*t,0,1),(c,0,1),(d,1,0),(1-s,1,0)])
def six621(z):
    b, g = sg(z[0]), sg(z[1]); d = Fq(b) * sg(z[2]); h = Gq(1 - g) + (1 - Gq(1 - g)) * sg(z[3])
    return np.array([(1,0,0),(1,1,0),(b,0,1),(d,1,0),(0,1,g),(1,0,h)])
if __name__ == '__main__':
    only = sys.argv[1:]; rng = np.random.default_rng(0)
    for g, rows in D['templates'].items():
        if only and g not in only: continue
        for row in rows:
            f, n = make(D['lists'][g][row['cube']], parse_cons(row['constraints']))
            obj, pen, w = search(f, n, rng)
            flag = '  <-- fits?' if (w < 1 - 1e-6 and pen < 1e-9) else ''
            print('%-9s %2d %s violation %.1e width %.7f%s' % (g, row['no'], row['cube'], pen, w, flag), flush=True)
    if not only or 'six' in only:
        for name, gen in [('six 1', six1), ('six 2', six2), ('six 3-5', six35), ('six 6-21', six621)]:
            best = 9
            for r in range(12):
                x0 = np.concatenate([rng.normal(0, 1.5, 4), rng.normal(0, [1e-3, 0.05, 0.3, 1][r % 4], 3)])
                es = cma.CMAEvolutionStrategy(x0, 0.5, {'verbose': -9, 'maxfevals': 15000, 'seed': int(rng.integers(1 << 30))})
                es.optimize(lambda z: width(gen(z[:4]), z[4:])); best = min(best, es.result.fbest)
            print('%-9s width %.7f' % (name, best), flush=True)
