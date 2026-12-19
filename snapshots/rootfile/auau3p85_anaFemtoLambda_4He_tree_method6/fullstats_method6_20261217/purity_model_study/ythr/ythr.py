"""Fit-free He4 yLab threshold scan: signal-window CF (Method 6 equivalent), norm 0.4-0.5, 0.02 GeV/c bins,
23-period jackknife. Inputs dump_<cut>.txt from DumpYThr.C. Writes ythr.json and cf_<cut>_<group>_<sel>.tsv."""
import json, math, sys
YEDGE = [-1.0 + 0.125 * i for i in range(9)]
# selections: cumulative yLab < thr (iy 0 = underflow), and single slices
# He4 yLab bins of 0.125 from -1 (iy 1..8); iy 0 = underflow; overflow (yLab >= 0) is empty
SEL = {'lt-0.500': list(range(0, 5)), 'lt-0.375': list(range(0, 6)), 'lt-0.250': list(range(0, 7)),
       'lt-0.125': list(range(0, 8)), 'all': list(range(0, 10)),
       'sl-0.500_-0.375': [5], 'sl-0.375_-0.250': [6], 'sl-0.250_-0.125': [7], 'sl-0.125_+0.000': [8],
       'ge-0.500': [5, 6, 7, 8, 9],
       'sl_lt-0.750': [0, 1, 2], 'sl-0.750_-0.625': [3], 'sl-0.625_-0.500': [4]}
REB = 4; NB = 50; W = 0.02
def load(cut):
    d = {}
    for line in open('dump_%s.txt' % cut):
        t = line.split(); p, se, reg, g, iy = int(t[0]), t[1], t[2], t[3], int(t[4])
        v = [float(x) for x in t[5:]]
        d[(p, se, reg, g, iy)] = [sum(v[REB * i:REB * i + REB]) for i in range(NB)]
    return d
def addv(a, b, s=1.0): return [x + s * y for x, y in zip(a, b)]
def spec(d, se, regs, g, ys, omit=None):
    out = [0.0] * NB
    for p in range(23):
        if p == omit: continue
        for r in regs:
            for iy in ys: out = addv(out, d[(p, se, r, g, iy)])
    return out
def win(lo, hi): return [i for i in range(NB) if lo - 1e-9 <= i * W and (i + 1) * W <= hi + 1e-9]
NORM = win(0.4, 0.5)
def cf(se, me):
    k = sum(me[i] for i in NORM) / sum(se[i] for i in NORM)
    c = [k * s / m if m > 0 else 0.0 for s, m in zip(se, me)]
    e = [ci * math.sqrt(1 / s + 1 / m) if s > 0 and m > 0 else 0.0 for ci, s, m in zip(c, se, me)]
    return c, e, k
def obs(se, me):
    c, e, k = cf(se, me)
    def R(lo, hi):
        ii = win(lo, hi); return k * sum(se[i] for i in ii) / sum(me[i] for i in ii)
    ii = win(0.5, 1.0); x = [(i + 0.5) * W for i in ii]; y = [c[i] for i in ii]; w = [1 / e[i] ** 2 for i in ii]
    S = sum(w); Sx = sum(a * b for a, b in zip(w, x)); Sy = sum(a * b for a, b in zip(w, y))
    Sxx = sum(a * b * b for a, b in zip(w, x)); Sxy = sum(a * b * c_ for a, b, c_ in zip(w, x, y))
    slope = (S * Sxy - Sx * Sy) / (S * Sxx - Sx * Sx)
    return {'R0010': R(0, 0.10), 'R0004': R(0, 0.04), 'R1030': R(0.10, 0.30), 'R6010': R(0.6, 1.0),
            'R8010': R(0.8, 1.0), 'slope': slope, 'NSE0010': sum(se[i] for i in win(0, 0.10)),
            'NSE': sum(se), 'NME0010': sum(me[i] for i in win(0, 0.10))}
def jk(fn):
    full = fn(None); reps = [fn(p) for p in range(23)]; out = {}
    for key in full:
        m = sum(r[key] for r in reps) / 23
        out[key] = (full[key], math.sqrt(22 / 23 * sum((r[key] - m) ** 2 for r in reps)))
    return out
res = {}
for cut in ('tight', 'moderate'):
    d = load(cut)
    for g in ('c00_60', 'c00_20', 'c20_60'):
        for s, ys in SEL.items():
            for regname, regs in (('sig', ['signal']), ('sb', ['leftSB', 'rightSB'])):
                f = lambda om: obs(spec(d, 'SE', regs, g, ys, om), spec(d, 'ME', regs, g, ys, om))
                res['%s|%s|%s|%s' % (cut, g, s, regname)] = jk(f)
                if regname == 'sig':
                    se = spec(d, 'SE', regs, g, ys); me = spec(d, 'ME', regs, g, ys); c, e, k = cf(se, me)
                    # jackknife per-bin errors
                    reps = [cf(spec(d, 'SE', regs, g, ys, p), spec(d, 'ME', regs, g, ys, p))[0] for p in range(23)]
                    with open('cf_%s_%s_%s.tsv' % (cut, g, s), 'w') as fo:
                        for i in range(NB):
                            m = sum(r[i] for r in reps) / 23
                            ej = math.sqrt(22 / 23 * sum((r[i] - m) ** 2 for r in reps))
                            fo.write('%.3f %.6f %.6f %.6f %d\n' % ((i + 0.5) * W, c[i], ej, e[i], se[i]))
json.dump(res, open('ythr.json', 'w'), indent=1)
for cut in ('tight', 'moderate'):
  for g in ('c00_60', 'c00_20', 'c20_60'):
    print('\n== %s %s  (signal window; jackknife errors)' % (cut, g))
    print('%-16s %9s %15s %15s %15s %16s | sb R1030' % ('sel', 'NSE0-0.1', 'R[0,0.1)', 'R[0.1,0.3)', 'R[0.6,1.0)', 'slope0.5-1'))
    for s in SEL:
        r = res['%s|%s|%s|sig' % (cut, g, s)]; b = res['%s|%s|%s|sb' % (cut, g, s)]
        f = lambda k: '%.3f±%.3f' % r[k]
        print('%-16s %9.0f %15s %15s %15s %16s | %.3f±%.3f' % (s, r['NSE0010'][0], f('R0010'), f('R1030'), f('R6010'), f('slope'), *b['R1030']))
