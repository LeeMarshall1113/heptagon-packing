"""Make the preregistered tampered chart files (must-fail controls). Usage: python hept_v12_make_controls.py <charts.json> <outdir>"""
import json, sys, os, copy
src, out = sys.argv[1], sys.argv[2]
D = json.load(open(src))
okidx = [i for i, r in enumerate(D) if r['ok']]
print('raw charts', len(D), 'ok', len(okidx))

def dump(name, X):
    p = os.path.join(out, name); json.dump(X, open(p, 'w')); print('wrote', p)

# C1 glue: every rho scaled by 0.85 (worst G ratio 0.8744 > 0.85, so at least the worst pair must fail G)
X = copy.deepcopy(D)
for r in X: r['rho'] = r['rho']*0.85
dump('C1_rho085.json', X)

# C2a recheck (E'): ok-chart 992, off raised by 2x its (E') slack (float estimate) + 1e-15
X = copy.deepcopy(D); r = X[okidx[992]]
slack = (1 - r['q'])*r['rho']*(1 + 5e-10) - r['eta'] - r['off']
r['off'] = r['off'] + 2*max(slack, 0.0) + 1e-15
print('C2a chart 992 float slack', slack, 'new off', r['off'])
dump('C2a_off992.json', X)

# C2b recheck (K'): ok-chart 5, one J entry interval widened by 1e-3 (Jhi[0][0] += 1e-3)
X = copy.deepcopy(D); r = X[okidx[5]]
r['Jhi'][0][0] = r['Jhi'][0][0] + 1e-3
dump('C2b_Jwide5.json', X)

# C3a indep (E): ok-chart 992, eta raised by 2 x 2.52186591759e-14 (its logged E margin)
X = copy.deepcopy(D); r = X[okidx[992]]
r['eta'] = r['eta'] + 2*2.52186591759e-14
dump('C3a_eta992.json', X)

# C3b indep (G/E): ok-chart 0 rho scaled by 0.5
X = copy.deepcopy(D); r = X[okidx[0]]
r['rho'] = r['rho']*0.5
dump('C3b_rho0half.json', X)
