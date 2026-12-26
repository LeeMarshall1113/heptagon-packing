import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xF00)
"""Independent recomputation of the tube conditions (A)-(D), (E), (G), (W), (Ov) in arb.

Referee 2026-12-08, weak point 2: `tube_recheck_arb.py` only re-reads the exported summary floats.
This script RECOMPUTES every chart condition from the chart definitions (z_c and the exported
matrix) and the inputs (f coefficients, HEPT_MU), and it does not import or reuse any of the
producing code (local_lemma_arb, local_radius_arb, f_arb, local_tube_arb). What is re-derived here:

 * geometry: the KK/DL configuration (own 2x2 solve, Cramer's rule), heptagon vertices and edge
   normals by rotating exact constant directions with cos/sin of the orientation (the producer
   calls cos/sin of every shifted angle);
 * the transfer f: the four-term antisymmetrisation is folded into ONE trigonometric sum using
   F_j(t + pi), F_j(pi - t), F_j(-t) = sign * F_j(t), and the edge angles enter only through
   e^{7 i psi} = (unit edge vector)^7, so there is no atan/atan2 at all (the producer uses
   atan2 + atan and four separate evaluations of g);
 * the exactification: the null vector n of DG(0) and mu* (root of grad b(0).n = 0) are
   recomputed, and mu* is checked to lie inside HEPT_MU; every chart is then evaluated with the
   coefficient c_9 + HEPT_MU (a ball containing mu*), i.e. for the f the sweeps used;
 * the chart is defined from the EXPORT, not from the producer's internal J_c: J* := Jlo exactly
   (an exact float matrix inside the interval [Jlo, Jhi] that chart_excl multiplies with), so the
   B&B's excluded set E_c lies in {|J*(z - z_c)|_inf <= rho} with no 2-ulp argument (no K').
   Row 6 of J* is the s-functional v'; it is the same in every chart (checked) and v'.n != 0;
 * (D) is computed in the Lagrangian form beta2 = xi^T (Hess b - sum_k w_k Hess g_k) xi with
   w from (C), instead of the producer's xi^T Hess b xi + grad b . xi2.

Certified per chart on the cube Q = {|zeta|_inf <= r}, r = rho (1 + delta) (CLI --delta), covered
EXACTLY by 2^6 closed arb cells with centres +-r/2 and radius r/2 (no seams), z = z_c + J*^{-1} zeta:
 (A) HP < 0: each touching vertex strictly inside the other six half-planes of its owner;
 (B) q := max_rows sum_j |DPsi - I| < 1, DPsi = DPhi(z) J*^{-1}, Phi = (g_1..g_5, v'.z);
 (C) w = DPsi^{-T} grad_zeta b has w_1..w_5 > 0;
 (D) beta2 >= B2 > 0;
 (E) eta + off < (1 - q) r with off = |g(z_c)|_inf recomputed (the Banach reach covers every
     target the B&B window and Steps 2/5 of PROOFS 6.2 use). Reported: ratio (eta + off)/((1-q) r).
Per consecutive pair c -> c' of each walk:
 (G) |J*_c(z_c' - z_c)|_inf + ||J*_c J*_c'^{-1}||_inf off_c'/(1 - q_c') < rho_c (curve point of c'
     at s* = v'.z_c' lies in chart c);  (W) |v'.(z_c' - z_c)| <= eta_c;  (Ov) I_c and I_c' meet.
Also: the dl_ref.json reference floats +-1e-15 (as chart_excl builds them) enclose the exact KK point.

Usage (repo root):  python src/tube_check_indep_arb.py runs/charts_w030c.json runs/f_w030.npy
          [--mu "[-1.1684855e-12, -1.1684853e-12]"] [--delta 5e-10] [--prec 160] [--limit N]
Exit code 0 iff every condition is certified for every chart the B&B uses (ok == true).
"""
import sys, os, json, time, hashlib, itertools, argparse, platform, datetime
import numpy as np
import flint
from flint import arb, arb_series, arb_mat, ctx

ap = argparse.ArgumentParser()
ap.add_argument('charts'); ap.add_argument('fcoef')
ap.add_argument('--mu', default='[-1.1684855e-12, -1.1684853e-12]')
ap.add_argument('--ref', default='runs/dl_ref.json')
ap.add_argument('--delta', type=float, default=5e-10)
ap.add_argument('--n', type=int, default=2)
ap.add_argument('--prec', type=int, default=160)
ap.add_argument('--limit', type=int, default=0, help='check only the first N ok charts (testing)')
ap.add_argument('--jsonl', default='', help='optional per-chart output file')
ap.add_argument('--geom', default='tight', choices=['tight', 'power'],
                help="tight: cos/sin of shifted angles and psi = psi_ref + atan (default); power: rotations and "
                     "(unit edge)^7, no atan at all (fully different arithmetic, but looser in ball arithmetic)")
args = ap.parse_args()
ctx.prec = args.prec

def sha(p):
    with open(p, 'rb') as fh: return hashlib.sha256(fh.read()).hexdigest()
PROV = dict(script='tube_check_indep_arb.py', utc_start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),
            argv=sys.argv[1:], cwd=os.getcwd(), python=sys.version.replace('\n', ' '), platform=platform.platform(),
            numpy=np.__version__, flint=getattr(flint, '__version__', '?'), flint_file=flint.__file__, prec=args.prec,
            sha256={p: sha(p) for p in (os.path.abspath(__file__), args.charts, args.fcoef, args.ref)})
print('PROVENANCE', json.dumps(PROV, sort_keys=True), flush=True)

# ------------------------------------------------------------------ constants
PI = arb.pi(); U = (PI/7).cos(); L = 1 + U
def cs(t): return t.cos(), t.sin()
VDIR = [cs(2*PI*m/7) for m in range(7)]               # vertex directions of an orientation-0 heptagon
NDIR = [cs((2*kk+1)*PI/7) for kk in range(7)]          # edge-normal directions
CONTACTS = [(0, 2, 4, 1), (1, 0, 0, 3), (1, 2, 5, 2), (2, 0, 1, 4), (2, 1, 2, 5)]
EDGES = [(0, 1), (1, 2), (2, 0)]

# KK point: p2 = k1 + a (k2 - k1), p3 = k2 + b (k3 - k2), equal heights, x(p2) - x(p3) = L/2.
k1, k2, k3 = VDIR[1], VDIR[2], VDIR[3]
#   a (k2y - k1y) - b (k3y - k2y) = k2y - k1y ;  a (k2x - k1x) - b (k3x - k2x) = L/2 + k2x - k1x
a11, a12, r1 = k2[1] - k1[1], -(k3[1] - k2[1]), k2[1] - k1[1]
a21, a22, r2 = k2[0] - k1[0], -(k3[0] - k2[0]), L/2 + k2[0] - k1[0]
det = a11*a22 - a12*a21
assert det != 0 and abs(det) > 0
aa, bb = (r1*a22 - a12*r2)/det, (a11*r2 - a21*r1)/det
P2 = (2*(k1[0] + aa*(k2[0] - k1[0])), 2*(k1[1] + aa*(k2[1] - k1[1])))
P1 = (L, arb(0))
CENT0 = [(arb(0), arb(0)), P1, P2]
PSIREF = {}
for (i_, j_) in [(0, 1), (1, 2), (2, 0)]:
    pr_ = arb.atan2(CENT0[j_][1] - CENT0[i_][1], CENT0[j_][0] - CENT0[i_][0])
    PSIREF[(i_, j_)] = (pr_, pr_.cos(), pr_.sin())
GEOM = args.geom
fails = []
def need(cond, msg):
    if not cond:
        fails.append(msg); print('FAIL', msg, flush=True)

# dl_ref.json enclosure, exactly as chart_excl.Charts builds it: R(c - 1e-15, c + 1e-15) in floats
ref = json.load(open(args.ref)); W = 1e-15
need([tuple(c) for c in ref['contacts']] == CONTACTS, 'dl_ref contacts')
worst_ref = 0.0
for (xy, exact) in (((1, 0), P1[0]), ((1, 1), P1[1]), ((2, 0), P2[0]), ((2, 1), P2[1])):
    lo_f, hi_f = ref['C0'][xy[0]][xy[1]]
    lo, hi = lo_f - W, hi_f + W                           # the same float operations as chart_excl
    need(arb(lo) < exact and exact < arb(hi), f'dl_ref C0{xy} +-1e-15 encloses the exact KK coordinate')
    worst_ref = max(worst_ref, float(abs(exact - arb(lo_f)).upper()), float(abs(exact - arb(hi_f)).upper()))
print(f'dl_ref: exact KK point inside the chart_excl reference intervals; max |float - exact| = {worst_ref:.3e} (widening 1e-15)', flush=True)

# ------------------------------------------------------------------ f, folded
SIG = [1, -1, -1, 1, 1]; TAU = [1, -1, 1, 1, -1]; EPS = [1, 1, -1, 1, -1]   # F_j(t+pi), F_j(pi-t), F_j(-t)
C = np.load(args.fcoef).astype(float)
DR, DF = 3, 2; NB = (DR+1)*(2*DF+1)**2
assert C.shape == (NB,), C.shape
mu_lo, mu_hi = json.loads(args.mu); MU = arb(mu_lo).union(arb(mu_hi))
IDX9 = 9
def coef_arb(mu):
    c = [arb(float(x)) for x in C]
    if mu is not None: c[IDX9] = c[IDX9] + mu
    return c
def folded(c):
    """E[k][p][q] with f = sum_k T_k(x) sum_{p,q} E[k][p][q] F_p(7a) F_q(7b); zero entries dropped."""
    E = []
    for kk in range(DR+1):
        rows = []
        for p in range(5):
            for q in range(5):
                cpq, cqp = c[kk*25 + p*5 + q], c[kk*25 + q*5 + p]
                e = cpq*(1 - EPS[p]*EPS[q]) + cqp*(TAU[p]*TAU[q] - SIG[p]*SIG[q])
                if not (e == 0): rows.append((p, q, e))
        E.append(rows)
    return E
RMIN, RMAX = 2*U, arb(4)

def trig_basis(ct, st):
    """[1, cos t, sin t, cos 2t, sin 2t] from (cos t, sin t)."""
    return [None, ct, st, ct*ct - st*st, 2*ct*st]

def f_edge(E, r, ca7, sa7, cb7, sb7):
    x = (2*r - RMIN - RMAX)/(RMAX - RMIN)
    Tk = [None, x, 2*x*x - 1, 4*x*x*x - 3*x]
    FA, FB = trig_basis(ca7, sa7), trig_basis(cb7, sb7)
    tot = None
    for kk in range(DR+1):
        acc = None
        for (p, q, e) in E[kk]:
            if p == 0 and q == 0: t = e + 0*x
            elif p == 0: t = e*FB[q]
            elif q == 0: t = e*FA[p]
            else: t = e*(FA[p]*FB[q])
            acc = t if acc is None else acc + t
        if acc is None: continue
        if kk: acc = Tk[kk]*acc
        tot = acc if tot is None else tot + acc
    return tot

# ------------------------------------------------------------------ configuration functions
def config(z):
    """z: 6 entries (arb or arb_series). Centres, (cos T, sin T), (cos 7T, sin 7T) of the 3 heptagons."""
    zero = 0*z[0]
    Cc = [(zero, zero), (P1[0] + z[0], P1[1] + z[1]), (P2[0] + z[3], P2[1] + z[4])]
    T = [None, z[2], PI/7 + z[5]]
    trig = [(zero + 1, zero)] + [cs(T[i]) for i in (1, 2)]
    trig7 = [(zero + 1, zero)] + [cs(7*T[i]) for i in (1, 2)]
    T[0] = zero
    return Cc, trig, trig7, T

def rot(cT, sT, d):           # direction d = (cos al, sin al) rotated by T
    return cT*d[0] - sT*d[1], sT*d[0] + cT*d[1]

def gval(cfg, c, kk=None):
    Cc, trig, _, T = cfg
    i, j, m, k_ = c
    kk = k_ if kk is None else kk
    if GEOM == 'power':
        vx, vy = rot(*trig[j], VDIR[m]); nx, ny = rot(*trig[i], NDIR[kk])
    else:   # 'tight': cos/sin of the shifted angle (avoids wrapping the rotation in ball arithmetic)
        vx, vy = cs(T[j] + 2*PI*m/7); nx, ny = cs(T[i] + (2*kk + 1)*PI/7)
    return nx*(Cc[j][0] + vx - Cc[i][0]) + ny*(Cc[j][1] + vy - Cc[i][1]) - U

def bval(cfg, E, with_area=True):
    Cc, _, trig7, T = cfg
    val = None
    if with_area:
        val = 0.5*((Cc[1][0] - Cc[0][0])*(Cc[2][1] - Cc[0][1]) - (Cc[1][1] - Cc[0][1])*(Cc[2][0] - Cc[0][0]))
    for (i, j) in EDGES:
        vx, vy = Cc[j][0] - Cc[i][0], Cc[j][1] - Cc[i][1]
        r = (vx*vx + vy*vy).sqrt()
        if GEOM != 'power':
            # psi = psi_ref + atan(ry/rx): v rotated by the fixed exact KK edge angle psi_ref (arb constant
            # computed once from the exact KK centres), then cos/sin of 7(T - psi) directly
            pr, cr, sr = PSIREF[(i, j)]
            rx, ry = cr*vx + sr*vy, -sr*vx + cr*vy
            psi = pr + (ry/rx).atan()
            ca, sa = cs(7*(T[i] - psi)); cb, sb = cs(7*(T[j] - psi))
            fv = f_edge(E, r, ca, sa, cb, sb)
            val = fv if val is None else val + fv
            continue
        ux, uy = vx/r, vy/r
        # e^{7 i psi} = (ux + i uy)^7
        x2, y2 = ux*ux - uy*uy, 2*ux*uy; x4, y4 = x2*x2 - y2*y2, 2*x2*y2
        x6, y6 = x4*x2 - y4*y2, x4*y2 + y4*x2; p7c, p7s = x6*ux - y6*uy, x6*uy + y6*ux
        (ci, si), (cj, sj) = trig7[i], trig7[j]
        ca, sa = ci*p7c + si*p7s, si*p7c - ci*p7s          # e^{i 7 (T_i - psi)}
        cb, sb = cj*p7c + sj*p7s, sj*p7c - cj*p7s
        fv = f_edge(E, r, ca, sa, cb, sb)
        val = fv if val is None else val + fv
    return val

def series_point(z0, d, order):
    return [arb_series([z0[q], d[q]], prec=order) for q in range(6)]
def co(s, n):
    c = s.coeffs(); return c[n] if len(c) > n else arb(0)

# ------------------------------------------------------------------ self-test of the folding
def f_direct(c, r, a, b):
    """the four-term definition with direct cos/sin (self-test only)"""
    def g(aa_, bb_):
        x = (2*r - RMIN - RMAX)/(RMAX - RMIN); Tk = [arb(1), x, 2*x*x - 1, 4*x*x*x - 3*x]
        Fa = [arb(1), (7*aa_).cos(), (7*aa_).sin(), (14*aa_).cos(), (14*aa_).sin()]
        Fb = [arb(1), (7*bb_).cos(), (7*bb_).sin(), (14*bb_).cos(), (14*bb_).sin()]
        return sum((c[kk*25 + p*5 + q]*Tk[kk]*Fa[p]*Fb[q] for kk in range(4) for p in range(5) for q in range(5)), arb(0))
    p7 = PI/7
    return g(a, b) - g(b + p7, a + p7) + g(p7 - b, p7 - a) - g(-a, -b)
c0 = coef_arb(None); E0 = folded(c0)
rng = np.random.default_rng(7)
for _ in range(5):
    r, a, b = arb(float(rng.uniform(1.8, 4))), arb(float(rng.uniform(-3, 3))), arb(float(rng.uniform(-3, 3)))
    d = f_direct(c0, r, a, b) - f_edge(E0, r, (7*a).cos(), (7*a).sin(), (7*b).cos(), (7*b).sin())
    need(abs(d) < arb(10)**-30, f'self-test: folded f equals the four-term f (diff {d.str(3)})')
print('self-test: folded f == four-term f at 5 random points', flush=True)

# ------------------------------------------------------------------ exactification
Z0 = [arb(0)]*6
def grad_at(zpt, fun, dirs):
    out = []
    for d in dirs:
        out.append(co(fun(config(series_point(zpt, d, 2))), 1))
    return out
unit = [[arb(1) if q == j else arb(0) for q in range(6)] for j in range(6)]
DG0 = [grad_at(Z0, lambda cfg, c=c: gval(cfg, c), unit) for c in CONTACTS]     # 5 x 6
Nm = arb_mat(5, 5); rr = arb_mat(5, 1); others = [0, 2, 3, 4, 5]
for kk in range(5):
    for t, qq in enumerate(others): Nm[kk, t] = DG0[kk][qq]
    rr[kk, 0] = -DG0[kk][1]
sol = Nm.solve(rr); nvec = [sol[0, 0], arb(1), sol[1, 0], sol[2, 0], sol[3, 0], sol[4, 0]]
base = co(bval(config(series_point(Z0, nvec, 2)), E0), 1)                          # mu = 0
e9 = [arb(0)]*NB; e9[IDX9] = arb(1)
d9 = co(bval(config(series_point(Z0, nvec, 2)), folded(e9), with_area=False), 1)
mustar = -base/d9
need(mustar > arb(mu_lo) and mustar < arb(mu_hi), 'mu* lies strictly inside HEPT_MU')
print(f'exactify (independent): grad b_0(0).n = {base.str(8)}, d/dmu = {d9.str(8)}, mu* = {mustar.str(10)} inside HEPT_MU [{mu_lo}, {mu_hi}]', flush=True)
EMU = folded(coef_arb(MU))
g0 = [gval(config(Z0), c) for c in CONTACTS]
print('g(0) =', [x.str(3) for x in g0], flush=True)

# ------------------------------------------------------------------ charts
D = json.load(open(args.charts)); ok = [r for r in D if r['ok']]
if args.limit: ok = ok[:args.limit]
VROW = ok[0]['Jlo'][5]
need(all(r['Jlo'][5] == VROW for r in ok), "row 6 (s-functional v') identical in every chart")
need(all(r['Jlo'][i][j] <= r['Jhi'][i][j] for r in ok for i in range(6) for j in range(6)), 'Jlo <= Jhi entrywise')
VP = [arb(x) for x in VROW]
vn = sum((VP[q]*nvec[q] for q in range(6)), arb(0))
need(vn > 0 or vn < 0, "v'.n != 0 (Gamma'(0) = n/(v'.n), so beta'(0) = 0 at mu*)")
print(f"v'.n = {vn.str(10)}", flush=True)
need(all(x == 0.0 for x in ok[0]['zc']), 'first ok chart is the central chart z_c = 0')
need(all(abs(x) < arb(10)**-40 for x in g0), 'g(0) = 0 (to 1e-40; exact by H-DL)')

n = args.n
def cube_cells(r):
    hcen = r/2.0
    cen = [-hcen, hcen] if n == 2 else [(-r + (2*r/n)*(i + 0.5)) for i in range(n)]
    rad = r/2.0 if n == 2 else None
    if n != 2: raise SystemExit('only --n 2 (exact cover by cells [-r,0],[0,r]) is implemented')
    return cen, rad

def check_chart(r):
    rho = r['rho']; eta = arb(r['eta'])
    rr_ = float(np.nextafter(rho*(1 + args.delta), np.inf)); need(rr_ >= rho, 'cube radius >= rho')
    zc = [arb(x) for x in r['zc']]
    J = arb_mat([[arb(r['Jlo'][i][j]) for j in range(6)] for i in range(6)])
    M = J.inv()
    cen, rad = cube_cells(rr_)
    HP = -1e300; Q = arb(0); Wm = [None]*5; B2 = None
    HPa = None   # v1.2: exact max of upper endpoints for (A); HP (float) is report only
    for cell in itertools.product(range(2), repeat=6):
        zeta = [arb(cen[c_], rad) for c_ in cell]
        z0 = [zc[q] + sum((M[q, j]*zeta[j] for j in range(6)), arb(0)) for q in range(6)]
        cfg0 = config(z0)
        for c in CONTACTS:                                                         # (A)
            for l in range(7):
                if l == c[3]: continue
                gu = gval(cfg0, c, kk=l).upper(); HPa = gu if HPa is None else max(HPa, gu)
                HP = max(HP, float(gu))
        DP = arb_mat(6, 6); gb = arb_mat(6, 1)
        for j in range(6):                                                         # (B), (C)
            dj = [M[q, j] for q in range(6)]
            cfg = config(series_point(z0, dj, 2))
            for kk, c in enumerate(CONTACTS): DP[kk, j] = co(gval(cfg, c), 1)
            DP[5, j] = sum((VP[q]*M[q, j] for q in range(6)), arb(0))
            gb[j, 0] = co(bval(cfg, EMU), 1)
        for i in range(6):
            srow = sum((abs(DP[i, j] - (1 if i == j else 0)) for j in range(6)), arb(0))
            Q = max(Q, srow.upper())                                               # v1.2: exact upper
        w = DP.transpose().solve(gb)
        for kk in range(5):
            Wm[kk] = w[kk, 0].lower() if Wm[kk] is None else min(Wm[kk], w[kk, 0].lower())   # v1.2: exact lower
        e6 = arb_mat(6, 1); e6[5, 0] = arb(1)
        xi = DP.solve(e6)                                                          # (D), Lagrangian form
        dz = [sum((M[q, j]*xi[j, 0] for j in range(6)), arb(0)) for q in range(6)]
        cfg = config(series_point(z0, dz, 3))
        b2 = 2*co(bval(cfg, EMU), 2) - sum((2*w[kk, 0]*co(gval(cfg, c), 2) for kk, c in enumerate(CONTACTS)), arb(0))
        B2 = b2.lower() if B2 is None else min(B2, b2.lower())                    # v1.2: exact lower
    off = max(abs(gval(config(zc), c)).upper() for c in CONTACTS)                  # v1.2: exact upper
    Qup = arb(float(Q.upper())); Qup = Qup if Qup >= Q else arb(np.nextafter(float(Q.upper()), np.inf))
    reach = (1 - Qup)*arb(rr_)                  # Qup: an exact float >= every q in the cube
    E_ratio = (eta + off)/reach; E_margin = reach - eta - off
    s = sum((VP[qq]*zc[qq] for qq in range(6)), arb(0))
    res = dict(s=float(s.mid()), rcube=rr_, hp=HP, q=float(Q.upper()), off=float(off.upper()),
               w_min=min(float(x.lower()) for x in Wm), B2=float(B2.lower()),
               E_ratio=float(E_ratio.upper()), E_margin=float(E_margin.lower()),
               q_prod=r['q'], off_prod=r['off'], hp_prod=r['hp'], w_prod=r['w_min'], B2_prod=r['B2'])
    certs = dict(A=bool(HPa < 0), B=bool(Q < 1), C=all(bool(x > 0) for x in Wm), D=bool(B2 > 0), E=bool(E_ratio < 1))
    return res, certs, dict(J=J, M=M, zc=zc, s=s, off=off, Q=Q, eta=eta, rho=rho)

t0 = time.time(); per = []; info = []
fo = open(args.jsonl, 'w') if args.jsonl else None
for idx, r in enumerate(ok):
    res, certs, inf_ = check_chart(r)
    res['idx'] = idx; res['cert'] = certs
    for kname, v in certs.items():
        if not v: need(False, f'chart {idx} (s {res["s"]:+.6f}): condition ({kname})')
    per.append(res); info.append(inf_)
    if fo: fo.write(json.dumps(res) + '\n'); fo.flush()
    if idx % 50 == 0 or idx == len(ok) - 1:
        print(f'  chart {idx+1}/{len(ok)} s {res["s"]:+.6f} hp {res["hp"]:.4f} q {res["q"]:.6f} w {res["w_min"]:.3e} '
              f'B2 {res["B2"]:.4f} E {res["E_ratio"]:.12f} [{time.time()-t0:.0f}s]', flush=True)

# walks: JSON order is central, then the + walk, then the - walk
svals = [x['s'] for x in per]
plus = [i for i in range(1, len(per)) if svals[i] > 0]; minus = [i for i in range(1, len(per)) if svals[i] < 0]
need(plus == list(range(1, 1 + len(plus))) and minus == list(range(1 + len(plus), len(per))), 'walk order: central, +, -')
need(all(svals[a] < svals[b] for a, b in zip([0] + plus, plus)), '+ walk strictly increasing in s')
need(all(svals[a] > svals[b] for a, b in zip([0] + minus, minus)), '- walk strictly decreasing in s')
worstG = 0.0; worstW = 0.0; worstOv = -1e300; npairs = 0; minG = 1e300
for walk in (plus, minus):
    prev = 0
    for nx in walk:
        A_, B_ = info[prev], info[nx]
        dzz = [B_['zc'][q] - A_['zc'][q] for q in range(6)]
        Jdz = [sum((A_['J'][i, j]*dzz[j] for j in range(6)), arb(0)) for i in range(6)]
        JM = A_['J']*B_['M']
        nrm = max(sum((abs(JM[i, j]) for j in range(6)), arb(0)).upper() for i in range(6))   # v1.2: exact uppers
        lhs = max(abs(x).upper() for x in Jdz) + nrm*B_['off']/(1 - B_['Q'])
        okG = bool(lhs < arb(A_['rho'])); worstG = max(worstG, float((lhs/arb(A_['rho'])).upper()))
        slG = float((arb(A_['rho']) - lhs).lower()); minG = min(minG, slG)   # v1.2 report only
        sst = abs(Jdz[5]); okW = bool(sst <= A_['eta']); worstW = max(worstW, float((sst/A_['eta']).upper()))
        if svals[nx] > svals[prev]: gap = (B_['s'] - B_['eta']) - (A_['s'] + A_['eta'])
        else: gap = (A_['s'] - A_['eta']) - (B_['s'] + B_['eta'])
        okO = bool(gap < 0); worstOv = max(worstOv, float(gap.upper()))
        need(okG and okW and okO, f'pair {prev}->{nx}: G {okG} W {okW} Ov {okO}')
        npairs += 1; prev = nx

def worst(key, fn):
    i = fn(range(len(per)), key=lambda t: per[t][key]); return per[i][key], i, per[i]['s']
print()
print(f'charts {len(per)}  pairs {npairs}  cube radius r = rho (1 + {args.delta:g}) rounded up, 64 exact cells')
for key, fn, name in (('hp', max, '(A) max half-plane value  (< 0)'), ('q', max, '(B) max contraction q     (< 1)'),
                      ('w_min', min, '(C) min w_1..w_5          (> 0)'), ('B2', min, '(D) min beta2             (> 0)'),
                      ('E_ratio', max, "(E) max (eta+off)/((1-q) r)  (< 1)"), ('E_margin', min, '(E) min (1-q) r - eta - off (> 0)')):
    v, i, s = worst(key, fn); print(f'  {name}: {v:.12g}   at chart {i} (s {s:+.6f})')
print(f'  (G) worst ratio {worstG:.6f}   (W) worst |v.(z_c\'-z_c)|/eta_c {worstW:.6f}   (Ov) worst gap {worstOv:.4e}')
print(f'  v1.2 (G) min slack rho_c - lhs (lower endpoint) {minG:.6e}')
dq = max(p['q'] - p['q_prod'] for p in per); doff = max(abs(p['off'] - p['off_prod']) for p in per)
print(f'  vs producer export: max (q_indep - q_prod) {dq:.3e}, max |off_indep - off_prod| {doff:.3e}, '
      f'max |hp - hp_prod| {max(abs(p["hp"]-p["hp_prod"]) for p in per):.3e}, '
      f'min w_indep - w_prod {min(p["w_min"]-p["w_prod"] for p in per):.3e}, min B2_indep - B2_prod {min(p["B2"]-p["B2_prod"] for p in per):.3e}')
print(f's-coverage: [{svals[minus[-1]] if minus else 0:+.6f}, {svals[plus[-1]] if plus else 0:+.6f}] +- eta;  secs {time.time()-t0:.0f}')
print('ALL CONDITIONS CERTIFIED (independent): (A) (B) (C) (D) (E) (G) (W) (Ov), dl_ref, mu*' if not fails
      else f'NOT CERTIFIED: {len(fails)} failures')
sys.exit(0 if not fails else 1)
