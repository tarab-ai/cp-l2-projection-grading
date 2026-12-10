# Reviewer's independent audit of the (2,10) ratio-6 certificate (note 310). Own code: imports nothing of the agent's.
# Uses only the certificate DATA (code/lamb/cert210.json). Rebuilds the layer blocks from the reviewer's own geometric mesh rule
# (mesh() of review-0145/0235, exact areas in Fractions), rebuilds every inequality of 310 steps 2-4 from the argument as written,
# and checks each "M(theta) >= kappa for all theta" by exact LDL* in Gaussian rationals at rational points of the circle
# (grid by tan(theta/2) = k/K on [0,1] and its mirror), with a second-order Taylor remainder bounded via Frobenius norms.
import json, sys, time
from fractions import Fraction as F
from math import isqrt
t0 = time.time()
def P(*a): print(*a, '; %.0f s' % (time.time() - t0), flush=True)

# ---------- matrix Laurent polynomials: dict j -> list-of-lists of Fractions ----------
def mz(r, c): return [[F(0)] * c for _ in range(r)]
def shape(Pp): A = next(iter(Pp.values())); return len(A), len(A[0])
def madd(A, B, s=1): return [[a + s * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]
def mmul(A, B):
    n, k, m = len(A), len(B), len(B[0]); out = mz(n, m)
    for i in range(n):
        Ai = A[i]; oi = out[i]
        for l in range(k):
            a = Ai[l]
            if a:
                Bl = B[l]
                for j in range(m): oi[j] += a * Bl[j]
    return out
def mT(A): return [list(r) for r in zip(*A)]
def padd(Pa, Pb, s=1):
    out = {j: [r[:] for r in A] for j, A in Pa.items()}
    for j, B in Pb.items(): out[j] = madd(out[j], B, s) if j in out else [[s * x for x in r] for r in B]
    return {j: A for j, A in out.items() if any(x for r in A for x in r)}
def pmul(Pa, Pb):
    out = {}
    for j, A in Pa.items():
        for k, B in Pb.items():
            C = mmul(A, B); out[j + k] = madd(out[j + k], C) if j + k in out else C
    return {j: A for j, A in out.items() if any(x for r in A for x in r)}
def pscale(Pa, q): return {j: [[q * x for x in r] for r in A] for j, A in Pa.items()}
def padj(Pa): return {-j: mT(A) for j, A in Pa.items()}
def pid(n, q): return {0: [[q if i == j else F(0) for j in range(n)] for i in range(n)]}
def pblock(rows):
    R = sum(shape(r[0])[0] for r in rows); C = sum(shape(x)[1] for x in rows[0]); out = {}; r0 = 0
    for row in rows:
        c0 = 0; nr = shape(row[0])[0]
        for X in row:
            nc = shape(X)[1]
            for j, A in X.items():
                if j not in out: out[j] = mz(R, C)
                for a in range(nr):
                    for b in range(nc): out[j][r0 + a][c0 + b] = A[a][b]
            c0 += nc
        r0 += nr
    return out
def ent(Pa, a, b): return {j: [[A[a][b]]] for j, A in Pa.items() if A[a][b]}
def herm_ok(Pa): return all(-j in Pa and mT(Pa[-j]) == A for j, A in Pa.items())
def supercell(Y, g):
    # operator on a line, shift-invariant by one cell, symbol Y(z)=sum_j Y_j z^j with (Y_j) = coupling row-cell c to column-cell c+j.
    # Regroup g cells into one supercell: block (a,b) of supercell coefficient w collects Y_j with b + g*w = a + j.
    p = shape(Y)[0]; out = {}
    for j, A in Y.items():
        for a in range(g):
            tot = a + j; w = tot // g; b = tot - g * w
            if w not in out: out[w] = mz(p * g, p * g)
            for x in range(p):
                for y in range(p): out[w][a * p + x][b * p + y] += A[x][y]
    return out

# ---------- the layer blocks from the reviewer's geometric mesh, exact ----------
def layer_symbols(pat, s, cells=6):
    p = len(pat); r = sum(pat) // p; N0 = cells * p; N1 = N0 * r
    cum = [s + sum(pat[i % p] for i in range(k + 1)) for k in range(N0)]
    tris = []   # vertices as (line, unwrapped integer index)
    for k in range(N0):
        a_prev = cum[k - 1] if k > 0 else cum[N0 - 1] - N1
        for j in range(a_prev, cum[k]): tris.append(((0, k), (1, j), (1, j + 1)))
        tris.append(((0, k), (0, k + 1), (1, cum[k])))
    # exact coordinates: line 0 at y=1 with x=k/N0, line 1 at y=1/r with x=j/(r N0); normalise by segment area
    def xy(v): return (F(v[1], N0), F(1)) if v[0] == 0 else (F(v[1], r * N0), F(1, r))
    seg = F(1, N0) * (1 - F(1, r)) / 2
    blocks = {}  # (rowline,colline) -> dict j -> matrix
    per = {0: p, 1: p * r}
    k0 = cells // 2  # pick rows in a middle cell
    for t in tris:
        (x0, y0), (x1, y1), (x2, y2) = map(xy, t); A = abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)) / 2 / seg
        for a in range(3):
            for b in range(3):
                la, ia = t[a]; lb, ib = t[b]; ca, xa = divmod(ia, per[la]); cb, xb = divmod(ib, per[lb])
                if ca != k0: continue
                j = cb - ca; key = (la, lb); d = blocks.setdefault(key, {})
                if j not in d: d[j] = mz(per[la], per[lb])
                d[j][xa][xb] += A * F(2 if a == b else 1, 12)
    return p, r, blocks[(0, 0)], blocks[(1, 0)], blocks[(1, 1)], blocks[(0, 1)]

# ---------- exact positivity at rational points ----------
def cmul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def posdef_c(M):   # M: n x n list of complex pairs (Fractions), Hermitian. LDL*: all pivots > 0
    n = len(M); A = [r[:] for r in M]
    for k in range(n):
        d = A[k][k]
        if d[1] != 0 or d[0] <= 0: return False
        for i in range(k + 1, n):
            l = (A[i][k][0] / d[0], A[i][k][1] / d[0])
            if l[0] == 0 and l[1] == 0: continue
            for j in range(k + 1, n):
                c = A[k][j]; pr = cmul(l, c); A[i][j] = (A[i][j][0] - pr[0], A[i][j][1] - pr[1])
    return True
def fro_up(A):  # rational upper bound of Frobenius norm
    s = sum(x * x for r in A for x in r); n = isqrt(s.numerator * 10**24 // s.denominator) + 1; return F(n, 10**12)
def check(M, kappa, K, label):
    assert herm_ok(M), label
    n = shape(M)[0]; L2 = sum(F(j * j) * fro_up(A) for j, A in M.items()); h = F(1, K)  # spacing in theta <= 2/K
    mu = F(kappa) + L2 * h * h / 2; pts = 0
    for k in range(K + 1):
        t = F(k, K)
        for mirror in (False, True):
            c = (1 - t * t) / (1 + t * t); sn = 2 * t / (1 + t * t)
            if mirror: c = -c   # theta -> pi - theta
            z = (c, sn); zp = {0: (F(1), F(0))}
            for j in range(1, max(abs(q) for q in M) + 1): zp[j] = cmul(zp[j - 1], z); zp[-j] = (zp[j][0], -zp[j][1])
            for sg in (1, -1):
                Mt = [[(F(0), F(0))] * n for _ in range(n)]
                for j, A in M.items():
                    zr, zi = zp[j]; fr = zr - sg * h * j * zi; fi = zi + sg * h * j * zr   # z^j (1 + sg*h*i*j)
                    for x in range(n):
                        Ax = A[x]; Mx = Mt[x]
                        for y in range(n):
                            if Ax[y]: Mx[y] = (Mx[y][0] + Ax[y] * fr, Mx[y][1] + Ax[y] * fi)
                for x in range(n): Mt[x][x] = (Mt[x][x][0] - mu, Mt[x][x][1])
                if not posdef_c(Mt): P('%s: FAILS at t=%s mirror=%s sg=%d K=%d' % (label, t, mirror, sg, K)); return False
            pts += 1
    P('%s: HOLDS (n=%d, deg=%d, kappa=%.3e, L2=%.4f, K=%d, %d points)' % (label, n, max(abs(j) for j in M), float(kappa), float(L2), K, pts)); return True

if __name__ == '__main__':
    cert = json.load(open(sys.argv[1]))
    pat = tuple(cert['m']); s = cert['s']
    p, g, D, E, T, Et = layer_symbols(pat, s)
    # consistency of my blocks: E^H must equal the coarse-fine block, D and T Hermitian
    P('own blocks: p=%d gb=%d ; D,T hermitian %s %s ; E^H == coarse-fine block %s ; degrees D %s E %s T %s' % (p, g, herm_ok(D), herm_ok(T), padj(E) == Et, sorted(D), sorted(E), sorted(T)))
    def LP(d, sh): return {int(j): [[F(x) for x in r] for r in A] for j, A in d.items()}
    Chat = LP(cert['Chat'], 0); W = LP(cert['W'], 0); U = LP(cert['U'], 0); Xs = [LP(x, 0) for x in cert['X']]
    eta = [F(x) for x in cert['eta']]; etb = [F(x) for x in cert['etabar']]; G = F(cert['G']); beta = F(cert['beta'])
    # step 2: beta >= sup eigen of D (Gershgorin over all coefficients) and >= bottom-strip block row sum
    rs = max(sum(abs(A[i][k]) for A in D.values() for k in range(p)) for i in range(p)); a = F(g, g - 1); bott = a / 2 + 2 * a / 12
    P('beta %s ; row sum bound of D %s ; bottom strip %s (agent formula, geometry not re-derived)' % (beta, rs, bott))
    ok = [beta >= rs and beta >= bott, herm_ok(Chat), herm_ok(W)]
    g2 = F(1, g * g)
    def S_of(C): return padd(T, pscale(supercell(C, g), g2))
    lo = {}; hi = pid(p, beta); scale = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    Ks = [(cert['K_chain'][j][0], cert['K_chain'][j][1]) for j in range(len(eta))]
    for j in range(len(eta)):
        Lj = padd(Chat, pid(p, eta[j]), -1); Uj = padd(Chat, pid(p, etb[j]))
        S = S_of(lo) if lo else T
        Mlo = pblock([[S, E], [padj(E), padd(D, Lj, -1)]])
        ok.append(check(Mlo, 0, max(60, 5 * Ks[j][0]) * scale, 'lower %d' % (j + 1)))
        S = S_of(hi); X = Xs[j]
        Mup = padd(padd(padd(Uj, D, -1), padd(pmul(padj(X), E), pmul(padj(E), X))), pmul(pmul(padj(X), S), X), -1)
        ok.append(check(Mup, 0, max(60, 5 * Ks[j][1]) * scale, 'upper %d' % (j + 1)))
        lo, hi = Lj, Uj
    w0 = F(1, 5); ok.append(check(padd(W, pid(p, w0), -1), 0, 60, 'W >= 1/5'))
    # step 4
    dl = padd(pmul(ent(W, 0, 0), ent(W, 1, 1)), pmul(ent(W, 0, 1), ent(W, 1, 0)), -1)
    adjW = pblock([[ent(W, 1, 1), pscale(ent(W, 0, 1), -1)], [pscale(ent(W, 1, 0), -1), ent(W, 0, 0)]])
    def smul(sc, M): return {j: A for j, A in pmul({j: [[x[0][0]]] for j, x in sc.items()}, {0: [[F(1)]]}).items()} if False else \
        {k: B for k, B in _smul(sc, M).items()}
    def _smul(sc, M):
        out = {}
        for j, a in sc.items():
            for k, B in M.items():
                C = [[a[0][0] * x for x in r] for r in B]; out[j + k] = madd(out[j + k], C) if j + k in out else C
        return out
    S = S_of(lo); Wt = supercell(W, g); K2 = pmul(padj(U), E); SU = pmul(S, U)
    M = pblock([[Wt, smul(dl, SU)], [smul(dl, padj(SU)), pscale(smul(dl, pmul(pmul(K2, adjW), padj(K2))), 1 / G)]])
    # kappa: sup|det W| * omega/g^2 * sup||U||, my own bounds (sum of |coeffs|; sum of Frobenius norms)
    dmax = sum(abs(x[0][0]) for x in dl.values()); unorm = sum(fro_up(A) for A in U.values()); om = eta[-1] + etb[-1]
    kappa = dmax * om * unorm / (g * g)
    P('det W coeffs %s ; sup|det W| <= %.6f ; sup||U|| <= %.4f ; omega %s ; kappa %.4e' % ({j: str(x[0][0]) for j, x in dl.items()}, float(dmax), float(unorm), om, float(kappa)))
    ok.append(check(M, kappa, max(60, 5 * cert['K_final']) * scale, 'final G=%s' % G))
    P('ALL: %s' % all(ok))
    if len(sys.argv) > 3:   # controls
        Mc = pblock([[Wt, smul(dl, SU)], [smul(dl, padj(SU)), pscale(smul(dl, pmul(pmul(K2, adjW), padj(K2))), F(100, 104))]])
        P('control G=104/100 passes: %s' % check(Mc, kappa, max(60, 5 * cert['K_final']), 'control final 1.04'))
