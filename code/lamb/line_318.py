# Note 318, checks of the write-up (written before it was run).
import numpy as np, random
from fractions import Fraction as Q
import runpy, io, contextlib
ns = runpy.run_path('code/lamb/line_h1s.py', run_name='lib'); pmul, pint01 = ns['pmul'], ns['pint01']
def elem_mass(K):
    nodes = [Q(i, K) for i in range(K + 1)]; ell = []
    for a in range(K + 1):
        p = [Q(1)]
        for b in range(K + 1):
            if b != a: p = pmul(p, [-nodes[b] / (nodes[a] - nodes[b]), 1 / (nodes[a] - nodes[b])])
        ell.append(p)
    return [[pint01(pmul(ell[a], ell[b])) for b in range(K + 1)] for a in range(K + 1)]
def condense(M):
    n = len(M); M = [row[:] for row in M]; inner = list(range(1, n - 1))
    for piv in inner:                                   # eliminate interior unknowns
        for r in range(n):
            if r != piv and M[r][piv] != 0:
                f = M[r][piv] / M[piv][piv]
                for cidx in range(n): M[r][cidx] -= f * M[piv][cidx]
    return M[0][0], M[0][n - 1], M[n - 1][0], M[n - 1][n - 1]
ok1 = True
for K in range(1, 6):
    a0, b0, b1, a1 = condense(elem_mass(K)); a = Q(1, K * (K + 2)); b = (-1) ** (K + 1) * a / (K + 1); good = (a0 == a and a1 == a and b0 == b and b1 == b); ok1 &= good
    print('Z1: K = %d: condensed element matrix [[%s, %s], [%s, %s]] ; formula a = %s, b = %s ; equal: %s' % (K, a0, b0, b1, a1, a, b, good))
def sstar(c, g): return (c * (1 + g) - np.sqrt(c * c * (1 + g) ** 2 - 4 * g)) / 2
def Lam(c, g): return g * sstar(c, g) ** 2
random.seed(318); worst = -1e9; viol = 0; cnt = 0
for K in range(1, 5):
    c = K + 1.0
    for trial in range(200):
        n = 40; gam = [np.exp(random.uniform(np.log(1 / 3), np.log(60))) for _ in range(n)]      # gam[i] = h_i / h_(i+1), i = 1..n-1 used
        s = [0.0] * (n + 2); s[n] = 1 / c
        for i in range(n - 1, 0, -1): s[i] = 1 / (c + (c - s[i + 1]) / gam[i])
        ls = np.log(s[1:n + 1]); lg = np.log(gam[1:n] + [1.0])
        for j in range(0, n - 1):
            for k in range(j + 1, n):                   # k <= n - 1
                m = k - j; lhs = 2 * ls[j:k].sum() + lg[j:k].sum(); gbar = np.exp((np.log(c * c / (c * c - 1)) + lg[j:k].sum()) / m); rhs = np.log(c * c / (c * c - 1)) + m * np.log(Lam(c, gbar)); cnt += 1
                if lhs > rhs + 1e-9: viol += 1
                worst = max(worst, lhs - rhs)
print('Z2: stretches tested %d ; violations %d ; largest log(left) - log(right) = %.3e' % (cnt, viol, worst))
# Z3: kernel bound, exact
K = 2; c = 3; a = Q(1, 8); b = Q(-1, 24); g = 9; gp = 10.0; q = Lam(3.0, gp); m0 = 2; assert (9 / 8) ** (1 / m0) * g <= gp and (9 / 8) * g > gp; A = max(1.0, Lam(3.0, 9 * g / 8)) ** m0; C1 = (9 / 8) * A * q ** (-m0); kap = (K + 1) * ((K + 2) / K) ** .5; rho = float(g); C2 = kap * rho * (C1 / q) ** .5
worst3 = 0.0; viol3 = 0; cnt3 = 0
for trial in range(20):
    n = 30; h = [Q(1)]
    for i in range(1, n): h.append(h[-1] / random.randint(2, 9))
    N = n + 1; M = [[Q(0)] * N for _ in range(N)]
    for e in range(n):
        M[e][e] += a * h[e]; M[e + 1][e + 1] += a * h[e]; M[e][e + 1] += b * h[e]; M[e + 1][e] += b * h[e]
    # inverse of the tridiagonal matrix, exactly, by solving for each unit vector (Thomas, fractions)
    def solve(rhs):
        d = [M[i][i] for i in range(N)]; u = [M[i][i + 1] for i in range(N - 1)]; r = rhs[:]
        for i in range(1, N):
            w = M[i][i - 1] / d[i - 1]; d[i] -= w * u[i - 1]; r[i] -= w * r[i - 1]
        x = [Q(0)] * N; x[N - 1] = r[N - 1] / d[N - 1]
        for i in range(N - 2, -1, -1): x[i] = (r[i] - u[i] * x[i + 1]) / d[i]
        return x
    hl = lambda k: h[k - 1] if k >= 1 else None; hr = lambda k: h[k] if k < n else None
    hmax = [max(v for v in (hl(k), hr(k)) if v is not None) for k in range(N)]; hmin = [min(v for v in (hl(k), hr(k)) if v is not None) for k in range(N)]; dd = [sum(v for v in (hl(k), hr(k)) if v is not None) for k in range(N)]
    for j in range(N):
        col = solve([Q(1) if i == j else Q(0) for i in range(N)])
        for k in range(N):
            val = abs(float(col[k] * hmax[j])) * float(a * dd[j]) ** .5 / float(hmin[k]) ** .5 if abs(col[k]) > 0 else 0.0
            # float(hmin[k]) can underflow for deep meshes: use logs instead when small
            if float(hmin[k]) == 0.0 or val != val: continue
            bound = C2 * q ** (abs(k - j) / 2); cnt3 += 1; worst3 = max(worst3, val / bound)
            if val > bound * (1 + 1e-12): viol3 += 1
print('Z3: K = 2, g = 9, g\' = 10: q = %.5f, C1 = %.4f, C2 = %.3f ; entries tested %d ; violations %d ; largest entry / bound = %.4f' % (q, C1, C2, cnt3, viol3, worst3))
# Z4: Theorem 4's chain
ok4 = True
for K, gam in ((1, 6), (2, 12), (3, 20)):
    c = K + 1; a = Q(1, K * (K + 2)); b = (-1) ** (K + 1) * a / (K + 1); n = 12; h = [Q(1, gam ** j) for j in range(n)]; N = n + 1; M = [[Q(0)] * N for _ in range(N)]
    for e in range(n):
        M[e][e] += a * h[e]; M[e + 1][e + 1] += a * h[e]; M[e][e + 1] += b * h[e]; M[e + 1][e] += b * h[e]
    d = [M[i][i] for i in range(N)]; u = [M[i][i + 1] for i in range(N - 1)]; r = [Q(0)] * N; r[1] = Q(1)
    for i in range(1, N):
        w = M[i][i - 1] / d[i - 1]; d[i] -= w * u[i - 1]; r[i] -= w * r[i - 1]
    x = [Q(0)] * N; x[N - 1] = r[N - 1] / d[N - 1]
    for i in range(N - 2, -1, -1): x[i] = (r[i] - u[i] * x[i + 1]) / d[i]
    lam = Lam(float(c), float(gam)); jump = float((x[n] - x[n - 1]) ** 2 / h[n - 1]); low = (1 - 1 / c) ** 2 * gam * float(x[1]) ** 2 * lam ** (n - 2); c1 = abs(x[1]) >= 1 / (a * (1 + Q(1, gam))); ok4 &= bool(c1) and jump >= low
    print('Z4: K = %d, ratio %d, n = %d: |x1| = %.6f against the bound %.6f (%s) ; jump energy of the last element %.6e against the lower bound %.6e (ratio %.4f) ; Lambda = %.5f ; x0/x1 = %.6f against -b/a = %.6f' % (K, gam, n, abs(float(x[1])), float(1 / (a * (1 + Q(1, gam)))), bool(c1), jump, low, jump / low, lam, float(x[0] / x[1]), float(-b / a)))
print('summary: Z1 %s ; Z2 %s ; Z3 %s ; Z4 %s' % (ok1, viol == 0, viol3 == 0 and cnt3 > 0, ok4))
