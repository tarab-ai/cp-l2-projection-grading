# Note 313, second check for every degree (written before it was run): the exact squared H1 constant in scaled variables, double precision.
import sys, time, numpy as np
from fractions import Fraction as Q
t00 = time.time()
def pmul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r
def pint01(a): return sum(c / (i + 1) for i, c in enumerate(a))
def pder(a): return [i * c for i, c in enumerate(a)][1:] or [Q(0)]
def ref(K):
    nodes = [Q(i, K) for i in range(K + 1)]; ell = []
    for a in range(K + 1):
        p = [Q(1)]
        for b in range(K + 1):
            if b != a: p = pmul(p, [-nodes[b] / (nodes[a] - nodes[b]), 1 / (nodes[a] - nodes[b])])
        ell.append(p)
    prim = [[Q(0)] + [c / (i + 1) for i, c in enumerate(p)] for p in ell]; prim = [[q[0] - pint01(q)] + q[1:] for q in prim]      # primitive from 0, made mean-free
    f = lambda X: np.array([[float(v) for v in row] for row in X])
    return f([[pint01(pmul(ell[a], ell[b])) for b in range(K + 1)] for a in range(K + 1)]), f([[pint01(pmul(pder(ell[a]), pder(ell[b]))) for b in range(K + 1)] for a in range(K + 1)]), f([[pint01(pmul(prim[a], prim[b])) for b in range(K + 1)] for a in range(K + 1)])
def const(K, ratios, n):
    Mr, Sr, Gr = ref(K); lh = np.zeros(n)
    for j in range(1, n): lh[j] = lh[j - 1] - np.log(ratios[(j - 1) % len(ratios)])
    N = K * n + 1; dof = lambda e, a: K * e + a; ld = np.zeros(N)                     # log of the scale of each unknown: its element, for a vertex the element on its left (the first vertex: its own)
    for e in range(n):
        for a in range(1, K + 1): ld[dof(e, a)] = lh[e]
    ld[0] = lh[0]
    Mh = np.zeros((N, N)); Sh = np.zeros((N, N)); Gh = np.zeros((N, N)); Eh = np.zeros((n, N))
    for e in range(n):
        idx = [dof(e, a) for a in range(K + 1)]; r = np.exp(lh[e] - ld[idx])                 # h_e / d_k
        for ia, i in enumerate(idx):
            for ib, j in enumerate(idx):
                Mh[i, j] += Mr[ia, ib] * r[ia] ** 1.5 * r[ib] ** -0.5                      # (D^-3/2 M D^1/2)_ij = h_e Mr d_j^1/2 / d_i^3/2
                Sh[i, j] += Sr[ia, ib] * r[ia] ** -0.5 * r[ib] ** -0.5                     # (D^1/2 S D^1/2)_ij = Sr (d_i d_j)^1/2 / h_e
                Gh[i, j] += Gr[ia, ib] * r[ia] ** 1.5 * r[ib] ** 1.5                       # (D^-3/2 G D^-3/2)_ij = h_e^3 Gr / (d_i d_j)^3/2
        Eh[e, idx[K]] += r[K] ** -0.5; Eh[e, idx[0]] -= r[0] ** -0.5                        # (x_right - x_left) / h_e^1/2 in terms of y = D^-1/2 x
    Lh = np.linalg.cholesky(Gh); Y = -np.linalg.solve(Mh, Lh)                                # y = Y mu
    Qm = np.block([[np.eye(n), Eh @ Y], [(Eh @ Y).T, Y.T @ Sh @ Y]]); return float(np.linalg.eigvalsh((Qm + Qm.T) / 2)[-1])
if __name__ == '__main__':
    print('V0: K = 1 uniform 8: %.10f ; K = 1 ratio 4, 16: %.6f ; K = 2 ratio 8, 10: %.6f ; K = 2 ratio 10, 30: %.6f ; K = 2 uniform 40: %.6f ; K = 3 ratio 16, 24: %.6f (multiprecision run: 1.3115094088, 24.30647, 41.894907, 626.363376, 1.450445, 612.299592)' % (const(1, [1], 8), const(1, [4], 16), const(2, [8], 10), const(2, [10], 30), const(2, [1], 40), const(3, [16], 24)), flush=True)
    for K, rat, ns in ((2, [8], (100, 200, 400)), (2, [10], (200, 400, 800)), (2, [3, 40], (200, 400, 800)), (2, [11], (100, 200, 400)), (3, [16], (100, 200, 400)), (1, [4], (100, 200, 400)), (1, [5], (200, 400, 800)), (2, [6], (50, 100, 200)), (2, [9], (200, 400, 800))):
        vals = [const(K, rat, n) for n in ns]; print('K = %d, ratios %s, elements %s: squared H1 constants %s ; relative change of the last step %.3e ; %.0f s' % (K, rat, ns, ', '.join('%.6f' % v if v < 1e7 else '%.6e' % v for v in vals), (vals[-1] - vals[-2]) / vals[-1], time.time() - t00), flush=True)
    print('closed form for K = 1 on the geometric mesh (313): 41.8 at ratio 4, 1286.61 at ratio 5')
