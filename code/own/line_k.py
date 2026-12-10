# Own check of the degree-K line statements (Section 8), written from the paper's text.
# Independent of the agent's line_318.py: end-value Gram matrix via the Hilbert matrix
# (minimum-norm polynomial with given end values), own recursion, own solves.
from fractions import Fraction as F
import math, random
import numpy as np

def inv(A):
    n = len(A); M = [row[:] + [F(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]

print('1. End-value form: min ||p||^2 over degree-K p on [0,1] with p(0)=x, p(1)=y is a(x^2+y^2)+2bxy')
for K in range(1, 7):
    H = [[F(1, i + j + 1) for j in range(K + 1)] for i in range(K + 1)]   # Gram of monomials on [0,1]
    Hi = inv(H)
    E = [[F(1) if i == 0 else F(0) for i in range(K + 1)], [F(1)] * (K + 1)]
    G = [[sum(E[r][i] * Hi[i][j] * E[s][j] for i in range(K + 1) for j in range(K + 1)) for s in range(2)] for r in range(2)]
    Gi = inv(G)       # quadratic form of the minimum-norm interpolant
    a = F(1, K * (K + 2)); b = (-1) ** (K + 1) * a / (K + 1)
    print('  K=%d: form [[%s, %s], [%s, %s]]; a=1/(K(K+2))=%s, b=%s; equal: %s' % (K, Gi[0][0], Gi[0][1], Gi[1][0], Gi[1][1], a, b, Gi[0][0] == a == Gi[1][1] and Gi[0][1] == b))

def sstar(c, g): return (c * (1 + g) - math.sqrt((c * (1 + g)) ** 2 - 4 * g)) / 2
def Lam(c, g): return g * sstar(c, g) ** 2
print('2. Threshold gamma_c(K): closed form vs bisection on Lambda_K = 1; s* < 1/c')
for K in range(1, 5):
    c = K + 1; t = (c + math.sqrt(c * c + 8)) / 2; u = (t + math.sqrt(t * t - 4)) / 2; gc = u * u
    lo, hi = 1.0, 1000.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if Lam(c, mid) < 1: lo = mid
        else: hi = mid
    print('  K=%d: closed form %.12f, bisection %.12f, s*(gc)=%.6f < 1/c=%.6f, gc*s*^2=%.15f' % (K, gc, lo, sstar(c, gc), 1 / c, gc * sstar(c, gc) ** 2))
    if K == 1: print('     1/(1+sqrt3-sqrt(3+2sqrt3)) = %.12f' % (1 / (1 + math.sqrt(3) - math.sqrt(3 + 2 * math.sqrt(3)))))
print('3. Inverse constants iota_K^2 = max ||p\'||^2/||p||^2 on [0,1]')
for K in (1, 2):
    H = np.array([[1 / (i + j + 1) for j in range(K + 1)] for i in range(K + 1)])
    D = np.array([[i * j / (i + j - 1) if i > 0 and j > 0 else 0 for j in range(K + 1)] for i in range(K + 1)])
    ev = max(np.linalg.eigvals(np.linalg.solve(H, D)).real)
    print('  K=%d: %.10f (12 for K=1, 60 for K=2)' % (K, ev))
print('4. Recursion and Theorem 2 on random meshes; column of the inverse of the vertex matrix')
random.seed(20261210); worst = -1e9; colerr = 0
for K in range(1, 5):
    c = K + 1; a = 1 / (K * (K + 2)); b = (-1) ** (K + 1) * a / (K + 1)
    for trial in range(100):
        n = 30; h = [1.0]
        for _ in range(n - 1): h.append(h[-1] / random.uniform(1 / 3, 40))
        hh = [0.0] + h + [0.0]            # hh[k] = h_k, k=1..n
        M = np.zeros((n + 1, n + 1))
        for e in range(1, n + 1):
            M[e - 1, e - 1] += a * hh[e]; M[e, e] += a * hh[e]; M[e - 1, e] += b * hh[e]; M[e, e - 1] += b * hh[e]
        s = [0.0] * (n + 2); s[n] = 1 / c
        for i in range(n - 1, 0, -1): s[i] = 1 / (c + (c - s[i + 1]) / (hh[i] / hh[i + 1]))
        Mi = np.linalg.inv(M)
        for j in range(1, n - 1):
            for k in range(j + 1, n + 1):
                pred = Mi[j, j] * np.prod(s[j + 1:k + 1]); colerr = max(colerr, abs(abs(Mi[k, j]) - pred) / abs(pred))
        for j in range(0, n - 1):
            for k in range(j + 1, n):
                m = k - j; lhs = sum(math.log(s[i] ** 2 * hh[i] / hh[i + 1]) for i in range(j + 1, k + 1))
                gbar = (c * c / (c * c - 1) * hh[j + 1] / hh[k + 1]) ** (1 / m)
                rhs = math.log(c * c / (c * c - 1)) + m * math.log(Lam(c, gbar)); worst = max(worst, lhs - rhs)
print('  largest relative error |(M^-1)_kj| vs (M^-1)_jj prod s_i: %.2e' % colerr)
print('  Theorem 2: largest log(left) - log(right) = %.4f (must be <= 0)' % worst)
print('5. Theorem 4 chain on geometric meshes, n=14: solve the vertex system with load e_1')
for K, gam in ((1, 6.0), (2, 12.0), (3, 20.0), (4, 30.0)):
    c = K + 1; a = 1 / (K * (K + 2)); b = (-1) ** (K + 1) * a / (K + 1); n = 14
    hh = [0.0] + [gam ** (1 - j) for j in range(1, n + 1)] + [0.0]
    M = np.zeros((n + 1, n + 1))
    for e in range(1, n + 1):
        M[e - 1, e - 1] += a * hh[e]; M[e, e] += a * hh[e]; M[e - 1, e] += b * hh[e]; M[e, e - 1] += b * hh[e]
    rhs = np.zeros(n + 1); rhs[1] = 1; x = np.linalg.solve(M, rhs)
    L = Lam(c, gam); jump = (x[n] - x[n - 1]) ** 2 / hh[n]; bound = (1 - 1 / c) ** 2 * gam * x[1] ** 2 * L ** (n - 2)
    print('  K=%d ratio %g: |x1|=%.6f >= %.6f: %s; last-element jump energy %.6e >= %.6e: %s; Lambda=%.5f' % (K, gam, abs(x[1]), 1 / (a * (1 + 1 / gam)), abs(x[1]) >= 1 / (a * (1 + 1 / gam)), jump, bound, jump >= bound * (1 - 1e-12), L))
