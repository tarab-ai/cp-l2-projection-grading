# Note 318, Theorem 5 (written before it was run): the geometric mesh at the threshold ratio itself.
import numpy as np, runpy, time
t00 = time.time(); const = runpy.run_path('code/lamb/line_h1s.py', run_name='lib')['const']
def gc(K):
    c = K + 1; t = (c + np.sqrt(c * c + 8)) / 2; r = (t + np.sqrt(t * t - 4)) / 2; return r * r
okW1 = True
for K in (1, 2, 3):
    c = K + 1; a = 1 / (K * (K + 2)); b = (-1) ** (K + 1) * a / (K + 1); sig = (-1) ** K; g = gc(K); n = 200
    A = np.zeros((n + 1, n + 1)); rhs = np.zeros(n + 1)
    A[0, 0] = a; A[0, 1] = b
    A[1, 0] = b; A[1, 1] = a * (1 + 1 / g); A[1, 2] = b * g ** -1.5; rhs[1] = sig
    for k in range(2, n):
        A[k, k - 1] = b * np.sqrt(g); A[k, k] = a * (1 + 1 / g); A[k, k + 1] = b * g ** -1.5; rhs[k] = sig ** k
    A[n, n - 1] = b * np.sqrt(g); A[n, n] = a; rhs[n] = sig ** n
    xi = np.linalg.solve(A, rhs)
    cR = (K + 1) / ((K + 2) * a * (1 + 1 / g)); cL = (K + 1) / (K * a); r = 1 / (c * np.sqrt(g)); al = (1 - 1 / c) * cR; c4 = cL * (g ** -.5 + (1 + g ** -.5) * r / (1 - r))
    ks = np.arange(1, n + 1); m1 = (np.abs(xi[1:]) - (cR * ks - cL * r / (1 - r))).min()
    kd = np.arange(1, n); dif = np.abs(g ** -.5 * xi[2:] - xi[1:-1]); m2 = (dif - (al * kd - c4)).min(); ok = m1 >= -1e-9 and m2 >= -1e-9; okW1 &= bool(ok)
    E = g * (dif ** 2).sum(); lead = g * al * al / 3 * n ** 3
    print('W1: K = %d, gamma_c = %.6f, n = %d: least |xi_k| - (c_R k - c_L r/(1-r)) = %.4f ; least |difference| - (alpha k - c4) = %.4f ; holds: %s ; slope |xi_k|/k at k = n-1: %.4f against c_R = %.4f ; difference slope %.4f against alpha = %.4f ; jump energy / n^3 = %.4f against the bound\'s gamma alpha^2/3 = %.4f' % (K, g, n, m1, m2, ok, abs(xi[n - 1]) / (n - 1), cR, dif[-2] / (n - 2), al, E / n ** 3, g * al * al / 3))
res = {}
for K in (1, 2):
    g = gc(K); ns = (100, 200, 400, 800); vals = [const(K, [g], n) for n in ns]; res[K] = vals
    print('K = %d at gamma_c = %.6f, elements %s: squared H1 constants %s ; ratios of successive values %s ; C^2/n^2 = %s ; %.0f s' % (K, g, ns, ', '.join('%.3f' % v for v in vals), ', '.join('%.4f' % (vals[i + 1] / vals[i]) for i in range(3)), ', '.join('%.5f' % (v / n ** 2) for v, n in zip(vals, ns)), time.time() - t00), flush=True)
for K, d in ((1, .05), (1, -.05), (2, .1), (2, -.1)):
    g = gc(K) + d; ns = (200, 400, 800); vals = [const(K, [g], n) for n in ns]; print('for comparison, K = %d at gamma_c %+.2f: %s ; last ratio %.4f' % (K, d, ', '.join('%.4e' % v for v in vals), vals[2] / vals[1]))
print('summary: W1 %s ; W2 %s ; W3 %s' % (okW1, 3.7 <= res[1][3] / res[1][2] <= 4.1, 3.7 <= res[2][3] / res[2][2] <= 4.1))
