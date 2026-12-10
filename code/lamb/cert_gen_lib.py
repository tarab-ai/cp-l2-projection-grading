# Note 311: the certificate in its second form (every inequality has the size of one period), for any fan pattern. Exact objects only; uses cert210_lib.
import sys, time
from fractions import Fraction as Q
from math import lcm
from multiprocessing import Pool
sys.path.insert(0, 'code/lamb')
from cert210_lib import *
def fine_floor(m, s, cells=3):   # exact sigma with T(theta) >= sigma for every theta: T is a sum over the layer's triangles of element matrices restricted to fine nodes, each at least (area/12) times the identity on its fine nodes (2 area/12 on a single apex)
    p = len(m); gb = sum(m) // p; Nc = cells * p; Nf = Nc * gb; mk = [m[k % p] for k in range(Nc)]; cum = [sum(mk[:k + 1]) for k in range(Nc)]; cnt = [Q(0)] * Nf; t = 0
    for kk in range(Nc): cnt[(s + cum[kk]) % Nf] += Q(2, 12)
    for kk in range(Nc):
        for j in range(mk[kk]): cnt[(s + t) % Nf] += Q(1, 12 * gb); cnt[(s + t + 1) % Nf] += Q(1, 12 * gb); t += 1
    return min(cnt)
def S_of(Tm, gb, below): return Tm + emb(below, gb).scale(Q(1, gb * gb))
def lower_poly(Tm, E, D, gb, below, Lnew, X, sigma):   # >= 0 for every theta implies Lnew <= Phi(below), provided S >= sigma
    S = S_of(Tm, gb, below); rho = E - S @ X; return D - Lnew - X.H @ E - E.H @ X + X.H @ S @ X - (rho.H @ rho).scale(1 / Q(sigma))
def upper_poly(Tm, E, D, gb, below, Unew, X):          # >= 0 for every theta implies Unew >= Phi(below)
    S = S_of(Tm, gb, below); return Unew - D + X.H @ E + E.H @ X - X.H @ S @ X
def final_poly(Tm, E, gb, L, om, W, Y, G, tau, sigma):   # >= 0 for every theta implies V* W~ V >= G W for every symbol between L and L + om below the fine line
    S = S_of(Tm, gb, L); eps = sup_norm(E - S @ Y) + Q(om) / (gb * gb) * sup_norm(Y); kappa = sup_norm(W) * eps * eps / (Q(tau) * Q(sigma) ** 2); p = W.shape[0]
    return (Y.H @ emb(W, gb) @ Y).scale(1 - Q(tau)) - W.scale(Q(G)) - ident(p, kappa), eps, kappa
def posdef(Re, Im):   # as in cert210_check
    n = len(Re); A = [[(Re[i][j], Im[i][j]) for j in range(n)] for i in range(n)]; prev = 1
    for k in range(n):
        pk, pim = A[k][k]
        if pim != 0 or pk <= 0: return False
        for i in range(k + 1, n):
            br, bi = A[k][i]
            for j in range(i, n):
                ar, ai = A[i][j]; cr, ci = A[k][j]; nr, r1 = divmod(ar * pk - (br * cr + bi * ci), prev); ni, r2 = divmod(ai * pk - (br * ci - bi * cr), prev); assert r1 == 0 and r2 == 0; A[i][j] = (nr, ni)
        prev = pk
    return True
def gpow(a, b, n):
    r, i = 1, 0
    for _ in range(n): r, i = r * a - i * b, r * b + i * a
    return r, i
def _chunk(args):
    Mi, n, d, Qd, mn, md, K, sign_a, ks = args
    for k in ks:
        a = sign_a * (K * K - k * k); b = 2 * k * K; c = K * K + k * k; pw = {}
        for j in Mi: pr, pi_ = gpow(a, b, abs(j)); pw[j] = (pr * c ** (d - abs(j)), (pi_ if j >= 0 else -pi_) * c ** (d - abs(j)))
        Nr = [[sum(Mi[j][x][y] * pw[j][0] for j in Mi) for y in range(n)] for x in range(n)]; Ni = [[sum(Mi[j][x][y] * pw[j][1] for j in Mi) for y in range(n)] for x in range(n)]; Dr = [[sum(-j * Mi[j][x][y] * pw[j][1] for j in Mi) for y in range(n)] for x in range(n)]; Di = [[sum(j * Mi[j][x][y] * pw[j][0] for j in Mi) for y in range(n)] for x in range(n)]; shift = K * mn * Qd * c ** d
        for sg in (1, -1):
            Re = [[md * K * Nr[x][y] + sg * md * Dr[x][y] - (shift if x == y else 0) for y in range(n)] for x in range(n)]; Im = [[md * K * Ni[x][y] + sg * md * Di[x][y] for y in range(n)] for x in range(n)]
            if not posdef(Re, Im): return (k, sign_a, sg)
    return None
def check(M, K, label, pool=None, quiet=False, t00=None):   # M(theta) > 0 for every theta, proved if True is returned: at the rational points theta_k of the circle (spacing at most 2/K) both M(theta_k) +- M'(theta_k)/K exceed lam2/(2 K^2)
    assert M.is_hermitian(); n = M.shape[0]; d = M.deg(); L2 = lam2(M); mu = L2 / (2 * K * K); Qd = lcm(*[x.denominator for A in M.c.values() for x in A.flat]); Mi = {j: [[int(x * Qd) for x in row] for row in A] for j, A in M.c.items()}; mn, md = mu.numerator, mu.denominator; t0 = time.time()
    step = max(1, (K + 1) // 24); jobs = [(Mi, n, d, Qd, mn, md, K, sa, list(range(k0, min(k0 + step, K + 1)))) for sa in (1, -1) for k0 in range(0, K + 1, step)]; res = pool.map(_chunk, jobs) if pool else [_chunk(j) for j in jobs]; bad = [r for r in res if r is not None]
    if not quiet: print(('%s: holds for every theta. Size %d, degree %d, second-derivative bound %.3e, K = %d, %d points with two exact tests each ; %.0f s' % (label, n, d, float(L2), K, 2 * (K + 1), time.time() - t0)) if not bad else ('%s: FAILS at (k, quarter, sign) = %s (K = %d)' % (label, bad[0], K)), flush=True)
    return not bad
