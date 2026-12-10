# Note 310 (written before it was run): the exact check. Reads the rational data of code/lamb/cert210.json; uses integers only for every inequality.
import sys, json, time
from fractions import Fraction as Q
from math import lcm
sys.path.insert(0, 'code/lamb')
from cert210_lib import *
t00 = time.time()
def posdef(Re, Im):   # Hermitian matrix with Gaussian-integer entries Re + i Im: all leading principal minors positive (fraction-free elimination; every division is exact and is checked)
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
def gpow(a, b, n):   # (a + i b)^n
    r, i = 1, 0
    for _ in range(n): r, i = r * a - i * b, r * b + i * a
    return r, i
def check(M, kappa, K, label, quiet=False):   # M(theta) >= kappa for every theta, proved if True is returned
    assert M.is_hermitian(); n = M.shape[0]; d = M.deg(); L2 = lam2(M); mu = Q(kappa) + L2 / (2 * K * K); Qd = lcm(*[x.denominator for A in M.c.values() for x in A.flat]); Mi = {j: [[int(x * Qd) for x in row] for row in A] for j, A in M.c.items()}; mn, md = mu.numerator, mu.denominator; pts = 0
    for sign_a in (1, -1):
        for k in range(K + 1):
            a = sign_a * (K * K - k * k); b = 2 * k * K; c = K * K + k * k; pw = {}
            for j in Mi: pr, pi_ = gpow(a, b, abs(j)); pw[j] = (pr * c ** (d - abs(j)), (pi_ if j >= 0 else -pi_) * c ** (d - abs(j)))
            Nr = [[sum(Mi[j][x][y] * pw[j][0] for j in Mi) for y in range(n)] for x in range(n)]; Ni = [[sum(Mi[j][x][y] * pw[j][1] for j in Mi) for y in range(n)] for x in range(n)]
            Dr = [[sum(-j * Mi[j][x][y] * pw[j][1] for j in Mi) for y in range(n)] for x in range(n)]; Di = [[sum(j * Mi[j][x][y] * pw[j][0] for j in Mi) for y in range(n)] for x in range(n)]; shift = K * mn * Qd * c ** d
            for sg in (1, -1):
                Re = [[md * K * Nr[x][y] + sg * md * Dr[x][y] - (shift if x == y else 0) for y in range(n)] for x in range(n)]; Im = [[md * K * Ni[x][y] + sg * md * Di[x][y] for y in range(n)] for x in range(n)]
                if not posdef(Re, Im):
                    if not quiet: print('%s: FAILS at the point k = %d of the %s quarter, sign %d (K = %d)' % (label, k, 'first' if sign_a == 1 else 'second', sg, K), flush=True)
                    return False
            pts += 1
    if not quiet: print('%s: holds for every theta. Size %d, degree %d, kappa = %s, second-derivative bound %.6f, K = %d, %d points with two exact tests each ; %.0f s' % (label, n, d, kappa, float(L2), K, pts, time.time() - t00), flush=True)
    return True
if __name__ == '__main__':
    cert = json.load(open('code/lamb/cert210.json')); m = tuple(cert['m']); s = cert['s']; p, gb, D, E, Tm = exact_blocks(m, s); beta = Q(cert['beta']); Chat = TP.load((p, p), cert['Chat']); eta = [Q(x) for x in cert['eta']]; etb = [Q(x) for x in cert['etabar']]; Xs = [TP.load((p * gb, p), d) for d in cert['X']]; W = TP.load((p, p), cert['W']); G = Q(cert['G']); U = TP.load((p * gb, p), cert['U']); J = len(eta); Kc = cert['K_chain']; Kf = cert['K_final']; ok = []
    print('pattern %s, offset %d, layer ratio %d ; beta = %s against the row sums %s (fan layer) and %s (bottom strip): %s ; Chat, W Hermitian: %s %s ; levels J = %d ; G = %s' % (m, s, gb, beta, rowsum_bound(D), bottom_rowsum(gb), beta >= rowsum_bound(D) and beta >= bottom_rowsum(gb), Chat.is_hermitian(), W.is_hermitian(), J, G)); ok.append(beta >= rowsum_bound(D) and beta >= bottom_rowsum(gb))
    lo_prev = TP((p, p)); hi_prev = ident(p, beta)
    for j in range(J):
        Lj = Chat - ident(p, eta[j]); Uj = Chat + ident(p, etb[j])
        ok.append(check(chain_matrices(Tm, E, D, gb, lo_prev, Lj), 0, max(50, 4 * Kc[j][0]), 'lower level %d (eta = %s)' % (j + 1, eta[j])))
        ok.append(check(upper_matrix(Tm, E, D, gb, hi_prev, Uj, Xs[j]), 0, max(50, 4 * Kc[j][1]), 'upper level %d (eta-bar = %s)' % (j + 1, etb[j])))
        lo_prev, hi_prev = Lj, Uj
    ok.append(all(eta[j + 1] <= eta[j] for j in range(J - 1))); w0 = Q(1, 5); ok.append(check(W - ident(p, w0), 0, 50, 'weight at least %s' % w0)); w1 = sup_norm(W)
    om = eta[-1] + etb[-1]; dl = det2(W); dmax = sum(abs(A[0, 0]) for A in dl.c.values()); ups = sup_norm(U); kappa = dmax * om * ups / (gb * gb)
    ok.append(check(final_matrix(Tm, E, gb, lo_prev, W, U, G), kappa, max(50, 4 * Kf), 'final step, growth %s (omega = %s, kappa = %.3e)' % (G, om, float(kappa))))
    print('ALL INEQUALITIES HOLD: %s ; weight between %s and %.4f ; total %.0f s' % (all(ok), w0, float(w1), time.time() - t00), flush=True)
    # controls: the check must be able to say no
    c1 = check(final_matrix(Tm, E, gb, lo_prev, W, U, Q(104, 100)), kappa, max(50, 4 * Kf), 'control', quiet=True); Lbad = Chat - ident(p, eta[-1] / 2); c2 = check(chain_matrices(Tm, E, D, gb, Chat - ident(p, eta[-2]), Lbad), 0, max(50, 4 * Kc[-1][0]), 'control', quiet=True)
    print('controls: final step with G = 104/100 passes: %s ; last lower level with half its eta passes: %s ; %.0f s' % (c1, c2, time.time() - t00), flush=True)
