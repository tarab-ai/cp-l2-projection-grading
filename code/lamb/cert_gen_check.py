# Note 311 (written before it was run): exact check of a certificate in the second form. argv: data file, safety factor for the grids, workers.
import sys, json, time
from fractions import Fraction as Q
sys.path.insert(0, 'code/lamb')
from cert_gen_lib import *
if __name__ == '__main__':
    t00 = time.time(); cert = json.load(open(sys.argv[1])); fac = int(sys.argv[2]) if len(sys.argv) > 2 else 2; pool = Pool(int(sys.argv[3])) if len(sys.argv) > 3 else None
    m = tuple(cert['m']); s = cert['s']; p, gb, D, E, Tm = exact_blocks(m, s); q = p * gb; beta = Q(cert['beta']); sigma = Q(cert['sigma']); Chat = TP.load((p, p), cert['Chat']); eta = [Q(x) for x in cert['eta']]; etb = [Q(x) for x in cert['etabar']]; Xlo = [TP.load((q, p), d) for d in cert['Xlo']]; Xhi = [TP.load((q, p), d) for d in cert['Xhi']]; W = TP.load((p, p), cert['W']); w0 = Q(cert['w0']); G = Q(cert['G']); tau = Q(cert['tau']); Y = TP.load((q, p), cert['Y']); R = TP.load((p, p), cert['R']); J = len(eta); KK = lambda k: max(50, fac * k); I = lambda x: ident(p, x); ok = []
    a0 = beta >= rowsum_bound(D) and beta >= bottom_rowsum(gb); a1 = sigma <= fine_floor(m, s) and sigma > 0; a2 = all(eta[j + 1] <= eta[j] for j in range(J - 1)); a3 = set(R.c) == {0} and all(R.c[0][a, b] == 0 for a in range(p) for b in range(a)) and all(R.c[0][a, a] != 0 for a in range(p)); a4 = 0 < tau < 1 and G > 0; ok += [a0, a1, a2, a3, a4]
    print('pattern %s, offset %d, layer ratio %d ; beta = %s is at least the row sums: %s ; sigma = %s is at most the floor of T: %s ; eta decreasing: %s ; R triangular with nonzero diagonal: %s ; levels J = %d ; G = %s, tau = %s' % (m, s, gb, beta, a0, sigma, a1, a2, a3, J, G, tau), flush=True)
    ok.append(check(Chat - I(eta[0]), KK(cert['K_c0']), 'Chat - eta_1 positive', pool)); lo_prev = TP((p, p)); hi_prev = I(beta)
    for j in range(J):
        Lj = Chat - I(eta[j]); Uj = Chat + I(etb[j]); ok.append(check(lower_poly(Tm, E, D, gb, lo_prev, Lj, Xlo[j], sigma), KK(cert['K_chain'][j][0]), 'lower level %d (eta = %s)' % (j + 1, eta[j]), pool)); ok.append(check(upper_poly(Tm, E, D, gb, hi_prev, Uj, Xhi[j]), KK(cert['K_chain'][j][1]), 'upper level %d (eta-bar = %s)' % (j + 1, etb[j]), pool)); lo_prev, hi_prev = Lj, Uj
    ok.append(check(W - I(w0), KK(cert['K_w']), 'weight at least %s' % w0, pool)); om = eta[-1] + etb[-1]; Nf, eps, kappa = final_poly(Tm, E, gb, lo_prev, om, W, Y, G, tau, sigma); ok.append(check(R.H @ Nf @ R, KK(cert['K_final']), 'final step, growth %s (omega = %.3e, eps = %.3e, kappa = %.3e)' % (G, float(om), float(eps), float(kappa)), pool))
    print('ALL INEQUALITIES HOLD: %s ; weight between %s and %.4f ; total %.0f s' % (all(ok), w0, float(sup_norm(W)), time.time() - t00), flush=True)
    Gbad = G + Q(1, 100); c1 = check(R.H @ final_poly(Tm, E, gb, lo_prev, om, W, Y, Gbad, tau, sigma)[0] @ R, KK(cert['K_final']), 'control', pool, quiet=True); c2 = check(lower_poly(Tm, E, D, gb, Chat - I(eta[-2]) if J > 1 else TP((p, p)), Chat - I(eta[-1] / 2), Xlo[-1], sigma), KK(cert['K_chain'][-1][0]), 'control', pool, quiet=True)
    print('controls: final step with G = %s passes: %s ; last lower level with half its eta passes: %s ; %.0f s' % (Gbad, c1, c2, time.time() - t00), flush=True)
