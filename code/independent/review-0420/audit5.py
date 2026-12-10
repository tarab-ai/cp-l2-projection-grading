# Reviewer's independent exact re-check of 311's "second form" certificates (cert5.json: period 13, cert5b.json: period 12; also
# cert210b if given). Imports nothing of the agent's: own blocks from the reviewer's geometric mesh (review-0330/audit.py, own code),
# own supercell embedding, own polynomial algebra and own exact LDL* at rational points of the circle. Reads only the DATA file.
# The inequalities are rebuilt from 311's text (items 1-4) and 310 (start, levels), not from the agent's code.
import sys, json, time
sys.path.insert(0, 'reports/review-0330')
from audit import *          # reviewer's own code from 03:30 (F = Fraction)
from fractions import Fraction as F

def LP(d): return {int(j): [[F(x) for x in r] for r in A] for j, A in d.items()}
def deg(Pp): return max(abs(j) for j in Pp) if Pp else 0
def supn(Pp): return sum(fro_up(A) for A in Pp.values())     # rigorous upper bound of sup_theta ||P(theta)||

if __name__ == '__main__':
    cert = json.load(open(sys.argv[1])); scale = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    pat = tuple(cert['m']); s = cert['s']
    p, g, D, E, T, Et = layer_symbols(pat, s)
    q = p * g
    P('%s: own blocks p=%d gamma=%d ; Hermitian D,T %s %s ; E^H == coarse-fine %s' % (sys.argv[1], p, g, herm_ok(D), herm_ok(T), padj(E) == Et))
    Chat = LP(cert['Chat']); W = LP(cert['W']); Y = LP(cert['Y']); R = LP(cert['R'])
    Xlo = [LP(x) for x in cert['Xlo']]; Xhi = [LP(x) for x in cert['Xhi']]
    eta = [F(x) for x in cert['eta']]; etb = [F(x) for x in cert['etabar']]
    G = F(cert['G']); tau = F(cert['tau']); beta = F(cert['beta']); sigma = F(cert['sigma']); w0 = F(cert['w0']); J = len(eta)
    # side conditions, from my own blocks / geometry
    rs = max(sum(abs(A[i][k]) for A in D.values() for k in range(p)) for i in range(p))
    a = F(g, g - 1); strip = a / 2 + 2 * a / 12              # verified geometrically in steps012.out
    floorT = min(T[0][i][i] for i in range(q)) / 2            # T >= diag(sum area/12) = diag(T_0)/2 (element matrices (|T|/12)(I+J))
    R0 = R[0]
    side = [beta >= rs, beta >= strip, 0 < sigma <= floorT, all(eta[j + 1] <= eta[j] for j in range(J - 1)),
            set(R) == {0} and all(R0[i][k] == 0 for i in range(p) for k in range(i)) and all(R0[i][i] != 0 for i in range(p)), 0 < tau < 1,
            herm_ok(Chat), herm_ok(W)]
    P('side: beta %s >= D row sums %s: %s ; >= strip %s: %s ; sigma %s <= floor(T) %s: %s ; eta decreasing %s ; R triangular nonsingular %s ; tau ok %s ; Chat, W Hermitian %s %s'
      % (beta, rs, side[0], strip, side[1], sigma, floorT, side[2], side[3], side[4], side[5], side[6], side[7]))
    ok = list(side)
    g2 = F(1, g * g); I = lambda x: pid(p, x)
    def S_of(C): return padd(T, pscale(supercell(C, g), g2)) if C else T
    Kd = lambda k: max(60, 5 * k) * scale
    ok.append(check(padd(Chat, I(eta[0]), -1), 0, Kd(cert['K_c0']), 'Chat - eta1 >= 0'))
    lo, hi = {}, I(beta)
    for j in range(J):
        Lj = padd(Chat, I(eta[j]), -1); Uj = padd(Chat, I(etb[j]))
        # item 1: D - L_new - X*E - E*X + X*SX - rho*rho/sigma >= 0, S = T + emb(L_prev)/g^2, rho = E - S X
        S = S_of(lo); X = Xlo[j]; SX = pmul(S, X); rho = padd(E, SX, -1)
        Ml = padd(padd(D, Lj, -1), padd(pmul(padj(X), E), pmul(padj(E), X)), -1)
        Ml = padd(padd(Ml, pmul(padj(X), SX)), pscale(pmul(padj(rho), rho), 1 / sigma), -1)
        ok.append(check(Ml, 0, Kd(cert['K_chain'][j][0]), 'lower %d (deg %d)' % (j + 1, deg(Ml))))
        # item 2 (310): U_new - D + X*E + E*X - X*SX >= 0, S = T + emb(U_prev)/g^2
        S = S_of(hi); X = Xhi[j]
        Mu = padd(padd(padd(Uj, D, -1), padd(pmul(padj(X), E), pmul(padj(E), X))), pmul(pmul(padj(X), S), X), -1)
        ok.append(check(Mu, 0, Kd(cert['K_chain'][j][1]), 'upper %d (deg %d)' % (j + 1, deg(Mu))))
        lo, hi = Lj, Uj
    ok.append(check(padd(W, I(w0), -1), 0, Kd(cert['K_w']), 'W >= w0'))
    # item 3: (1-tau) Y*W~Y - G W - kappa >= 0, kappa = sup||W|| eps^2/(tau sigma^2), eps = sup||E - S_L Y|| + (omega/g^2) sup||Y||
    om = eta[-1] + etb[-1]; SL = S_of(lo); Wt = supercell(W, g)
    eps = supn(padd(E, pmul(SL, Y), -1)) + om * g2 * supn(Y); kappa = supn(W) * eps * eps / (tau * sigma * sigma)
    YWY = pmul(pmul(padj(Y), Wt), Y)
    def final(Gv):
        N = padd(pscale(YWY, 1 - tau), pscale(W, Gv), -1)
        N = padd(N, I(kappa), -1)
        return pmul(pmul(padj(R), N), R)                                # item 4: congruence
    Nf = final(G)
    P('final: omega %.3e ; my eps %.4e ; my kappa %.4e ; degree %d' % (float(om), float(eps), float(kappa), deg(Nf)))
    ok.append(check(Nf, 0, Kd(cert['K_final']), 'final G=%s' % G))
    P('ALL (%s): %s' % (sys.argv[1], all(ok)))
    Gc = G + F(1, 100)
    P('control: final with G=%s passes: %s' % (Gc, check(final(Gc), 0, Kd(cert['K_final']), 'control final')))
    # control: last lower level with half its eta
    Lh = padd(Chat, I(eta[-1] / 2), -1); Lp = padd(Chat, I(eta[-2]), -1); S = S_of(Lp); X = Xlo[-1]; SX = pmul(S, X); rho = padd(E, SX, -1)
    Ml = padd(padd(D, Lh, -1), padd(pmul(padj(X), E), pmul(padj(E), X)), -1)
    Ml = padd(padd(Ml, pmul(padj(X), SX)), pscale(pmul(padj(rho), rho), 1 / sigma), -1)
    P('control: last lower with half eta passes: %s' % check(Ml, 0, Kd(cert['K_chain'][-1][0]), 'control lower'))
