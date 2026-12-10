# Reviewer's own check of note 308 Steps 0-2 (patterned fans) and of 310's bottom-strip geometry.
# Own mesh builder from the definition in 308:9 / 293:7 (imports nothing of the agent's). numpy/scipy, floats.
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from fractions import Fraction as Fr
t0 = time.time()
def P(*a): print(*a, '; %.0f s' % (time.time() - t0), flush=True)

def mesh(pat, s, g, N0, n):
    """Lines y_i = g^-i, N_i = N0 g^i nodes, node k of line i carries fan pat[k % p]; segment (k,k+1) has apex
    at fine index s + pat[0]+...+pat[k] (unwrapped).  Strip under line n cut by parallel diagonals; bottom line y=0."""
    p = len(pat); assert sum(pat) == p * g and N0 % p == 0
    N = [N0 * g ** i for i in range(n + 1)]
    off = [0]
    for i in range(n + 1): off.append(off[-1] + N[i])
    off.append(off[-1] + N[n])                      # bottom line, index n+1
    def node(line, k):
        M = N[line] if line <= n else N[n]
        return off[line] + (k % M)
    def xy(line, k):
        if line <= n: return (k / N[line], float(g) ** -line)
        return (k / N[n], 0.0)
    tris = []; layer = []
    for i in range(n):
        Nc = N[i]; Nf = N[i + 1]
        cum = []; c = s
        for k in range(Nc): c += pat[k % p]; cum.append(c)
        for k in range(Nc):
            a_prev = cum[k - 1] if k > 0 else cum[Nc - 1] - Nf
            for j in range(a_prev, cum[k]): tris.append(((i, k), (i + 1, j), (i + 1, j + 1))); layer.append(i)
            tris.append(((i, k), (i, k + 1), (i + 1, cum[k]))); layer.append(i)
    for k in range(N[n]):   # rectangle [k,k+1] x [0, y_n], diagonal from (k,bottom) to (k+1,top)
        tris.append(((n + 1, k), (n + 1, k + 1), (n, k + 1))); layer.append(n)
        tris.append(((n + 1, k), (n, k + 1), (n, k))); layer.append(n)
    return N, off, tris, layer, node, xy

def assemble(N, off, tris, layer, node, xy, only=None):
    nn = off[-1]; I = []; J = []; V = []
    for t, L in zip(tris, layer):
        if only is not None and L not in only: continue
        P3 = [xy(*v) for v in t]
        # unwrap x for periodicity: shift vertices so they lie within 1/2 of the first
        x0 = P3[0][0]; Q = []
        for (x, y) in P3:
            while x - x0 > .5: x -= 1
            while x0 - x > .5: x += 1
            Q.append((x, y))
        A = abs((Q[1][0] - Q[0][0]) * (Q[2][1] - Q[0][1]) - (Q[2][0] - Q[0][0]) * (Q[1][1] - Q[0][1])) / 2
        assert A > 0, (t, Q)
        ids = [node(*v) for v in t]
        for a in range(3):
            for b in range(3):
                I.append(ids[a]); J.append(ids[b]); V.append(A / 6 if a == b else A / 12)
    return sp.csr_matrix((V, (I, J)), shape=(nn, nn))

def run(name, pat, s, g, N0, ns):
    D0s = []
    for n in ns:
        N, off, tris, layer, node, xy = mesh(pat, s, g, N0, n)
        lines = lambda a: np.arange(off[a], off[a + 1])
        lineof = np.zeros(off[-1], int)
        for a in range(n + 2): lineof[off[a]:off[a + 1]] = a
        # conformity: every edge shared by at most two triangles, area sums to 1
        M = assemble(N, off, tris, layer, node, xy)
        tot = M.sum()            # sum of all mass entries = |Omega|
        # Step 1: block tridiagonal by lines
        Mc = M.tocoo(); spread = np.max(np.abs(lineof[Mc.row] - lineof[Mc.col]))
        # Step 0: every node of lines 0,1 a vertex of a layer-0 triangle; Gram matrix on layer 0 of those hats PD
        M0 = assemble(N, off, tris, layer, node, xy, only={0}).tocsc()
        idx = np.concatenate([lines(0), lines(1)])
        G0 = M0[idx][:, idx].toarray(); ev0 = np.linalg.eigvalsh(G0).min()
        others = M0.copy(); others = others.tolil(); nzo = M0[np.setdiff1d(np.arange(off[-1]), idx)].nnz
        # Step 2: D0 from layer 0 only; record it to compare across n
        D0 = M[lines(0)][:, lines(0)].toarray(); D0s.append(D0)
        # solve with load f = 1 on line 0 (Step 0's load), then check Step 1's recursion and Step 2's bound
        f = np.zeros(off[-1]); f[lines(0)] = 1.0
        x = spl.spsolve(M.tocsc(), f); res = np.abs(M @ x - f).max()
        xs = [x[lines(a)] for a in range(n + 2)]
        # Schur complements from the bottom, dense (small n only)
        Mcsr = M.tocsr(); S = [None] * (n + 2)
        S[n + 1] = Mcsr[lines(n + 1)][:, lines(n + 1)].toarray()
        worst_rec = 0; worst_SD = 1e9
        for a in range(n, -1, -1):
            Da = Mcsr[lines(a)][:, lines(a)].toarray(); Ea = Mcsr[lines(a + 1)][:, lines(a)].toarray()
            S[a] = Da - Ea.T @ np.linalg.solve(S[a + 1], Ea)
            worst_SD = min(worst_SD, np.linalg.eigvalsh(Da - S[a]).min() / np.abs(Da).max())
            assert np.linalg.eigvalsh(S[a]).min() > 0
            pred = -np.linalg.solve(S[a + 1], Ea @ xs[a])
            worst_rec = max(worst_rec, np.abs(pred - xs[a + 1]).max() / np.abs(xs[a + 1]).max())
        normD0 = np.linalg.norm(D0, 2); lhs = np.linalg.norm(xs[0]); rhs = np.linalg.norm(f[lines(0)]) / normD0
        rec0 = np.abs(S[0] @ xs[0] - f[lines(0)]).max()
        # strip geometry, in units of the (virtual) layer-n segment triangle: area (1/N_n)(y_n - y_n/g)/2
        Ms = assemble(N, off, tris, layer, node, xy, only={n}).tocsr()
        PP = Ms[lines(n)][:, lines(n)].toarray()
        seg = (1 / N[n]) * (g ** -n - g ** -(n + 1)) / 2
        cnt = np.zeros(N[n], int)
        for t, L in zip(tris, layer):
            if L == n:
                for v in t:
                    if v[0] == n: cnt[v[1] % N[n]] += 1
        rs_strip = PP.sum(1).max() / seg
        # fan-layer coarse block row sums, layer n-1 in its own units
        Ml = assemble(N, off, tris, layer, node, xy, only={n - 1}).tocsr()
        Dl = Ml[lines(n - 1)][:, lines(n - 1)].toarray(); segl = (1 / N[n - 1]) * (g ** -(n - 1) - g ** -n) / 2
        rs_fan = Dl.sum(1).max() / segl
        # Schur of strip onto line n against PP and beta
        Bn = Ms[lines(n + 1)][:, lines(n + 1)].toarray(); En = Ms[lines(n + 1)][:, lines(n)].toarray()
        Cn = PP - En.T @ np.linalg.solve(Bn, En)
        P('%s n=%d: unknowns %d, area %.15f, line spread %d ; Step 0: layer-0 Gram of lines 0,1 least eig %.3e, other hats on layer 0 nnz %d ;'
          ' Step 1: residual %.1e, recursion err %.1e, min eig(D_i - S_i)/max|D_i| %.1e ; Step 2: S0 x0 = f0 err %.1e, |x0| %.6g >= |f0|/|D0| %.6g: %s ;'
          ' strip: triangles per line-n node %s, PP row sum %.12f (4/5 = .8), eig range of C_n/seg [%.4f, %.4f] ; fan-layer D row sum %.12f (7/9 = %.12f)'
          % (name, n, off[-1], tot, spread, ev0, nzo, res, worst_rec, worst_SD, rec0, lhs, rhs, lhs >= rhs, sorted(set(cnt)), rs_strip,
             np.linalg.eigvalsh(Cn).min() / seg, np.linalg.eigvalsh(Cn).max() / seg, rs_fan, 7 / 9))
    P('%s: D0 identical across n %s: %s' % (name, ns, all(np.array_equal(D0s[0], d) for d in D0s)))

run('(2,10) off -1 ratio 6', (2, 10), -1, 6, 4, [2, 3])
run('(2,10) off -1 ratio 6, N0=2', (2, 10), -1, 6, 2, [2, 3])
run('period-13 ratio 5 (round-12 best)', (1, 1, 1, 5, 2, 1, 39, 1, 11, 1, 0, 1, 1), 8, 5, 13, [2])
# the weight's upper bound: largest eigenvalue of W(theta) for 𝒲 of 310:122 (diag 194/515, 1; nbr 142/907; second-kind nbrs -2/485)
th = np.linspace(0, 2 * np.pi, 20001); mx = 0; mn = 9
for t in th:
    z = np.exp(1j * t)
    W = np.array([[194 / 515, 142 / 907 * (1 + np.conj(z))], [142 / 907 * (1 + z), 1 - 2 / 485 * (z + np.conj(z))]])
    e = np.linalg.eigvalsh(W); mx = max(mx, e.max()); mn = min(mn, e.min())
P('weight symbol (one of the two orientations of the neighbour coupling): eigenvalues in [%.6f, %.6f] on 20001 angles; 310 states [1/5, 1.4045]' % (mn, mx))
