# Note 310: matrix Laurent polynomials in z = e^{i theta} with rational coefficients, and the exact blocks of one fan layer. No floating point enters any object built here.
import numpy as np
from fractions import Fraction as Q
from math import isqrt
def zeros(r, c):
    A = np.empty((r, c), dtype=object); A.fill(Q(0)); return A
class TP:
    def __init__(self, shape, c=None):
        self.shape = tuple(shape); self.c = {}
        for j, A in (c or {}).items():
            A = np.array(A, dtype=object); assert A.shape == self.shape
            if any(x != 0 for x in A.flat): self.c[int(j)] = A
    def __add__(self, o):
        assert self.shape == o.shape; out = {j: A.copy() for j, A in self.c.items()}
        for j, A in o.c.items(): out[j] = out[j] + A if j in out else A.copy()
        return TP(self.shape, out)
    def __neg__(self): return TP(self.shape, {j: -A for j, A in self.c.items()})
    def __sub__(self, o): return self + (-o)
    def scale(self, q): return TP(self.shape, {j: A * Q(q) for j, A in self.c.items()})
    def __matmul__(self, o):
        assert self.shape[1] == o.shape[0]; out = {}
        for j, A in self.c.items():
            for k, B in o.c.items(): Pm = A.dot(B); out[j + k] = out[j + k] + Pm if j + k in out else Pm
        return TP((self.shape[0], o.shape[1]), out)
    @property
    def H(self): return TP((self.shape[1], self.shape[0]), {-j: A.T.copy() for j, A in self.c.items()})   # adjoint on the unit circle (coefficients are real)
    def f(self, th):
        out = np.zeros(self.shape, complex)
        for j, A in self.c.items(): out += A.astype(float) * np.exp(1j * j * th)
        return out
    def deg(self): return max([abs(j) for j in self.c], default=0)
    def ent(self, a, b): return TP((1, 1), {j: A[a:a + 1, b:b + 1] for j, A in self.c.items()})
    def is_hermitian(self): return all((-j in self.c and (self.c[-j] == A.T).all()) for j, A in self.c.items())
    def dump(self): return {str(j): [[str(x) for x in row] for row in A] for j, A in sorted(self.c.items())}
    @staticmethod
    def load(shape, d): return TP(shape, {int(j): [[Q(x) for x in row] for row in A] for j, A in d.items()})
def smul(sc, M):   # scalar (1 x 1) polynomial times matrix polynomial
    out = {}
    for j, a in sc.c.items():
        for k, B in M.c.items(): Pm = B * a[0, 0]; out[j + k] = out[j + k] + Pm if j + k in out else Pm
    return TP(M.shape, out)
def block(rows):
    R = sum(r[0].shape[0] for r in rows); C = sum(x.shape[1] for x in rows[0]); out = {}; r0 = 0
    for row in rows:
        c0 = 0
        for X in row:
            for j, A in X.c.items():
                if j not in out: out[j] = zeros(R, C)
                out[j][r0:r0 + X.shape[0], c0:c0 + X.shape[1]] = A
            c0 += X.shape[1]
        r0 += row[0].shape[0]
    return TP((R, C), out)
def ident(n, q=1):
    A = zeros(n, n)
    for i in range(n): A[i, i] = Q(q)
    return TP((n, n), {0: A})
def emb(Y, gb):   # a matrix on a line that is invariant under the shift by one cell, symbol Y per cell: its symbol with respect to cells gb times as long
    p = Y.shape[0]; out = {}
    for j, A in Y.c.items():
        for c in range(gb):
            c2 = (c + j) % gb; w = (c + j) // gb
            if w not in out: out[w] = zeros(p * gb, p * gb)
            out[w][c * p:(c + 1) * p, c2 * p:(c2 + 1) * p] += A
    return TP((p * gb, p * gb), out)
def exact_blocks(m, s, cells=5):   # one fan layer, as fe_patfp.layer_blocks, in fractions: segment triangles of area 1, fan triangles of area 1/gb
    p = len(m); gb = sum(m) // p; assert sum(m) == p * gb; Nc = cells * p; Nf = Nc * gb; mk = [m[k % p] for k in range(Nc)]; cum = [sum(mk[:k + 1]) for k in range(Nc)]
    Mcc = zeros(Nc, Nc); Mfc = zeros(Nf, Nc); Mff = zeros(Nf, Nf)
    def add(tri, A):
        for a in range(3):
            for b in range(3):
                w = A / 12 * (2 if a == b else 1); (ta, ia), (tb, ib) = tri[a], tri[b]
                if ta == 'c' and tb == 'c': Mcc[ia, ib] += w
                elif ta == 'f' and tb == 'f': Mff[ia, ib] += w
                elif ta == 'f' and tb == 'c': Mfc[ia, ib] += w
    for kk in range(Nc): add([('c', kk), ('c', (kk + 1) % Nc), ('f', (s + cum[kk]) % Nf)], Q(1))
    t = 0
    for kk in range(Nc):
        for j in range(mk[kk]): add([('c', kk), ('f', (s + t) % Nf), ('f', (s + t + 1) % Nf)], Q(1, gb)); t += 1
    q = p * gb; c0 = cells // 2
    def blk(Mx, rs, cs):
        for j in (-2, 2): assert all(x == 0 for x in Mx[c0 * rs:(c0 + 1) * rs, (c0 + j) * cs:(c0 + j + 1) * cs].flat)
        return TP((rs, cs), {j: Mx[c0 * rs:(c0 + 1) * rs, (c0 + j) * cs:(c0 + j + 1) * cs] for j in (-1, 0, 1)})
    return p, gb, blk(Mcc, p, p), blk(Mfc, q, p), blk(Mff, q, q)
def bottom_rowsum(gb):   # largest row sum of the block of the last line in the bottom strip (parallel diagonals, triangles of area gb/(gb - 1) in the units of a next layer): each node in three triangles, one shared with each neighbour
    a = Q(gb, gb - 1); return 3 * a / 6 + 2 * a / 12
def rowsum_bound(X):   # an upper bound of the largest eigenvalue of X(theta) for every theta when X is Hermitian: largest sum of absolute values in a row over all coefficients
    return max(sum(abs(A[i, k]) for A in X.c.values() for k in range(X.shape[1])) for i in range(X.shape[0]))
def sqrt_up(q, digits=12):   # a rational number that is at least the square root of q
    q = Q(q); n = -((-q.numerator * 10 ** (2 * digits)) // q.denominator); return Q(isqrt(n) + 1, 10 ** digits)
def norm_up(A):   # an upper bound of the spectral norm of a rational matrix: the smaller of the Frobenius norm and sqrt(largest column sum times largest row sum)
    fro2 = sum(x * x for x in A.flat); r = max(sum(abs(x) for x in row) for row in A); c = max(sum(abs(x) for x in col) for col in A.T); return min(sqrt_up(fro2), sqrt_up(r * c))
def sup_norm(X): return sum(norm_up(A) for A in X.c.values())                      # sup over theta of the spectral norm, bounded
def lam2(X): return sum(j * j * norm_up(A) for j, A in X.c.items())                # bound of the second derivative in theta
def det2(W): return W.ent(0, 0) @ W.ent(1, 1) - W.ent(0, 1) @ W.ent(1, 0)
def adj2(W): return block([[W.ent(1, 1), -W.ent(0, 1)], [-W.ent(1, 0), W.ent(0, 0)]])
def roundup(x, sig=2):   # a rational with sig significant decimal digits that is at least the float x > 0
    import math
    e = math.floor(math.log10(x)) - (sig - 1); mant = math.ceil(x / 10 ** e); return Q(mant) * Q(10) ** e
def rat(x, digits=9): return Q(int(round(float(x) * 10 ** digits)), 10 ** digits)
def chain_matrices(Tm, E, D, gb, below, Lnew):   # lower step: Lnew <= Phi(below) for every theta iff this Hermitian polynomial is positive semidefinite (and its leading block positive definite)
    S = Tm + emb(below, gb).scale(Q(1, gb * gb)); return block([[S, E], [E.H, D - Lnew]])
def upper_matrix(Tm, E, D, gb, below, Unew, X):   # upper step: Unew >= Phi(below) for every theta if this 2 x 2 polynomial is positive semidefinite (X any test matrix)
    S = Tm + emb(below, gb).scale(Q(1, gb * gb)); return Unew - D + X.H @ E + E.H @ X - X.H @ S @ X
def final_matrix(Tm, E, gb, L, W, U, G):   # the step grows by G in the weight W for the symbol L below the fine line if this is positive semidefinite
    S = Tm + emb(L, gb).scale(Q(1, gb * gb)); Wt = emb(W, gb); dl = det2(W); SU = S @ U; K = U.H @ E; return block([[Wt, smul(dl, SU)], [smul(dl, SU.H), smul(dl, K @ adj2(W) @ K.H).scale(1 / Q(G))]])
