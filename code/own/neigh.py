# Own check (paper thread): largest ratio of diameters (and of sqrt areas) between triangles that share a vertex,
# on the mesh M_2 (layers 0, 1 and the bottom strip) of each family exactly as defined. Uses only the definition.
import math, itertools
def mesh(g, m, s, N0, n=2):
    p = len(m); tris = []
    for i in range(n):
        Ni, Nf = N0 * g**i, N0 * g**(i + 1); yc, yf = g**-i, g**-(i + 1)
        c = {}; acc = s
        for k in range(0, Ni + p): acc += m[k % p]; c[k] = acc
        c[-1] = c[p - 1] - p * g
        C = lambda k: (k / Ni, yc); F = lambda j: (j / Nf, yf)
        for k in range(Ni):
            tris.append((C(k), C(k + 1), F(c[k])))
            for j in range(c[k - 1], c[k]): tris.append((C(k), F(j), F(j + 1)))
    Nn = N0 * g**n; yn = g**-n
    for k in range(Nn):
        P = lambda k: (k / Nn, yn); B = lambda k: (k / Nn, 0.0)
        tris += [(P(k), P(k + 1), B(k)), (P(k + 1), B(k + 1), B(k))]
    return tris
key = lambda v: (round(v[0] % 1.0, 9) % 1.0, round(v[1], 12))
diam = lambda t: max(math.dist(a, b) for a, b in itertools.combinations(t, 2))
area = lambda t: abs((t[1][0]-t[0][0])*(t[2][1]-t[0][1]) - (t[2][0]-t[0][0])*(t[1][1]-t[0][1])) / 2
if __name__ == '__main__':
  for name, g, m, s, N0 in [('A', 6, (2, 10), -1, 4), ('B', 5, (1,1,1,5,2,1,39,1,11,1,0,1,1), 8, 13), ('B1', 5, (1,3,1,1,5,1,36,4,1,1,6,0), 6, 12), ('uniform 5', 5, (5,), 0, 4), ('uniform 6', 6, (6,), 0, 4)]:
      T = mesh(g, m, s, N0); tot = sum(area(t) for t in T)
      at = {}
      for idx, t in enumerate(T):
          for v in t: at.setdefault(key(v), []).append(idx)
      rd = ra = 0
      for v, L in at.items():
          ds = [diam(T[i]) for i in L]; ar = [math.sqrt(area(T[i])) for i in L]
          rd = max(rd, max(ds) / min(ds)); ra = max(ra, max(ar) / min(ar))
      print('%s: gamma %d, N0 %d, n = 2: %d triangles, total area %.12f ; vertex-sharing triangles: largest diameter ratio %.4f (= %.4f gamma), largest sqrt-area ratio %.4f (gamma^1.5 = %.4f)'
            % (name, g, N0, len(T), tot, rd, rd / g, ra, g**1.5))
