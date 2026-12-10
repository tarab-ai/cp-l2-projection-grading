# Own check (paper thread): smallest angles of the meshes exactly as defined (period 1), from the definition only.
import math
def layer0(g, m, s, N0):
    p = len(m); K = N0  # coarse nodes per line 0
    mk = [m[k % p] for k in range(-p, K + p)]
    c = {}; acc = s
    for k in range(0, K + p): acc += m[k % p]; c[k] = acc
    c[-1] = c[p - 1] - p * g
    C = lambda k: (k / N0, 1.0); F = lambda j: (j / (N0 * g), 1.0 / g)
    tris = []
    for k in range(K):
        tris.append((C(k), C(k + 1), F(c[k])))
        for j in range(c[k - 1], c[k]): tris.append((C(k), F(j), F(j + 1)))
    return tris
def angles(t):
    out = []
    for i in range(3):
        a, b, cc = t[i], t[(i + 1) % 3], t[(i + 2) % 3]
        u = (b[0] - a[0], b[1] - a[1]); v = (cc[0] - a[0], cc[1] - a[1])
        out.append(math.degrees(math.acos((u[0]*v[0] + u[1]*v[1]) / math.hypot(*u) / math.hypot(*v))))
    return out
def area(t): (a, b, c) = t; return abs((b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1])) / 2
fams = [('A', 6, (2, 10), -1, 4), ('B', 5, (1,1,1,5,2,1,39,1,11,1,0,1,1), 8, 13), ('B1', 5, (1,3,1,1,5,1,36,4,1,1,6,0), 6, 12)]
for name, g, m, s, N0 in fams:
    assert sum(m) == len(m) * g
    T = layer0(g, m, s, N0); tot = sum(area(t) for t in T)
    mn = min(min(angles(t)) for t in T); strip = math.degrees(math.atan(1 / N0))
    print('%s: gamma %d, N0 %d: triangles in layer 0 %d, total area %.12f (layer area %.12f), smallest angle in a layer %.4f deg, in the strip %.4f deg'
          % (name, g, N0, len(T), tot, 1 - 1 / g, mn, strip))
