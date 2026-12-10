# Own check (paper thread): smallest angles of the affine images A(M_n), A(x,y) = (L(x + a y), y), from the definition.
import math, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from neigh import mesh
def ang(t):
    out = []
    for i in range(3):
        a, b, c = t[i], t[(i+1)%3], t[(i+2)%3]
        u = (b[0]-a[0], b[1]-a[1]); v = (c[0]-a[0], c[1]-a[1])
        out.append(math.degrees(math.acos(max(-1, min(1, (u[0]*v[0]+u[1]*v[1])/math.hypot(*u)/math.hypot(*v))))))
    return min(out)
for name, g, m, s, N0, L, a in [('A', 6, (2,10), -1, 4, 2*math.sqrt(5), 0.0), ('B', 5, (1,1,1,5,2,1,39,1,11,1,0,1,1), 8, 13, 2.6008, 19/104), ('B1', 5, (1,3,1,1,5,1,36,4,1,1,6,0), 6, 12, 2.7440, 1/8)]:
    T = mesh(g, m, s, N0, n=2)
    A = lambda p: (L * (p[0] + a * p[1]), p[1])
    TA = [tuple(A(p) for p in t) for t in T]
    nstrip = 2 * N0 * g**2
    lay, strip = TA[:-nstrip], TA[-nstrip:]
    print('%s: L = %.4f, a = %.6f: smallest angle in the layers %.3f deg, in the bottom strip %.3f deg' % (name, L, a, min(map(ang, lay)), min(map(ang, strip))))
