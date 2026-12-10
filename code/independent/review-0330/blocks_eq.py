# Reviewer: compare the reviewer's geometric exact blocks (audit.py) with the agent's exact_blocks, entry by entry (comparison only).
import sys; sys.path.insert(0,'reports/review-0330'); sys.path.insert(1,'code/lamb')
import audit, cert210_lib as L
p,g,D,E,T,Et = audit.layer_symbols((2,10),-1)
_,_,D2,E2,T2 = L.exact_blocks((2,10),-1)
def eq(A,B): return set(A)==set(B.c) and all([list(map(lambda x: x, r)) for r in A[j]]==[list(r) for r in B.c[j]] for j in A)
print('D equal', eq(D,D2), '; E equal', eq(E,E2), '; T equal', eq(T,T2))
