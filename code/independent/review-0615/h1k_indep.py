# Independent exact squared H1 constant of the L2 projection onto continuous P_K on a 1D mesh.
# Hierarchical basis (hats + bubbles (1-x^2)x^m), monomials on reference [-1,1], mpmath.
# C^2 = lambda_max(M^-1 S M^-1 H), H_ij = int Phi_i Phi_j, Phi_j(t) = int_t^L phi_j.
import sys, time, mpmath as mp

def mono_int(p): return sum(c*(mp.mpf(2)/(k+1)) for k,c in enumerate(p) if k%2==0)
def pmul(a,b):
    r=[mp.mpf(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def pder(a): return [k*a[k] for k in range(1,len(a))] or [mp.mpf(0)]
def pantider(a): return [mp.mpf(0)]+[a[k]/(k+1) for k in range(len(a))]
def peval(a,x): return sum(c*mp.mpf(x)**k for k,c in enumerate(a))

def const(K, hs):
    n=len(hs)
    L=[[mp.mpf(1)/2,-mp.mpf(1)/2], [mp.mpf(1)/2,mp.mpf(1)/2]]
    for m in range(K-1):
        p=[mp.mpf(0)]*(m+3); p[m]=mp.mpf(1); p[m+2]=mp.mpf(-1); L.append(p)
    ndof=n+1+n*(K-1)
    loc=lambda e:[e,e+1]+[n+1+e*(K-1)+m for m in range(K-1)]
    M=mp.zeros(ndof); S=mp.zeros(ndof)
    F=[pantider(p) for p in L]
    integ=[[mp.mpf(0)]*n for _ in range(ndof)]
    for e,h in enumerate(hs):
        idx=loc(e)
        for a,pa in enumerate(L):
            integ[idx[a]][e]=h/2*(peval(F[a],1)-peval(F[a],-1))
            for b,pb in enumerate(L):
                M[idx[a],idx[b]]+=h/2*mono_int(pmul(pa,pb))
                S[idx[a],idx[b]]+=2/h*mono_int(pmul(pder(pa),pder(pb)))
    # tails: T[j][e] = sum_{e'>e} integ[j][e']
    T=[[mp.mpf(0)]*n for _ in range(ndof)]
    for j in range(ndof):
        s=mp.mpf(0)
        for e in range(n-1,-1,-1):
            T[j][e]=s; s+=integ[j][e]
    # Gram of monomials up to degree K+1 on [-1,1]
    D=K+2
    G=[[mp.mpf(2)/(i+k+1) if (i+k)%2==0 else mp.mpf(0) for k in range(D)] for i in range(D)]
    H=mp.zeros(ndof)
    for e,h in enumerate(hs):
        idx=loc(e); lp={j:a for a,j in enumerate(idx)}
        active=[j for j in range(ndof) if T[j][e]!=0 or j in lp]
        Cs={}
        for j in active:
            c=[mp.mpf(0)]*D; c[0]=T[j][e]
            if j in lp:
                Fa=F[lp[j]]; top=peval(Fa,1)
                c[0]+=h/2*top
                for k,v in enumerate(Fa): c[k]-=h/2*v
            Cs[j]=c
        Gc={j:[sum(G[i][k]*Cs[j][k] for k in range(D)) for i in range(D)] for j in active}
        for i in active:
            ci=Cs[i]
            for j in active:
                H[i,j]+=h/2*sum(ci[k]*Gc[j][k] for k in range(D))
    A=mp.inverse(M); A=A*S*A
    Lc=mp.cholesky(H+mp.eye(ndof)*mp.mpf(10)**(-mp.mp.dps+20)) if False else None
    # symmetric form: H = R R^T via eigen-free: use generalized via cholesky of H
    R=mp.cholesky(H)
    B=R.T*A*R
    B=(B+B.T)/2
    ev=mp.eigsy(B,eigvals_only=True)
    return max(ev)

if __name__=='__main__':
    mp.mp.dps=int(sys.argv[1]) if len(sys.argv)>1 else 60
    cases=eval(sys.argv[2])
    for K,ratios,n in cases:
        t=time.time()
        hs=[]; h=mp.mpf(1)
        for i in range(n):
            hs.append(h); h=h/mp.mpf(ratios[i%len(ratios)])
        c=const(K,hs)
        print(f"K={K} ratios={ratios} n={n}: C^2 = {mp.nstr(c,12)}  ({time.time()-t:.0f}s)",flush=True)
