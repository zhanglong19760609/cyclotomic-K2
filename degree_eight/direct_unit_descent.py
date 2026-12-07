#!/usr/bin/env python3
"""Partial norm-layer descent by taking ordinary units themselves as normalized representatives.
Floating-point arithmetic only proposes principal generators; every accepted
norm and embedding inequality is verified over Z and Q.
Requires sympy, numpy, cover_refine.py and the previous verification scripts.
"""
from cover_refine import *
import numpy as np

def inventory(m,Q):
    x=sp.Symbol('x'); P=sp.Poly(sp.cyclotomic_poly(m,x),x); rows=[]
    for p0 in sp.primerange(2,Q):
        p=int(p0)
        if m%p==0:
            fs=sp.factor_list(P,modulus=p)[1]; f=fs[0][0].degree(); s=len(fs)
            assert all(g.degree()==f for g,e in fs)
        else:
            f=1
            while pow(p,f,m)!=1:f+=1
            s=8//f
        q=p**f
        if q<Q: rows.append((q,p,f,s))
    return sorted(rows)

def exact_squares(m,v):
    # |sigma_j(pi)|^2 = sum v_i^2 + 2 sum_d cos(2pi jd/m) sum_i v_i v_{i+d}.
    ac=[sum(v[i]*v[i+d] for i in range(8-d)) for d in range(8)]
    out=[]
    for j in range(1,m//2+1):
        if gcd(j,m)!=1:continue
        b=(F(ac[0]),F(ac[0]))
        for d in range(1,8):
            if ac[d]: b=add(b,mul((F(2*ac[d]),F(2*ac[d])),cos_bounds(j*d,m)))
        out.append(b)
    return out

def verify_pi(m,v,q,eta):
    x=sp.Symbol('x'); P=sp.cyclotomic_poly(m,x)
    N=abs(int(sp.resultant(P,sum(a*x**i for i,a in enumerate(v)),x)))
    assert N==q
    b=exact_squares(m,v)
    assert all(l>=eta for l,h in b)
    return b

def candidates(m):
    x=sp.Symbol('x'); P=sp.Poly(sp.cyclotomic_poly(m,x),x)
    Z=[]
    for j in range(m):
        a=list(reversed(sp.Poly(x**j,x).rem(P).all_coeffs()))
        Z.append(tuple(int(a[i]) if i<len(a) else 0 for i in range(8)))
    Z=set(Z)|{tuple(-a for a in z) for z in Z}
    C={(0,)*8}
    for k in range(4): C|={tuple(a+b for a,b in zip(u,v)) for u in C for v in Z}
    C.discard((0,)*8)
    return np.array(sorted(C),dtype=np.int64)

def search(m,rows,eta):
    C=candidates(m)
    J=[j for j in range(1,m//2+1) if gcd(j,m)==1]
    Emb=np.exp(2j*np.pi*np.outer(np.arange(8),J)/m)
    S=np.abs(C@Emb)**2
    norms=np.prod(S,axis=1); mins=np.min(S,axis=1)
    results=[]
    for q,p,f,s in rows:
        idx=np.flatnonzero((np.abs(norms-q)<1e-5)&(mins>float(eta)-1e-8))
        found=None
        for k in sorted(idx,key=lambda i:-mins[i]):
            v=tuple(int(a) for a in C[k])
            try: bounds=verify_pi(m,v,q,eta)
            except AssertionError: continue
            found={'q':q,'p':p,'f':f,'s':s,'pi':v,'min_square_lower':str(min(l for l,h in bounds))}
            break
        print('principal generator',m,q, 'PASS' if found else 'NOT FOUND', 'min_square', float(F(found['min_square_lower'])) if found else '',flush=True)
        if found:results.append(found)
    return results

if __name__=='__main__':
    for m,G,eta,Q in [(15,F(1463,1000),F(7,4),848),(20,F(169,100),F(2),1154)]:
        # Verify the inputs and prior Q by running the three previous scripts first.
        low=cutoff(G)
        rows=inventory(m,Q); window=[row for row in rows if row[0]>=low]
        print('WINDOW',m,low,Q,'layers',len(window),flush=True)
        B_res=finite_check(m,low,Q)
        # B_res is one plus the largest failed residue-generation norm, if any.
        result=search(m,[row for row in window if row[0]>=B_res],eta)
        passed={r['q'] for r in result}
        last_bad=max([0]+[q for q,p,f,s in rows if q not in passed])
        B=last_bad+1
        assert all(q in passed for q,p,f,s in rows if B<=q<Q)
        print('DESCENT',m,'B_res',B_res,'certified',len(passed),'B',B,flush=True)
        Path(__file__).with_name(f'descent_{m}.json').write_text(json.dumps({'m':m,'Q':Q,'G':str(G),'eta':str(eta),'low':low,'B_res':B_res,'B':B,'inventory':rows,'certified_generators':result},indent=2)+'\n')
