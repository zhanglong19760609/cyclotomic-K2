#!/usr/bin/env python3
"""Search for an alternative terminal relation certificate; exact arithmetic."""
import itertools,sys,math,json,time
from pathlib import Path
from sympy import Matrix, Poly, symbols, invert
from sympy.matrices.normalforms import hermite_normal_form
from verify_z11_partial import require
N=11; ONE=(1,)+(0,)*10

def normalize(a):
    return tuple(v-a[-1] for v in a)
def mul(a,b):
    c=[0]*11
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:c[(i+j)%11]+=x*y
    return normalize(c)
def base(i,j,s=1):
    a=[0]*11;a[i]=1;a[j]=s;return normalize(a)
def inv(a):
    X=symbols('X');phi=Poly(sum(X**i for i in range(11)),X,domain='QQ');b=invert(Poly(sum(v*X**i for i,v in enumerate(a)),X,domain='QQ'),phi)
    return tuple(int(b.nth(i)) for i in range(11))
W=[base(5,6),base(3,8),base(4,7),base(2,9),base(0,1,-1)]
def row(a,b):
    r,*aa=a;s,*bb=b
    return [r*y-s*x-11*x*y for x,y in zip(aa,bb)]+[aa[i]*bb[j]-aa[j]*bb[i] for i in range(5) for j in range(i+1,5)]+[r*s]
def candidates(B,piB):
    powers=[]
    for w in W[:4]:
        w_inv=inv(w);require(mul(w,w_inv)==ONE,'inverse')
        d={0:ONE}
        for i in range(1,B+1):d[i]=mul(d[i-1],w);d[-i]=mul(d[-i+1],w_inv)
        powers.append(d)
    pp=[ONE]
    for j in range(piB):pp.append(mul(pp[-1],W[4]))
    vals={}
    for a in itertools.product(range(-B,B+1),repeat=4):
        z=ONE
        for d,e in zip(powers,a):z=mul(z,d[e])
        for ep,p in enumerate(pp):
            zz=mul(z,p)
            for r in range(22):
                shift=r%11;sign=(-1)**r
                v=normalize(tuple(sign*zz[(i-shift)%11] for i in range(11)))
                vals[v]=(r,)+a+(ep,)
    return vals

def main():
    t=time.monotonic();B=int(sys.argv[2]) if len(sys.argv)>2 else 2
    vals=candidates(B,3);print('candidate elements',len(vals),flush=True)
    pairs=[]
    for v,a in vals.items():
        u=tuple(x-y for x,y in zip(ONE,v));b=vals.get(u)
        if b is not None:pairs.append((a,b))
    print('Steinberg pairs',len(pairs),flush=True)
    # Keep a row iff it enlarges the current relation lattice. HNF is exact.
    pairs.sort(key=lambda x:(sum(abs(i) for i in x[0][1:])+sum(abs(i) for i in x[1][1:]),x))
    h=None;chosen=[]
    for a,b in pairs:
        R=Matrix(row(a,b)); hh=hermite_normal_form(R if h is None else h.row_join(R))
        if h is None or hh!=h:
            h=hh;chosen.append((a,b))
            if h.cols==16:
                d=abs(math.prod(h[i,i] for i in range(16)))
                if d==50:break
    print('selected',len(chosen),'rank',h.cols,'index',abs(math.prod(h[i,i] for i in range(16))) if h.cols==16 else None,'elapsed',time.monotonic()-t)
    require(h.cols==16 and abs(math.prod(h[i,i] for i in range(16)))==50,'not enough relations')
    # generator test: adjoining e_Y45 should give index one (Y45 last of ten Y's).
    E=Matrix([int(i==14) for i in range(16)]); hh=hermite_normal_form(h.row_join(E));require(hh==Matrix.eye(16),'Y45 not generator')
    Path(sys.argv[1]).write_text(json.dumps({'pairs':[{'a':a,'b':b} for a,b in chosen]},indent=2)+'\n')
if __name__=='__main__':main()
