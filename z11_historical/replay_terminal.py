#!/usr/bin/env python3
"""Check 22 fixed terminal identities and HNF using exact arithmetic, without search."""
import json, math, sys
from pathlib import Path
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
from sympy import ZZ
from terminal_search import ONE, W, mul, inv, normalize, row
from verify_z11_partial import require

def power(a,n):
    if n<0:
        b=inv(a);require(mul(a,b)==ONE,'not integral unit');a=b;n=-n
    r=ONE
    while n:
        if n&1:r=mul(r,a)
        a=mul(a,a);n//=2
    return r

def evaluate(e):
    require(len(e)==6 and all(type(v)==int for v in e) and 0<=e[0]<22 and e[-1]>=0,'bad exponents')
    r=e[0];t=normalize(tuple((-1)**r if j==r%11 else 0 for j in range(11)))
    for a,n in zip(W,e[1:]):t=mul(t,power(a,n))
    return t

def main():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('terminal_alternative.json')
    cert=json.loads(path.read_text());pairs=cert['pairs'];require(len(pairs)==22,'count')
    rows=[]
    for p in pairs:
        a,b=evaluate(p['a']),evaluate(p['b'])
        require(tuple(x+y for x,y in zip(a,b))==ONE,'not a+b=1')
        rows.append(row(p['a'],p['b']))
    M=Matrix(rows);S=smith_normal_form(M,domain=ZZ)
    d=[abs(int(S[i,i])) for i in range(16)];require(d==[1]*15+[50],'SNF mismatch')
    e=Matrix([int(i==14) for i in range(16)])
    require(hermite_normal_form(M.T.row_join(e))==Matrix.eye(16),'Y45 not generator')
    print('PASS: 22 exact Steinberg identities; SNF 1^15,50; Y45 generates quotient')
if __name__=='__main__':main()
