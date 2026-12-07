#!/usr/bin/env python3
"""Exact finite-layer certificates, with all old prime generators and all bridges.
For each layer one prime is checked; Galois conjugation transports all local
relations and the bridges with this prime as the denominator to every prime.
"""
from exact_top_layers import *

def orbit(R,pi,p,f,s):
 P=R.P; x=R.x; fs=[g for g,e in sp.factor_list(P,modulus=p)[1]]
 assert len(fs)==s and all(g.degree()==f and g.is_irreducible for g in fs)
 found={}
 for a in range(1,R.m):
  if gcd(a,R.m)!=1:continue
  g=sp.Poly(sum(c*x**(a*i) for i,c in enumerate(pi)),x).rem(P);v=list(reversed(g.all_coeffs()));v=tuple(int(v[i]) if i<len(v) else 0 for i in range(8))
  assert R.norm(v)==p**f
  mod=sp.Poly(g,x,modulus=p); ids=[i for i,Fp in enumerate(fs) if mod.rem(Fp).is_zero];assert len(ids)==1
  found[ids[0]]=v
 assert len(found)==s
 return list(found.values())

def check_old_and_bridges(R,K,cert,old,others,E):
 reps=cert['reps'];q=K.q;pi=cert['pi'];out=[];bridges=[]
 # test identity first, then all small units (identity need not occur first in E)
 E=[R.one]+[u for u in E if u!=R.one]
 for a in old:
  success=False
  for u in E:
   z=R.mul(u,a);g=K.val(z);assert g
   r=reps[g];d=R.norm(sub(z,r))
   if d<q*q:
    out.append([a,u]);success=True;break
  if not success:return None,'old prime comparison'
 for a in others:
  if not K.val(a):continue # same ideal as pi
  success=False
  for u in E:
   z=R.mul(u,a);g=K.val(z);assert g
   b=reps[g];d=R.norm(sub(z,b))
   if 0<d<q*q:
    assert d%q==0
    bridges.append([a,u]);success=True;break
  if not success:return None,'bridge'
 cert['old_comparisons']=out;cert['bridges']=bridges
 return cert,'PASS'

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--m',type=int,choices=[15,20]); args=ap.parse_args()
 for m,G,eta,Q,B in [(15,F(1463,1000),F(7,4),848,542),(20,F(169,100),F(2),1154,762)]:
  if args.m and m!=args.m:continue
  R=Ring(m);it,scale=ellipsoid(R.A,8*eta);E=[v for v,s in it if R.norm(v)==1]
  rows=inventory(m,B);gens={};old={};passed=[];certs=[]
  for q,p,f,s in rows:
   pi=R.generator(q,require_inv=False)
   if pi is None:print('FAILED GENERATOR',m,q,flush=True);break
   others=orbit(R,pi,p,f,s);gens[q]=(pi,others);print('generator inventory',m,q,len(others),flush=True)
  for q,p,f,s in reversed(rows):
   if q not in gens or any(t[0]<q and t[0] not in gens for t in rows):print('missing inventory',q,flush=True);break
   pi,others=gens[q];W=[v for r,(_,o) in gens.items() if r<q for v in o]
   cert,msg=check_layer(R,q,p,f,s,eta,E,pi=pi,direct=True)
   if cert:
    K=Field(R,p,f,pi);cert,msg=check_old_and_bridges(R,K,cert,W,others,E)
   print('FULL LAYER',m,q,msg,'old primes',len(W),'bridges',s-1,flush=True)
   if not cert:break
   passed.append(q);certs.append(cert)
  newB=1+max([0]+[q for q,p,f,s in rows if q not in passed]);newB=max(2,newB)
  print('FULL DESCENT',m,'B',newB,'new layers',passed,flush=True)
  Path(__file__).with_name(f'full_layers_{m}.json').write_text(json.dumps({'m':m,'Q':Q,'previous_B':B,'B':newB,'eta':str(eta),'units':E,'inventory':rows,'prime_generators':gens,'layers':certs},separators=(',',':'))+'\n')
