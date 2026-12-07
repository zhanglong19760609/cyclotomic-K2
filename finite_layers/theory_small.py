#!/usr/bin/env python3
"""Reconstruct exact theoretical bounds for conductors 5,7,8,9,12.
Uses v2.44 general residue-generation/arith criterion. All tests exact.
Generation stores finite-field and covering witnesses; replay checks them.
Unit bases need only have full log rank for this proof.
"""
from rebuild_layers import Ring,Field,inventory,require,ellipsoid,ROOT,F,sp,math,itertools,json
from interval_primitives import cos_bounds,logpos,add,mul
from collections import Counter
from pathlib import Path
import argparse
P={5:(F(1,2),F(9,8),F(3,2),11,11),7:(F(2,3),F(7,5),F(5,3),71,71),8:(F(1),F(283,200),F(3),215,215),9:(F(1),F(17,10),F(2),198,182),12:(F(2,3),F(49,40),F(2),37,37)}
S=10**12;N=4

def rootfloor(x,k):
 return int(sp.integer_nthroot(x,k)[0])
def root_interval(x,k):
 a,b=x;require(a>0,'positive interval');l=rootfloor((a*S**k).numerator//(a*S**k).denominator,k);h=rootfloor((b*S**k).numerator//(b*S**k).denominator,k)+1;require(F(l,S)**k<=a<=b<=F(h,S)**k and l>0,'root enclosure');return l,h

def square_interval(R,u,j):
 n=R.n;z=(F(sum(a*a for a in u)),)*2
 for d in range(1,n):
  a=2*sum(u[i]*u[i+d] for i in range(n-d))
  if a:z=add(z,mul((F(a),F(a)),cos_bounds(j*d,R.m)))
 return z

def unit_bounds(R,G,eta):
 U=R.basis[1:];t=R.n//2;J=[j for j in range(1,R.m//2+1) if math.gcd(j,R.m)==1];r=t-1;require(len(U)==r and len(J)==t,'rank')
 require(all(R.norm(u)==1 and R.gauss(u)<=eta for u in U),'unit norm or measure')
 sq=[[square_interval(R,u,j) for u in U] for j in J];logs=[]
 for row in sq[:r]:
  rr=[]
  for x in row:
   l,h=root_interval(x,2);rr.append((logpos(F(l,S))[0],logpos(F(h,S))[1]))
  logs.append(rr)
 # full log rank: determinant interval for first r embedding coordinates.
 d=(F(0),F(0))
 for perm in itertools.permutations(range(r)):
  v=(F(1),F(1))
  for i,j in enumerate(perm):v=mul(v,logs[i][j])
  if sum(perm[i]>perm[j] for i in range(r) for j in range(i+1,r))%2:v=(-v[1],-v[0])
  d=add(d,v)
 require(d[0]>0 or d[1]<0,'log rank')
 # exp(2 e/N log |sigma(u)|)=|sigma(u)|^(2e/N)=(|sigma(u)|^2)^(e/N).
 base=[[root_interval(x,N) for x in row] for row in sq];Upp={}
 for j in range(t):
  for i in range(r):
   l,h=base[j][i]
   for e in range(-N,N+1):
    if e==0:v=S
    elif e>0:
     den=S**(e-1);v=(h**e+den-1)//den
    else:
     den=l**(-e);v=(S**(1-e)+den-1)//den
    Upp[j,i,e]=v
 require(G<=eta,'eta must cover G');return Upp,r,t

def verify_cover(R,G,eta,records=None):
 U,r,t=unit_bounds(R,G,eta);V=list(itertools.product((0,1),repeat=r));BOX=list(itertools.product(range(N),repeat=r));out=[];maxval=0
 def score(nu,m):
  return max(sum(math.prod(U[j,i,nu[i]+v[i]-N*m[i]] for i in range(r)) for j in range(t)) for v in V)
 if records is None:
  for nu in BOX:
   val,m=min((score(nu,m),m) for m in V);out.append([list(nu),list(m)])
  records=out
 seen=set()
 for nu0,m0 in records:
  nu=tuple(nu0);m=tuple(m0);require(nu in BOX and nu not in seen and m in V,'cover inventory');seen.add(nu);v=score(nu,m);require(v*G.denominator<t*G.numerator*S**r,'cover bound');maxval=max(maxval,v)
 require(len(seen)==len(BOX),'incomplete covering');print('COVER',R.m,len(seen),'cells','G upper',float(F(maxval,t*S**r)),'G used',G,flush=True);return records

def radpow(a,b,D,n):
 x,y=F(1),F(0)
 for _ in range(n):x,y=a*x+b*D*y,b*x+a*y
 return x,y

def lt(q,a,b,D):
 z=F(q)-a
 return z>0 and z*z>b*b*D

def arith(R,c,G,eta,Q):
 t=R.n//2;n=R.n;require(max((4*c)**t,(G/c)**t)<Q,'arithmetic pure')
 a,b=radpow(G+c,F(2),G*c,t);require(lt(Q,a,b,G*c),'arithmetic bridge')
 a,b=radpow(F(1),F(1),eta,n);require(lt(Q,c**t*a,c**t*b,eta),'arithmetic units')
 print('ARITHMETIC',R.m,'PASS Q',Q,flush=True)

def first_strict(a,b,D,lower=0):
 l=lower;h=max(l+1,2)
 if lt(l,a,b,D):return l
 while not lt(h,a,b,D):h*=2
 while h-l>1:
  mid=(h+l)//2
  if lt(mid,a,b,D):h=mid
  else:l=mid
 return h

def threshold(R,c,mu,ball):
 # Sufficient by AM-GM: M(a)^t<q, c^t(1+sqrt(M(a)))^n<q.
 # For the ball replace sqrt(M) by 2 sqrt(M).
 M=F(mu,R.n)*(4 if ball else 1);a,b=radpow(F(1),F(1),M,R.n);t=R.n//2
 return first_strict(c**t*a,c**t*b,M,math.floor(M**t)+1)

def tail(R,c,B):
 n=R.n;t=n//2;end=8**n
 # D <= 1; V_n > 4 via pi>3.14. q>=8^n and c<=1:
 # r_c(q^(1/n))-sqrt(c) >= (q^(1/n)-3)/2 >= (5/16) q^(1/n).
 Delta=abs(int(sp.discriminant(R.P.as_expr(),sp.Symbol('x'))));require(Delta<=n**n and F(314,100)**t/math.factorial(t)>4 and c<=1,'volume inputs');require(4*F(5,16)**n*8**t>1,'analytic tail')
 # For q<8^n, ball radius < q^(1/n)/2 <4; all vectors have mu <16*n.
 H=Counter();it,scale=ellipsoid(R.A,16*n)
 for v,s in it:require(s%scale==0,'trace integer');H[s//scale]+=1
 events=Counter()
 for mu,count in H.items():
  q=threshold(R,c,mu,True)
  if q<end:events[q]+=count
 qs=sorted({B,end}|{q for q in events if B<q<end});checks=[];bad=[];count=sum(v for q,v in events.items() if q<=B)
 for a,b in zip(qs,qs[1:]):
  if a!=B:count+=events[a]
  if count*count<=b-1:bad.append(b-1)
  else:checks.append([a,b-1,count])
 cutoff=max(B,1+max(bad,default=B-1));checks=[row for row in checks if row[0]>=cutoff];require(not checks or checks[0][0]==cutoff,'tail start');require(cutoff==end or (checks and checks[-1][1]==end-1 and all(x[1]+1==y[0] for x,y in zip(checks,checks[1:]))),'tail coverage')
 print('TAIL',R.m,'from',cutoff,'until',end,'intervals',len(checks),'analytic thereafter',flush=True);return cutoff,checks

def candidates(R,c,hi):
 # Exact enumerate a ball large enough to include all vectors satisfying the
 # sufficient trace criterion for q<hi. No completeness of search is needed.
 n=R.n;bound=n*(math.isqrt(math.isqrt(hi))+2)**2 # loose upper cap; reduce by exact threshold monotonicity
 l,h=0,max(1,bound)
 while threshold(R,c,h,False)<hi:h*=2
 while h-l>1:
  mid=(l+h)//2
  if threshold(R,c,mid,False)<hi:l=mid
  else:h=mid
 it,_=ellipsoid(R.A,l);C=[]
 for a,s in it:
  if a==R.zero:continue
  # sign symmetry halves search; also allow negative signs via roots if needed.
  mu=int(R.gauss(a)*n);C.append((threshold(R,c,mu,False),a))
 return sorted(C)

def residue(R,c,B,tail_cut,records=None):
 rows=inventory(R.m,B,tail_cut);expected={q:(p,f,s) for q,p,f,s in rows};seen=set();out=[];tests=0
 if records is None:
  C=candidates(R,c,tail_cut) if rows else []
  for q,p,f,s in rows:
   fac=R.factors(p)[0];K=Field(R,p,fac);missing=set(map(int,sp.factorint(q-1)));ws=[]
   for h,a in C:
    if h>q:break
    g=K.val(a);require(g!=0,'candidate zero');hit=[l for l in sorted(missing) if K.pow(g,(q-1)//l)!=1]
    if hit:ws.append([list(a),hit]);missing.difference_update(hit)
    if not missing:break
   require(not missing,f'finite residue failed m={R.m} q={q}: {missing}');out.append({'q':q,'p':p,'f':f,'s':s,'modulus':[int(fac.nth(i))%p for i in range(f+1)],'witnesses':ws})
  records=out
 for L in records:
  q,p,f,s=[L[k] for k in ('q','p','f','s')];require(q in expected and expected[q]==(p,f,s) and q not in seen,'finite inventory');seen.add(q);fs=R.factors(p);require(len(fs)==s and all(h.degree()==f and h.is_irreducible for h in fs),'factor inventory');good=[h for h in fs if [int(h.nth(i))%p for i in range(f+1)]==L['modulus']];require(len(good)==1,'modulus');K=Field(R,p,good[0]);missing=set(map(int,sp.factorint(q-1)));tests+=len(missing)
  for a,ls in L['witnesses']:
   a=tuple(a);require(len(a)==R.n and all(type(x)==int for x in a) and a!=R.zero,'coeffs');mu=int(R.gauss(a)*R.n);require(threshold(R,c,mu,False)<=q and 0<R.norm(a)<q,'admissibility');g=K.val(a);require(g!=0,'zero residue')
   for l in ls:require(l in missing and K.pow(g,(q-1)//l)!=1,'prime-index witness');missing.remove(l)
  require(not missing,'missing generation')
 require(seen==set(expected),'incomplete finite inventory');print('RESIDUE',R.m,len(seen),'orbits',tests,'prime-index requirements',flush=True);return records

def run(m,generate=False):
 R=Ring(m);c,G,eta,Q,B=P[m];dest=ROOT/f'theory_{m}.json';D=None if generate else json.loads(dest.read_text());cov=verify_cover(R,G,eta,None if D is None else D['cover']);arith(R,c,G,eta,Q);T,checks=tail(R,c,B);ws=residue(R,c,B,T,None if D is None else D['residues']);obj={'m':m,'c':str(c),'G':str(G),'eta':str(eta),'Q':Q,'B_res':B,'cover':cov,'tail_cutoff':T,'tail_intervals':checks,'residues':ws}
 if generate:dest.write_text(json.dumps(obj,separators=(',',':'))+'\n')
 else:require(D==obj,'fixed certificate mismatch')
 print('THEORY VERIFIED',m,'Q',Q,'B_res',B,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--m',type=int,choices=list(P));ap.add_argument('--generate',action='store_true');args=ap.parse_args()
 for m in ([args.m] if args.m else P):run(m,args.generate)
