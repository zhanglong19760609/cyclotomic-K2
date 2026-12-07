#!/usr/bin/env python3
"""Exact rational/integer checks for initial bounds for Q(zeta_15), Q(zeta_20).
Requires Python 3 and sympy (resultants, Ramanujan sums).
No numerical guesses enter the verification.
"""
from fractions import Fraction as F
from math import isqrt, factorial, comb, prod, gcd
from itertools import permutations
import sympy as sp

def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def mul(a,b):
 t=[i*j for i in a for j in b];return min(t),max(t)
def logpos(x):
 # log(x) via atanh series, with rigorous geometric tail
 t=(x-1)/(x+1); N=24
 s=2*sum((t**(2*k+1)/F(2*k+1) for k in range(N)),F(0))
 err=2*abs(t)**(2*N+1)/(F(2*N+1)*(1-t*t))
 return s-err,s+err

def cos_bounds(a,m):
 # reduce to [0,pi], pi enclosed by familiar rational bounds
 a=min(a%m,(-a)%m)
 lo=2*F(314159265358979323846,10**20)*a/m
 hi=2*F(314159265358979323847,10**20)*a/m
 # cosine is decreasing here, alternating series tail for x <= pi
 def eval_at(x):
  s=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(13)),F(0))
  err=x**26/factorial(26)
  return s-err,s
 return eval_at(hi)[0],eval_at(lo)[1]

def units_check(m,us,boxes,G):
 x=sp.Symbol('x'); P=sp.cyclotomic_poly(m,x); reps=[a for a in range(1,m//2+1) if gcd(a,m)==1]
 logs=[]; bounds=[]
 for (a,sign),row in zip(us,boxes):
  assert abs(sp.resultant(P,1+sign*x**a,x))==1
  L=[]; B=[]
  for j,(l,h) in zip(reps,row):
   l,h=F(l,1000),F(h,1000)
   sq=add((F(2),F(2)),mul((F(2*sign),F(2*sign)),cos_bounds(a*j,m)))
   assert l*l<sq[0]<=sq[1]<h*h
   L.append((logpos(l)[0],logpos(h)[1])); B.append(max(h,1/l))
  logs.append(L);bounds.append(B)
  assert sum(F(h,1000)**2 for l,h in row)/4<G
 # determinant of first 3 embedding log coordinates, interval arithmetic
 det=(F(0),F(0))
 for p in permutations(range(3)):
  term=(F(1),F(1))
  for i,j in enumerate(p):term=mul(term,logs[i][j])
  if sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2:term=neg(term)
  det=add(det,term)
 assert det[0]>0 or det[1]<0
 upper=sum(prod(row[j] for row in bounds) for j in range(4))/4
 assert upper<G
 print('units',m,'det interval',*[float(t) for t in det],'G upper',float(upper),'G chosen',G,flush=True)

def gram(m):
 return [[int(sum(d*sp.mobius(m//d) for d in sp.divisors(gcd(m,i-j)))) for j in range(8)] for i in range(8)]

def histogram(m,Smax):
 # complete square decomposition A = L D L^T over Q.
 A=gram(m); n=8; L=[[F(int(i==j)) for j in range(n)] for i in range(n)]; D=[]
 for i in range(n):
  D.append(F(A[i][i])-sum(L[i][k]**2*D[k] for k in range(i)));assert D[-1]>0
  for j in range(i+1,n):L[j][i]=(A[j][i]-sum(L[j][k]*L[i][k]*D[k] for k in range(i)))/D[i]
 hist=[0]*(Smax+1); v=[0]*n
 # rescale all summands by common integer denominator for exact fast traversal
 from math import lcm
 # each term is integer coefficient times (den*x + sum num*v)^2
 den=[lcm(*(L[j][i].denominator for j in range(i,n))) for i in range(n)]
 co=[D[i]/den[i]**2 for i in range(n)]; scale=lcm(*(z.denominator for z in co))
 coeff=[int(z*scale) for z in co]; b=[[int(L[j][i]*den[i]) for j in range(n)] for i in range(n)]
 def visit(i,remaining):
  if i<0:
   s=Smax*scale-remaining;assert s%scale==0;hist[s//scale]+=1;return
  off=sum(b[i][j]*v[j] for j in range(i+1,n)); R=isqrt(remaining//coeff[i]); d=den[i]
  lo=-((R+off)//d); hi=(R-off)//d
  for z in range(lo,hi+1):
   v[i]=z;visit(i-1,remaining-coeff[i]*(d*z+off)**2)
 visit(n-1,Smax*scale)
 return hist

def threshold(s):
 # exact floor((1+sqrt(s/2))^8), via rational even and odd binomial terms
 a=F(s,2); A=sum(F(comb(8,j))*a**(j//2) for j in range(0,9,2)); B=sum(F(comb(8,j))*a**(j//2) for j in range(1,8,2))
 # binary search floor for A+B sqrt(a)
 lo=0;hi=int(A+B*(isqrt(s)+1))+2
 while hi-lo>1:
  k=(hi+lo)//2
  if k<=A or (k-A)**2<=B*B*a:lo=k
  else:hi=k
 return lo

def res_check(m):
 # q >= 8^8: volume bound with D<1/2,V8>4 (pi>3.14), ratio >8
 # x>=8: (x-3)/2 >=5x/16; 8*(5/16)^8*8^4 >1
 assert 8*F(5,16)**8*8**4>1
 assert sp.discriminant(sp.cyclotomic_poly(m)) in [1265625,4000000]
 Q=8**8; hist=histogram(m,98); N=0; last_bad=0
 for s,h in enumerate(hist):
  N+=h;lo=threshold(s)+1;hi=min(Q-1,threshold(s+1))
  if lo<=hi and N*N<=hi:last_bad=hi
 print('residue',m,'B_res',last_bad+1,'total points',sum(hist),flush=True)
 return last_bad+1

if __name__=='__main__':
 for m,us,boxes,G in [(15,[(1,-1),(2,-1),(3,1)], [[(415,416),(813,814),(1486,1487),(1989,1990)],[(813,814),(1486,1487),(1989,1990),(415,416)],[(1618,1619),(618,619),(1618,1619),(618,619)]],6),(20,[(3,-1),(6,-1),(9,-1)], [[(907,908),(1975,1976),(312,313),(1782,1783)],[(1618,1619),(618,619),(618,619),(1618,1619)],[(1975,1976),(1782,1783),(907,908),(312,313)]],7)]:
  units_check(m,us,boxes,G)
  B=res_check(m)
  # for c=1 and eta <= G, the largest arithmetic term is (sqrt(G)+1)^8.
  # rational upper bounds on sqrt G
  a={6:F(49,20),7:F(53,20)}[G];assert a*a>G
  ar=int((a+1)**8)+1
  print('theoretical',m,'arithmetic cutoff',ar,'Q',max(ar,B),flush=True)
