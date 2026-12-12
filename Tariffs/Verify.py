from Solve import *
from fractions import Fraction as F
rng=np.random.default_rng(5129)
checked=0
for _ in range(2500):
 A,B,Q,mu=rng.uniform(.04,1.8),rng.uniform(.001,.9),1.,rng.uniform(.4,1.5)
 u,s,completed=fixed(A,B,Q,mu)
 # The oracle independently solves the monotone lower-side residual by bisection.
 a,b=0.,1.
 for k in range(60):
  v=(a+b)/2; i=np.searchsorted(t[1:],v,side='right');i=min(4,i)
  if v>=min(1.,mu*(A+B*levels[i])):b=v
  else:a=v
 assert abs(u-(a+b)/2)<3e-12
 checked+=completed
print('bisection comparisons',2500,'completed samples',checked)
m=json.loads((R/'results/Benchmarks.json').read_text())
n=0;maxdiff=0
for cat,stat in m['models'].items():
 if not stat['best']:continue
 for row in stat['best']['stations']:
  ids=[names.index(x) for x in row['members']];j=names.index(row['site']);k=row['size'];q=CAP[k];r=row['price']
  sp=next(p for a,b,p in RANGES if a<=round(100*r)<=b)
  V=(daily[ids]*(.2*dscore[ids,j,None]+.5*sp)).sum(axis=0);W=.3*daily[ids].sum(axis=0);A=V.sum();B=W.sum()
  Fc=fix[k]*(1.2 if cat=='cost_20' else 1.)+build[k]*10000/(20*365)
  grid=np.linspace(row['mu_lo'],row['mu_hi'],1001)
  def rho(mu):
   a,b,c,*_=flows(V,W,q,A,B,mu)
   return (a*r-b+min(2*c,caps[k])-Fc)/Fc
  vals=[rho(mu) for mu in grid];n+=len(vals)
  assert min(vals)>=row['profit_min']-2e-10 and max(vals)<=row['profit_max']+2e-10
  maxdiff=max(maxdiff,row['profit_max']-max(vals),min(vals)-row['profit_min'])
a=F(303,500)
assert a*F(978999999999,10**12) > F(59,100)
lo,hi=a*(F(7,10)+F(3,10)*F(93,100)),a
assert lo==F(296637,500000) and lo<F(3,5)<hi
assert F(293,303)==(F(3,5)/a-F(7,10))/F(3,10)
print('policy checks',n,'largest dense-grid omission',maxdiff)
