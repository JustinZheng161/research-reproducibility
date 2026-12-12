"""Construct and verify a packing certificate. Round price offsets to a practical lattice."""
from fractions import Fraction as Q
from pathlib import Path
import csv,itertools,numpy as np
import Solve as s
P=Path('results')
S=[row for row in csv.DictReader(open(P/'Station-intervals.csv')) if row['delta']=='0.1' and row['rounded']=='1']
R=[row['layout'] for row in csv.DictReader(open(P/'Radius-by-layout.csv')) if row['full']=='1']
D={}
for layout in R:
 ix=tuple(i for i,v in enumerate(layout) if v!='0')
 for j,g in zip(ix,s.assign(ix)[0]):
    D.setdefault((s.names[j],int(layout[j]),''.join(s.names[q] for q in g)),layout)
def cov(row,h,t):
 l,u=Q(row['exact_left']),Q(row['exact_right'])
 q=t+h*((l-t)//h)
 if q<l or (q==l and row['left_closed']=='0'):q+=h
 return q<u or (q==u and row['right_closed']=='1')
def K(row):return row['site'],int(row['size']),row['members']
bands={k:[r for r in S if K(r)==k] for k in D}
cert=[]
for den in [200,100]:
 h=Q(1,den);edges=sorted({Q(r[v])%h for r in S for v in ('exact_left','exact_right')}|{Q(0),h})
 reps=[v for a,b in zip(edges,edges[1:]) for v in (a,(a+b)/2)]
 masks={k:sum(1<<j for j,t in enumerate(reps) if any(cov(row,h,t) for row in bands[k])) for k in D}
 order=sorted(masks, key=lambda k:masks[k].bit_count())
 pack=[];used=0
 for k in order:
    if not (masks[k]&used):pack.append(k);used|=masks[k]
 print('greedy packing',den,len(pack),pack)
 for site in pack:
    for r in bands[site]:print('packing station',site,D[site],r['lower'],r['upper'],float(Q(r['exact_left'])%h),float(Q(r['exact_right'])%h))
 from scipy.optimize import milp,LinearConstraint,Bounds
 mat=lambda ts:np.array([[any(cov(row,h,t) for row in bands[k]) for t in ts] for k in D],int)
 for p,ts in [('all',reps),('4dp',[Q(i,10000) for i in range(10000//den)])]:
    M=mat(ts)
    def opt(M):
        v=milp(np.ones(M.shape[1]),integrality=np.ones(M.shape[1]),bounds=Bounds(0,1),constraints=LinearConstraint(M,1,np.inf),options={'mip_rel_gap':0.})
        assert v.success
        return np.where(v.x>.5)[0]
    ix=opt(M);print(p,den,'min count',len(ix),[float(ts[j]) for j in ix])
    assert M[:,ix].any(axis=1).all()
    if p=='4dp':
        for r in D:
            witness=next((j,x) for j in ix for x in bands[r] if cov(x,h,ts[j]))
            cert.append([den,*r,D[r],str(ts[witness[0]]),str(witness[1]['exact_left']),str(witness[1]['exact_right']),int(r in pack)])
with (P/'Minimum-menu-witness.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['denominator','site','size','members','one_layout','offset','interval_left','interval_right','disjoint_set_member']);w.writerows(cert)
