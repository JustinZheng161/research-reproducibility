"""Independent finite-menu search from the exact station interval export."""
import csv, numpy as np
from fractions import Fraction as Q
from itertools import combinations
import Solve as s
from pathlib import Path
P=Path('results')
S=list(csv.DictReader(open(P/'Station-intervals.csv')))
R=list(csv.DictReader(open(P/'Radius-by-layout.csv')))
D=list(csv.DictReader(open(P/'Grid-policy.csv')))
K=lambda r:(r['site'],int(r['size']),r['members'])
indices={K(a):i for i,a in enumerate(csv.DictReader(open(P/'Radius-by-station.csv')))}
stations=list(indices.keys())
X=[]
for r in R:
 if r['full']=='1':
    layout=r['layout'];ix=tuple(j for j,k in enumerate(layout) if k!='0')
    X.append(tuple(indices[s.names[j],int(layout[j]),''.join(s.names[q] for q in g)] for j,g in zip(ix,s.assign(ix)[0])))
idx=np.full((len(X),max(map(len,X))),len(indices),int)
for i,L in enumerate(X):idx[i,:len(L)]=L
used=np.unique(idx);used=used[used<len(indices)]
print('full layouts',len(X),'station types',len(used))
summary=[]
for den in (100,200,1000):
 h=Q(1,den)
 # Check interior representatives and every singleton boundary.
 bands=[r for r in S if r['delta']=='0.1' and r['rounded']=='1']

 edges=sorted({Q(r[v])%h for r in bands for v in ('exact_left','exact_right')}|{Q(0),h})
 cells=[(x,y) for x,y in zip(edges,edges[1:])]+[(x,x) for x in edges[:-1]];reps=[(x+y)/2 for x,y in cells]
 hits=np.zeros((len(indices)+1,len(reps)),bool);hits[-1]=True
 for r in bands:
    l,u=Q(r['exact_left']),Q(r['exact_right'])
    for j,q in enumerate(reps):
        price=q+h*(-((q-l)//h))
        if price==l and r['left_closed']=='0':price+=h
        if price<u or (price==u and r['right_closed']=='1'):hits[indices[K(r)],j]=True
 ref=next(r for r in D if r['delta']=='0.1' and r['rounded']=='1' and float(r['step'])==float(h))
 assert hits[idx].all(axis=1).sum(axis=0).max()==int(ref['best_single_offset'])
 # Drop duplicate site masks; each failed site maps to a bitset of layouts.
 F=[int.from_bytes(np.packbits((idx==i).any(axis=1)).tobytes(),'big') for i in used]
 A=[sum(1<<k for k,i in enumerate(used) if not hits[i,j]) for j in range(len(reps))]
 first={}; 
 for j,v in enumerate(A):first.setdefault(v,j)
 nondom=[v for v in first if not any(w!=v and v&w==w for w in first)]
 print('den',den,'distinct',len(first),'undominated',len(nondom))
 from functools import lru_cache
 @lru_cache(None)
 def count(t):
    b=0
    while t:
       i=t & -t;b |= F[i.bit_length()-1];t^=i
    return len(X)-b.bit_count()
 for k in range(1,6):
    best=-1
    for c in combinations(nondom,k):
       p=c[0]
       for w in c[1:]:p&=w
       val=count(p)
       if val>best:best=val;solution=[first[v] for v in c]
    if best<0:break
    check=hits[:,solution].any(axis=1)[idx].all(axis=1)
    assert check.sum()==best
    print('answer',den,k,best,[str(reps[j]) for j in solution],[(float(cells[j][0]),float(cells[j][1])) for j in solution],flush=True)
    summary.append([float(h),k,best,';'.join(str(reps[j]) for j in solution),';'.join('%s:%s'%(cells[j][0],cells[j][1]) for j in solution)])
    if best==len(X):break
with (P/'Menu-design.csv').open('w') as fp:
 w=csv.writer(fp);w.writerow(['step','offsets','best_full_layouts','representatives','cells']);w.writerows(summary)
