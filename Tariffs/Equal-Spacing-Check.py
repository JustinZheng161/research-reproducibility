"""Search all translates of k equally-spaced tariff grids, using exact audited columns."""
from bisect import bisect_left
from csv import reader, writer
from fractions import Fraction as F
from pathlib import Path

here=Path(__file__).resolve().parent
def load():
    with (here/'results/Thresholds.csv').open(newline='') as f:
        it=reader(f); head=next(it)
        data=[(F(row[0]),tuple(map(F,row[1:]))) for row in it]
    assert len(data)==124 and len(head)==340
    h=F(1,200)
    cuts=[q for q,_ in data[::2]]+[h]
    assert cuts==sorted(set(cuts)) and cuts[0]==0
    assert all(q==(a+b)/2 for (q,_),a,b in zip(data[1::2],cuts,cuts[1:]))
    return h,cuts,data,head[1:]

h,cuts,data,types=load()
def value(q):
    n=bisect_left(cuts,q)
    return data[2*n if cuts[n]==q else 2*n-1][1]
def evaluate(a,s,k):
    menu=[a+j*s for j in range(k)]
    margin=[max(x) for x in zip(*(value(q) for q in menu))]
    return min(margin),menu, [i for i,x in zip(types,margin) if x==min(margin)]
def opt(anchors,s,k):
    return max((evaluate(a,s,k) for a in anchors),key=lambda z:z[0])
out=[]
for k in range(4,8):
    s=h/k
    D=sorted({q%s for q in cuts}|{s})
    reps=[q for l,r in zip(D,D[1:]) for q in (l,(l+r)/2)]
    values=[('anchor_zero',evaluate(F(0),s,k),1),('continuous_phase',opt(reps,s,k),len(reps))]
    if s*10000==int(s*10000):
        ge=[F(x,10000) for x in range(int(s*10000))]
        values.append(('four_decimal_phase',opt(ge,s,k),len(ge)))
    for kind,(tau,menu,rows),num in values:
        print(k,kind,float(tau)*10000,','.join(map(str,menu)),rows,num)
        out.append([k,kind,str(s),num,str(tau),float(tau)*10000,';'.join(map(str,menu)),';'.join(rows)])
with (here/'results/Equal-spacing-phase.csv').open('w',newline='') as f:
    w=writer(f);w.writerow(['shifts','policy','spacing','tested_phases','tau_exact','basis_points','offsets_exact','binding_rows'])
    w.writerows(out)
