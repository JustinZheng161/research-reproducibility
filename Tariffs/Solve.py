"""Closed-graph tier certificates for the archived Problem B, read-only."""
from pathlib import Path
from functools import lru_cache
from itertools import product
import csv,json, numpy as np
from openpyxl import load_workbook
R=Path(__file__).resolve().parent
def tab(no,ix=0):
    return list(load_workbook(R/f'inputs/Attachment-{no}.xlsx',data_only=True,read_only=True).worksheets[ix].values)
first=tab(1)[2:12]; names=[x[0] for x in first]
pop=np.asarray([x[3:6] for x in first],float)
inc=np.asarray([x[6] for x in first],float)
raw=np.asarray([x[1:4] for x in tab(2)[2:8]],float).T
pc=np.asarray([[z[1],z[2]] for z in tab(2,1)[2:7]]+[[0,tab(2,1)[7][2]]],float)
price,cost=pc.T
build,fix,CAP=np.asarray([[0,0,0]]+[list(x[1:4]) for x in tab(3)[2:5]],float).T
caps=[0,1000,1800,2600]
dist=np.asarray([z[1:11] for z in tab(4)[2:12]])
for _ in range(5):
    selfcare,semi,disabled = pop.T
    pop = np.array([.95*(1-.045)*selfcare + .07*pop.sum(axis=1),
           .95*(.045*selfcare + .9*semi), .95*(.1*semi + disabled)]).T
assert abs(pop.sum()-sum(x[2] for x in first)*1.02**5)<1e-7,(pop.sum(),sum(x[2] for x in first))
dlimit=inc[:,None]*np.array([.2,.25,.3])
shrink=np.minimum(1,dlimit/(raw@price))
mix=np.broadcast_to(raw,(10,3,6)).copy()
mix[:,:,:5]*=shrink[:,:,None]
daily=(pop[:,:,None]*mix).sum(axis=1)*12/365
dscore=np.select([dist<=300,dist<=500,dist<=650,dist<=1000],[1,.9,.75,.6],0)
t=np.array([0,.60,.75,.85,.95,1.])
levels=np.array([1,.93,.85,.72,.6])
RANGES=[(50,100,1),(101,110,.9),(111,120,.75),(121,200,.6)]
def fixed(A,B,Q,mu):
    for i,s in enumerate(levels):
        d=mu*(A+B*s)
        if i==4 and d>=Q-1e-9:return 1.,s,False
        # Original convention: each non-first tier is open on the left.
        if (i==0 or d>Q*t[i]+1e-9) and d<=Q*t[i+1]+1e-9:return min(d/Q,1.0),s,False
        if i<4 and mu*(A+B*levels[i+1])<=Q*t[i+1]+1e-9 and d>Q*t[i+1]+1e-9:
            return t[i+1], (Q*t[i+1]/mu-A)/B,True
    raise AssertionError((A,B,Q,mu))
def flows(V,W,Q,A,B,mu):
    u,s,fill=fixed(A,B,Q,mu)
    q=mu*(V+s*W);q*=min(1,Q/q.sum())
    assert abs(q.sum()-u*Q)<1e-6
    return (q@price,q@cost,q[:5].sum(),u,fill,s, q)
def breakpoint(V,W,Q,A,B,sub,L,H):
    xs={L,H}
    for i in range(1,5):
        for s in (levels[i-1],levels[i]):
            x=Q*t[i]/(A+B*s)
            if L<x<H:xs.add(x)
    x=Q/(A+B*levels[-1])
    if L<x<H:xs.add(x)
    x=sorted(xs)
    for a,b in zip(x,x[1:]):
        p=2*flows(V,W,Q,A,B,a)[2]; q=2*flows(V,W,Q,A,B,b)[2]
        if (p<sub<q) or (q<sub<p):xs.add(a+(b-a)*(sub-p)/(q-p))
    return sorted(xs)
@lru_cache(None)
def certify(j,k,grp,L,H,op=1.0,closure=True):
    z=np.asarray(grp)
    if not len(z):return None
    data=daily[z]
    distv=dscore[z,j]
    Q=CAP[k];F=fix[k]*op+build[k]*10000/(20*365)
    W=.3*data.sum(axis=0)
    for low,high,sp in RANGES:
        V=(data*(.2*distv[:,None]+.5*sp)).sum(axis=0)
        A=V.sum();B=W.sum()
        P=breakpoint(V,W,Q,A,B,caps[k],L,H)
        ends=[flows(V,W,Q,A,B,u) for u in P]
        if not closure:
            if any(h[4] for h in ends):continue
        low_real=max((F+h[1]-min(2*h[2],caps[k]))/h[0] for h in ends)
        hi_real=min((F*1.08+h[1]-min(2*h[2],caps[k]))/h[0] for h in ends)
        n=max(low,int(np.ceil(100*low_real-1e-10)))
        e=min(high,int(np.floor(100*hi_real+1e-10)))
        if n<=e:
            h=flows(V,W,Q,A,B,1.)
            residuals=[((n/100*q[0]-q[1]+min(2*q[2],caps[k])-F)/F) for q in ends]
            assert min(residuals)>-1e-10 and max(residuals)<=.0800000001
            return dict(sat=float(np.dot((.2*distv+.5*sp+.3*h[5]),pop[z].sum(axis=1))),price=n/100,price_hi=e/100,util=h[3],fill=h[4],mu_lo=L,mu_hi=H,profit_min=min(residuals),profit_max=max(residuals),points=len(P),members=[names[i] for i in grp], visits=float(h[6].sum()))
    return None
@lru_cache(None)
def assign(sites):
    ds=dist[:,sites]
    near=ds.min(axis=1)
    m=ds.argmin(axis=1)
    return tuple(tuple(np.where((near<=1000)&(m==i))[0]) for i in range(len(sites))),float(pop[near<=1000].sum())
def main():
    configs=[]
    for sizes in product(range(4),repeat=10):
        b=sum(build[k] for k in sizes)
        if b<=0 or b>120:continue
        s=tuple(i for i,k in enumerate(sizes) if k)
        g,eligible=assign(s)
        configs.append((b,s,g,eligible,sizes))
    rows=[]; result={}
    for label,lo,hi,op,close in [('raw_fixed',1.,1.,1.,False),('completed',1.,1.,1.,True),('demand_5',.95,1.05,1.,True),('demand_10',.90,1.10,1.,True),('demand_15',.85,1.15,1.,True),('cost_20',1.,1.,1.2,True)]:
        count=full=0;best=None;best_key=None
        for b,s,g,eligible,sizes in configs:
            qs=[]
            for j,grp in zip(s,g):
                a=certify(j,sizes[j],grp,lo,hi,op,close)
                if a is None:break
                qs.append(dict(site=names[j],size=sizes[j],**a))
            if len(s)!=len(qs): continue
            count+=1
            if abs(eligible-pop.sum())<1e-8:full+=1
            score=sum(q['sat'] for q in qs)/pop.sum()
            key=(eligible,round(score,12),-b)
            if best_key is None or key>best_key:
                best_key=key;best=dict(cost_wanyuan=b,eligible_fraction=eligible/pop.sum(),population_score=score,stations=qs)
        result[label]=dict(feasible=count,full_radius=full,best=best)
        rows.append([label,lo,hi,op,close,len(configs),count,full,best and best['eligible_fraction'],best and best['population_score'],best and best['cost_wanyuan']])
        print(label,count,full,best,flush=True)
    json.dump({'population':pop.sum(),'site_configs':len(configs),'models':result},(R/'results/Benchmarks.json').open('w'),indent=2)
    with (R/'results/Benchmarks.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['case','demand_min','demand_max','daily_fixed_cost_multiplier','graph_completion','budget_candidates','financially_feasible','all_radius_eligible','best_eligible_share','best_score','best_build_cost_10k_CNY']);w.writerows(rows)
if __name__=='__main__':main()
