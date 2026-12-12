"""Exact service-substitution radii for three tariff lattices. Solve.py reads the five input workbooks."""
import numpy as np, csv,json,hashlib,itertools
from pathlib import Path
from functools import lru_cache
from scipy.optimize import linprog
import Solve as s
HERE=Path(__file__).resolve().parent
for i,row in enumerate((HERE/'Input-Manifest.tsv').read_text().splitlines()[2:],1):
    file,sha=row.split('\t')
    b=(HERE/'inputs'/file).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha
out=HERE/'results';out.mkdir(exist_ok=True)
def weighted_spread(y,a):
    # The minimizing weighted median is one of the six entries of a.
    return (y@np.abs(a[:,None]-a[None,:])).min(axis=1).sum()
def support(y,net,cap):
    paid=(s.price>0)*2.
    levels={0.,1.}
    for a,b in itertools.combinations(range(6),2):
        if paid[a]!=paid[b]:
            x=(net[b]-net[a])/(paid[a]-paid[b])
            if 0<x<1:levels.add(x)
    z=y.sum(axis=0)
    return [(v,z@(net+v*paid)+(1-v)*cap,weighted_spread(y,net+v*paid)) for v in sorted(levels)]
def limits(lines,delta,F):
    return ((min(i-delta*w for v,i,w in lines if v==0 or v==1)-F)/F,
            (min(i+delta*w for v,i,w in lines)-F)/F)
def radius(lines,F):
    def rat(u,w):
        return u/w if w>1e-10 else (1 if u>=-1e-9 else -1)
    lower=min(rat(i-F,w) for v,i,w in lines if v==0 or v==1)
    upper=max(rat(1.08*F-i,w) for v,i,w in lines)
    return min(1,lower,upper)
def lp(y,net,cap,F,d):
    n,m=y.shape; bounds=list(zip(((1-d)*y).ravel(),((1+d)*y).ravel()))
    paid=np.tile((s.price>0)*2.,n); cc=np.tile(net,n)
    eq=np.kron(np.eye(n),np.ones((1,m)));rhs=y.sum(axis=1)
    answers=[]
    for capped in (False,True):
        for sign in (1,-1):
            fit=linprog(sign*(cc if capped else cc+paid),A_ub=[-paid if capped else paid],b_ub=[-cap if capped else cap],A_eq=eq,b_eq=rhs,bounds=bounds,method='highs')
            if fit.status==2:continue
            assert fit.success
            answers.append((cc@fit.x+min(cap,paid@fit.x)-F)/F)
    return min(answers),max(answers)
@lru_cache(None)
def delivery(site,k,grp,sp):
    d=s.daily[list(grp)]
    alpha=.2*s.dscore[list(grp),site]+.5*sp
    u,score,_=s.fixed(alpha@d.sum(axis=1),.3*d.sum(),s.CAP[k],1.)
    y=d*(alpha+.3*score)[:,None]
    y*=min(1.,s.CAP[k]/y.sum())
    return y,float(s.fix[k]+s.build[k]*1e4/(20*365))
station_rows=[];tests=[]
@lru_cache(None)
def station(site,k,grp):
    best=[(-1.,0.) for _ in (10,5,1)]
    for low,high,sp in s.RANGES:
        y,F=delivery(site,k,grp,sp);nom=y.sum(axis=0)
        sub=min(s.caps[k],2*nom[:5].sum())
        lower=max((low*10 if low==50 else (low-1)*10+1),int(np.ceil((F+nom@s.cost-sub)/(nom@s.price)*1000-1e-8)))
        upper=min(high*10,int(np.floor((F*1.08+nom@s.cost-sub)/(nom@s.price)*1000+1e-8)))
        for m in range(lower,upper+1):
            r=m/1000
            net=r*s.price-s.cost;lines=support(y,net,s.caps[k]);rad=radius(lines,F)
            assert rad>=-1e-8
            for i,step in enumerate((10,5,1)):
                if m%step==0 and rad>best[i][0]:best[i]=(rad,r)
            if m%10==0:
                tests.append((y,net,s.caps[k],F,rad))
    station_rows.append([s.names[site],k,''.join(s.names[q] for q in grp),*sum([list(z) for z in best],[])])
    return best
rows=[]
for config in itertools.product(range(4),repeat=10):
    b=sum(s.build[k] for k in config)
    if not 0<b<=120:continue
    sites=tuple(j for j,k in enumerate(config) if k)
    groups,eligible=s.assign(sites)
    z=[station(j,config[j],g) for j,g in zip(sites,groups)]
    rad=np.min([[x[0] for x in st] for st in z],axis=0)
    assert rad[0]<=rad[1]+1e-10 and rad[1]<=rad[2]+1e-10
    rows.append([''.join(map(str,config)),b,int(abs(eligible-s.pop.sum())<1e-5),*rad])
def save(name,header,items):
    with open(out/name,'w',newline='') as f:
        writer=csv.writer(f);writer.writerow(header);writer.writerows(items)
save('Radius-by-layout.csv',['layout','cost_10k','full','rad_010','rad_005','rad_001'],rows)
save('Radius-by-station.csv',['site','size','members','rad_010','tariff_010','rad_005','tariff_005','rad_001','tariff_001'],station_rows)
print('layouts,stations,tariff cases',len(rows),len(station_rows),len(tests))
A=np.asarray([r[1:] for r in rows])
for v in (0,1):
    a=A[A[:,1]>=v,2:]
    for d in (0,.05,.06,.07,.08,.09,.10,.11,.12):
        print('full',v,'delta',d,(a>=d-1e-10).sum(axis=0))
    print('maxima',a.max(axis=0))
    for i in range(3):
        opts=[r for r in rows if r[2]>=v and abs(r[3+i]-a[:,i].max())<1e-10]
        print(i,len(opts),min(opts,key=lambda x:x[1]))
assert len(rows)==15207 and (A[:,2]>=0).sum()==13399 and (A[:,2]>=.05).sum()==8320 and (A[:,2]>=.1).sum()==0
assert ((A[:,2]>=.05)&(A[:,1]==1)).sum()==7756
rng=np.random.default_rng(631231)
errors=[]; sides=[]
for i in rng.choice(len(tests),min(180,len(tests)),replace=False):
    y,net,cap,F,rad=tests[i];lines=support(y,net,cap)
    for d in [rad,.05,.10]:
        est=limits(lines,d,F);ref=lp(y,net,cap,F,d)
        errors.append(np.max(np.abs(np.subtract(est,ref))))
        if d==rad: assert min(abs(est[0]),abs(est[1]-.08))<1e-8
    # Independent numerical stress on an artificial cap placed inside the attainable range.
    K=2*y[:,:5].sum()
    est=limits(support(y,net,K),.10,F);ref=lp(y,net,K,F,.10)
    sides.append(np.max(np.abs(np.subtract(est,ref))))
assert max(errors+sides)<1e-8
print('LP pairs baseline:',len(errors),max(errors),'synthetic cap:',len(sides),max(sides))
print('selected layout')
for site,k,grp in [(5,1,(4,5)),(7,1,(3,7)),(8,3,(2,6,8)),(9,1,(0,1,9))]:
    y,F=delivery(site,k,grp,1)
    r=.86 if site==8 else .88
    ll=support(y,r*s.price-s.cost,s.caps[k])
    print(s.names[site],r,limits(ll,0,F),limits(ll,.1,F),radius(ll,F),station(site,k,grp))
