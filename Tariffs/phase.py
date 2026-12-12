"""Exact rational interval, cash-threshold and common-offset calculations.
Use the station and layout index produced by audit.py. No LP calls or floating
point decisions are used to form the tariff sets or count the grid hits."""
from pathlib import Path
import Solve as s, numpy as np, csv, hashlib,itertools
from functools import lru_cache
from fractions import Fraction as Q
from bisect import bisect_left,bisect_right
out=Path('results')
def save(name,head,X):
    with (out/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(head);w.writerows(X)
for file,sha in [i.split('\t') for i in Path('Input-Manifest.tsv').read_text().splitlines()[2:]]:
    b=(Path('inputs')/file).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha
station_rows=list(csv.reader(open(out/'Radius-by-station.csv')))[1:]
rows=list(csv.reader(open(out/'Radius-by-layout.csv')))[1:]
stations=[(s.names.index(a),int(k),tuple(s.names.index(q) for q in mem)) for a,k,mem,*_ in station_rows]
indices={st:i for i,st in enumerate(stations)}
M=len(indices)
members=np.full((len(rows),7),M,dtype=int)
full=np.array([int(r[2]) for r in rows],bool)
for row,(code,*_) in enumerate(rows):
    ij=tuple(i for i,v in enumerate(code) if v!='0');grp=s.assign(ij)[0]
    for t,(i,g) in enumerate(zip(ij,grp)):members[row,t]=indices[i,int(code[i]),g]
members=members[:,:(members!=M).sum(axis=1).max()]
assert M==447 and full.sum()==14185
price=tuple(map(int,s.price));cost=tuple(map(int,s.cost))
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
daily=[]
for data in s.first:
    p,q,r=[Q(int(z)) for z in data[3:6]]
    for year in range(5):
        p,q,r=(Q(95,100)*Q(955,1000)*p+Q(7,100)*(p+q+r),Q(95,100)*(Q(45,1000)*p+Q(9,10)*q),Q(95,100)*(Q(1,10)*q+r))
    row=[Q(0)]*6
    for count,raw,pc in zip([p,q,r],s.raw,[20,25,30]):
        n=list(map(lambda x:Q(str(x)),raw));f=min(Q(1),Q(int(data[6])*pc,100)/dot(n,price))
        for l in range(6):row[l]+=count*n[l]*Q(12,365)*(f if l<5 else Q(1))
    daily.append(row)
assert abs(sum(map(sum,daily))-s.daily.sum())<1e-8
@lru_cache(None)
def station(i,sp):
    j,k,g=stations[i];cap=int(s.CAP[k]);F=Q(int(s.fix[k]))+Q(int(s.build[k])*10000,7300)
    a=[Q(str(s.dscore[o,j]))/5+sp/2 for o in g]
    n=[sum(daily[o]) for o in g];A=dot(n,a);B=sum(n)*Q(3,10)
    for u,w in zip([60,75,85,95,100],[100,93,85,72,60]):
        score=Q(w,100);t=Q(cap*u,100)
        if A+B*score<=t or u==100:break
        if A+B*Q({60:93,75:85,85:72,95:60}[u],100)<=t:
            score=(t-A)/B;break
    alpha=min(Q(1),cap/(A+B*score))
    y=tuple(tuple(v*alpha*(x+Q(3,10)*score) for v in daily[o]) for o,x in zip(g,a))
    return y,F,s.caps[k]
@lru_cache(None)
def spread(i,sp,order):
    y,F,K=station(i,sp);v=[Q(0)]*6;z=[Q(0)]*6
    for row in y:
        left=sum(row)
        for a in order:
            val=min(2*row[a],left);left-=val
            v[a]+=row[a];z[a]+=val-row[a]
        assert left==0
    return v,z
def order_at(charge):
    g=[a-b for a,b in zip(charge,cost)]
    assert min(g[:5])>g[5]
    return tuple(sorted(range(6),key=lambda x:-g[x]))
@lru_cache(None)
def cash(x):
    return tuple(Q(int(p*100*x+Q(1,2)),100) for p in price)
def raw(x):return [x*p for p in price]
def endpoints(i,d,sp,charge):
    y,F,K=station(i,sp)
    v,z=spread(i,sp,order_at(charge));zz=[d*j for j in z]
    for sign in [-1,1]:
        vec=[j+sign*k for j,k in zip(v,zz)]
        subsidy=min(2*sum(vec[:5]),K)
        yield vec,dot(vec,cost)-subsidy+(F if sign<0 else Q(108,100)*F)
def test(i,x,d,sp,rounding):
    charge=cash(x) if rounding else raw(x)
    return [dot(vec,charge)-target for vec,target in endpoints(i,d,sp,charge)]
def roots(i,d,sp):
    vals=[]
    for a,b in [(Q(4,5),Q(5,6)),(Q(5,6),Q(7,8)),(Q(7,8),Q(1)),(Q(1),Q(3))]:
        rr=[target/dot(v,price) for v,target in endpoints(i,d,sp,raw((a+b)/2))]
        vals.append(rr)
    ans=[]
    for j in (0,1):
        for r in [q[j] for q in vals]:
            if r>=Q(4,5) and test(i,r,d,sp,False)[j]==0:
                ans.append(r);break
    assert len(ans)==2,(i,d,sp,vals)
    return ans
def crossing(i,d,sp,x,which):
    cuts=set()
    for p in price[:5]:
        for k in range(int((x-Q(1,2000))*100*p)-1,int((x+Q(1,2000))*100*p)+2):cuts.add(Q(2*k+1,200*p))
    z=sorted(cuts)
    def crosses(q):
        a,b=test(i,q,d,sp,True)
        return a>=0 if which==0 else b>0
    assert not crosses(z[0]) and crosses(z[-1])
    a=0;b=len(z)-1
    while b-a>1:
        m=(b+a)//2
        if crosses(z[m]):b=m
        else:a=m
    return z[b]
tiers=[(Q(1,2),Q(1),Q(1)),(Q(1),Q(11,10),Q(9,10)),(Q(11,10),Q(6,5),Q(3,4)),(Q(6,5),Q(2),Q(3,5))]
def intervals(i,d,rounding):
    for lo,hi,sp in tiers:
        y,F,K=station(i,sp)
        v=[sum(x) for x in zip(*y)]
        def net(x):return dot(v,raw(x))-dot(v,cost)+min(2*sum(v[:5]),K)
        wiggle=sum(v[:5])/200
        if net(lo)-wiggle>Q(108,100)*F or net(hi)+wiggle<F:continue
        assert net(Q(4,5))+wiggle<F
        l,u=roots(i,d,sp)
        if rounding:
            l=crossing(i,d,sp,l,0);u=crossing(i,d,sp,u,1)
        lower=max(lo,l);upper=min(hi,u)
        lc=(lo==Q(1,2) or lower>lo)
        uc=not rounding or hi<u
        if lower<upper or (lower==upper and lc and uc):yield lower,upper,lc,uc,sp
if __name__=="__main__":
    pass
    summary=[]; arcs=[]; detail=[];witness=[]
    for d in [Q(1,10),Q(11,100),Q(3,25)]:
      for rounded in [False,True]:
        I=[list(intervals(i,d,rounded)) for i in range(M)]
        print('station intervals',float(d),rounded, np.unique(list(map(len,I)),return_counts=True),flush=True)
        for i,band in enumerate(I):
            j,k,g=stations[i]
            for l,u,lc,uc,sp in band:
                arcs.append([float(d),int(rounded),s.names[j],k,''.join(s.names[v] for v in g),float(l),float(u),int(lc),int(uc),float(u-l),str(l),str(u),str(sp)])
        valid=np.r_[[bool(z) for z in I],True]
        C=valid[members].all(axis=1)&full
        for den in [100,200,1000]:
            h=Q(1,den); events=sorted({x%h for band in I for a in band for x in a[:2]}|{Q(0),h})
            t=[f for a,b in zip(events,events[1:]) for f in (a,(a+b)/2)]
            z=np.zeros((M+1,len(t)),dtype=bool);z[-1]=True
            pos={v:2*j for j,v in enumerate(events)}
            for i,band in enumerate(I):
                for l,u,lc,uc,sp in band:
                    if u-l>h or (u-l==h and (lc or uc)):z[i]=True;continue
                    left=pos[l%h]+int(not lc);right=pos[u%h]+int(uc)
                    if u//h==l//h:z[i,left:right]=True
                    else:z[i,left:]=True;z[i,:right]=True
            val=np.ones((full.sum(),len(t)),dtype=bool)
            for col in members[full].T:val&=z[col]
            counts=val.sum(axis=0)
            assert counts[0]==([0,0,14185] if d==Q(1,10) else ([0,0,6419 if rounded else 6466] if d==Q(11,100) else [0,0,0]))[[100,200,1000].index(den)]
            ties=np.where(counts==counts.max())[0]
            ix=max(ties,key=lambda v:events[v//2+1]-events[v//2] if v%2 else Q(0))
            v0,v1=(events[ix//2],events[ix//2+1]) if ix%2 else (t[ix],t[ix])
            for qid in [0,ix]:
                for i,band in enumerate(I):
                    ok=False
                    for l,u,lc,uc,sp in band:
                        q=(l-t[qid])//h*h+t[qid]
                        if q<l or (q==l and not lc):q+=h
                        ok=(q<u or (q==u and uc))
                        if ok:
                            low,high=test(i,q,d,sp,rounded)
                            assert low>=0 and high<=0
                            break
                    assert ok==z[i,qid]
            row=[float(d),int(rounded),float(h),int(C.sum()),int(val.any(axis=1).sum()),counts[0],counts.max(),int(val.all(axis=1).sum()),float(v0),float(v1),float(t[ix]),len(events)-1,str(t[ix])]
            print('phase',row,flush=True);summary.append(row)
            for a,b,n1,n2 in zip(events,events[1:],counts[::2],counts[1::2]):detail.append([float(d),int(rounded),float(h),float(a),float(b),n1,n2])
    save('Grid-policy.csv',['delta','rounded','step','continuous','some_common_offset','zero','best_single_offset','every_offset','best_cell_left','best_cell_right','representative','cells','exact_representative'],summary)
    save('Phase-sweep.csv',['delta','rounded','step','left','right','at_left','inside'],detail)
    save('Station-intervals.csv',['delta','rounded','site','size','members','lower','upper','left_closed','right_closed','width','exact_left','exact_right','score'],arcs)
