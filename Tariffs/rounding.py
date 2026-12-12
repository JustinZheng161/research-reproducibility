"""Tariff score evaluated before half-up rounding; integer arithmetic for cash."""
from audit import *
print(s.price)
from decimal import Decimal as D
@lru_cache(None)
def rounded(m):
    return np.array([float((D(str(p))*D(int(m))/1000).quantize(D('.01'),rounding='ROUND_HALF_UP')) for p in s.price])
@lru_cache(None)
def cash(site,k,grp):
    best=[-1.]*3
    for lo,hi,sp in s.RANGES:
        y,F=delivery(site,k,grp,sp);q=y.sum(axis=0);sub=min(s.caps[k],2*q[:5].sum())
        wiggle=.005*q[:5].sum()
        low=max(500 if lo==50 else 10*(lo-1)+1,int(np.ceil((F+q@s.cost-sub-wiggle)/(q@s.price)*1000-1e-8)))
        high=min(hi*10,int(np.floor((1.08*F+q@s.cost-sub+wiggle)/(q@s.price)*1000+1e-8)))
        for m in range(low,high+1):
            ll=support(y,rounded(m)-s.cost,s.caps[k])
            u,v=limits(ll,0,F)
            if u< -1e-11 or v>.08+1e-11:continue
            rr=radius(ll,F)
            for j,h in enumerate((10,5,1)):
                if m%h==0:best[j]=max(best[j],rr)
    return best
rr=[]
for code,_,full,*_ in rows:
    ij=[i for i,v in enumerate(code) if v!='0'];grp=s.assign(tuple(ij))[0]
    rr.append([code,full,*np.min([cash(i,int(code[i]),g) for i,g in zip(ij,grp)],axis=0)])
save('Rounded-radii.csv',['layout','full','rad_010','rad_005','rad_001'],rr)
B=np.array([row[2:] for row in rr])
for d in (0,.05,.10,.11,.12):
    z=B>=d-1e-10
    print('rounded',d,z.sum(axis=0),z[A[:,1]==1].sum(axis=0),'lost',((A[:,2:]>=d-1e-10)&~z).sum(axis=0),'gained',((A[:,2:]<d-1e-10)&z).sum(axis=0))
print('min max',B.min(axis=0),B.max(axis=0))
