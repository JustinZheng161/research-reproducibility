"""Exact finite cash breakpoint matrix, minimum cover and maximin fixed-cost tolerance."""
from phase import *
h=Q(1,200);d=Q(1,10)
used=sorted(set(members[full].ravel())-{M})
assert len(used)==339
I={i:list(intervals(i,d,True)) for i in used}
cuts={Q(0),h}
for i in used:
    for l,u,lc,uc,sp in I[i]:
        cuts.update([l%h,u%h])
        for p in price[:5]:
            for n in range(int(l*100*p)-1,int(u*100*p)+1):
                x=Q(2*n+1,200*p)
                if l<=x<=u:cuts.add(x%h)
cuts=sorted(cuts)
T=[v for a,b in zip(cuts,cuts[1:]) for v in (a,(a+b)/2)]
print('cells',len(cuts)-1,flush=True)
@lru_cache(None)
def amount(i,sp,charge):
    F=station(i,sp)[1]
    a,b=[dot(vec,charge)-target for vec,target in endpoints(i,d,sp,charge)]
    return min(a/F,-b/(Q(108,100)*F))
def best(i,q):
    ans=(Q(-1),None)
    for l,u,lc,uc,sp in I[i]:
        x=q+h*((l-q)//h)
        if x<l or (x==l and not lc):x+=h
        while x<u or x==u and uc:
            b=amount(i,sp,cash(x))
            assert b>=0
            if b>ans[0]:ans=(b,x)
            x+=h
    return ans
def matrix(T):
    return [[best(i,q)[0] for q in T] for i in used]
B=matrix(T);unique=sorted({v for row in B for v in row if v>=0})
U=min(max(row) for row in B);print('upper',float(U),U,'levels',len(unique),'binding',[(i,stations[i]) for i,row in zip(used,B) if max(row)==U])
print('memo',amount.cache_info(),flush=True)
def cover(V,t,k):
    # Branch on a required type with fewest accepting choices. Remove dominated columns.
    mm=[sum(1<<i for i,v in enumerate(col) if v>=t) for col in zip(*V)]
    idx={}; 
    for j,b in enumerate(mm):idx.setdefault(b,j)
    cols=[m for m in idx if not any((m|z)==z and m!=z for z in idx)]
    cand=[[m for m in cols if m>>i&1] for i in range(len(V))]
    @lru_cache(None)
    def f(R,k):
        if not R:return ()
        if not k:return None
        cc=min((c for i,c in enumerate(cand) if R>>i&1),key=len)
        for m in sorted(cc,key=lambda x:(R&x).bit_count(),reverse=True):
            if k==1 and R&~m:continue
            r=f(R&~m,k-1)
            if r is not None:return (idx[m],)+r
        return None
    return f((1<<len(V))-1,k)
def solve(V,T,k):
    levels=sorted({b for row in V for b in row if b>=0});lo=-1;hi=len(levels)
    while hi-lo>1:
        mid=(lo+hi)//2
        if cover(V,levels[mid],k) is not None:lo=mid
        else:hi=mid
    if lo<0:return None
    b=levels[lo];sol=cover(V,b,k)
    assert min(max(row[v] for v in sol) for row in V)==b
    return b,[T[x] for x in sol],(levels[hi] if hi<len(levels) else None)
cert=[];rows_out=[]
def record(name,Z):
    g=[max((best(i,q)[0],q,best(i,q)[1]) for q in Z) for i in used]
    b=min(v[0] for v in g)
    print(name,'min',float(b),[float(x) for x in Z],flush=True)
    rows_out.append([name,len(Z),float(b),str(b),';'.join(map(str,Z))])
    for i,(v,q,r) in zip(used,g):
        j,k,L=stations[i]
        cert.append([name,s.names[j],k,''.join(s.names[c] for c in L),str(q),str(r),float(v),str(v)])
record('prior',[Q(z,10000) for z in [7,17,24,41]])
record('equal',[Q(z,1000) for z in range(5)])
for key,V,tt in [('free',B,T),('four_decimal',None,[Q(z,10000) for z in range(50)])]:
    if V is None:V=matrix(tt)
    for k in range(4,12):
        b,Z,nxt=solve(V,tt,k)
        record(key+'_'+str(k),Z)
        if b==min(map(max,V)):break
save('Tolerance.csv',['policy','size','tau','fraction','offsets'],rows_out)
save('Tolerance-witnesses.csv',['policy','site','size','members','offset','price','tau','fraction'],cert)
save('Thresholds.csv',['offset']+list(used),([str(t)]+[str(v) for v in col] for t,col in zip(T,zip(*B))))
