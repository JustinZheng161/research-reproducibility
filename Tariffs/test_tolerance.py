"""Recompute full-coverage witnesses by LP and optimize the size of a cover
both at and strictly above each proposed tolerance using an independent MILP."""
from audit import *
from fractions import Fraction as Q
from decimal import Decimal as D, ROUND_HALF_UP
from scipy.optimize import milp,LinearConstraint,Bounds
def read(s):
    with open(out/s) as f:return list(csv.DictReader(f))
vals=read('Tolerance.csv');data=read('Tolerance-witnesses.csv')
coeff=list(zip(*[[Q(a) for a in row.values()][1:] for row in read('Thresholds.csv')]))
def solve(t,strict):
    m=np.array([[x>t if strict else x>=t for x in row] for row in coeff],int)
    if (m.sum(axis=1)==0).any():return 'impossible'
    n=m.shape[1]
    r=milp(np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(m,1,np.inf),options={'mip_rel_gap':0})
    assert r.success and np.all(m@np.rint(r.x)>=1)
    return int(round(r.fun))
output=[]
for rec in vals:
    if rec['policy'].startswith('free'):continue
    t=Q(rec['fraction']);P=set(map(Q,rec['offsets'].split(';')))
    if rec['policy'].startswith('four'):
        k=int(rec['size']);lo=solve(t,False);hi=solve(t,True)
        assert lo==k and (hi=='impossible' or hi>k)
        print(k,lo,hi)
        assert t==Q(next(r['fraction'] for r in vals if r['policy']=='free_'+str(k)))
    ds=[z for z in data if z['policy']==rec['policy']]
    assert len(ds)==339
    for row in ds:
        r=Q(row['price']);q=Q(row['offset'])
        assert q in P and r%Q(1,200)==q
        sp=next(y for upper,y in zip([Q(1),Q(11,10),Q(6,5),Q(2)],[1,.9,.75,.6]) if r<=upper)
        j=s.names.index(row['site']);grp=tuple(s.names.index(n) for n in row['members']);k=int(row['size'])
        Y,F=delivery(j,k,grp,sp)
        x=D(r.numerator)/D(r.denominator)
        prices=np.asarray([float((x*D(int(p))).quantize(D('.01'),rounding=ROUND_HALF_UP)) for p in s.price])
        l,u=lp(Y,prices-s.cost,s.caps[k],F,.1)
        est=min(l,(.08-u)/1.08)
        assert abs(est-float(row['tau']))<1e-10 and est>float(t)-1e-10
        output.append([rec['policy'],row['site'],k,row['members'],float(r),l,u,est,abs(est-float(row['tau']))])
save('LP-comparison.csv',['policy','site','size','members','price','minimum','maximum','tolerance','absolute_difference'],output)
print('LP pairs',len(output),'max error',max(r[-1] for r in output))
