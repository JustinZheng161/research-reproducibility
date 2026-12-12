"""Independent station-by-station LP test for the four published offsets.
Recompute the posted price from an interval witness, and recheck actual
service volumes by cap-split LPs (not the endpoint / median solver)."""
from audit import *
from fractions import Fraction as Q
from itertools import combinations
from decimal import Decimal, ROUND_HALF_UP
policy=[Q(i,10000) for i in [7,17,24,41]]
h=Q(1,200)
accepted={};verified=[]
for x in csv.DictReader(open(out/'Station-intervals.csv')):
    if x['delta']!='0.1' or x['rounded']!='1':continue
    key=(x['site'],int(x['size']),x['members'])
    lower,upper=Q(x['exact_left']),Q(x['exact_right'])
    for q in policy:
        r=q+h*(-((q-lower)//h))
        if r==lower and not int(x['left_closed']):r+=h
        if r<upper or (r==upper and int(x['right_closed'])):
            accepted.setdefault(key,(q,r))
groups=[]
for row in rows:
    if not row[2]:continue
    code=row[0]; ix=tuple(j for j,c in enumerate(code) if c!='0')
    groups.extend((s.names[j],int(code[j]),''.join(s.names[q] for q in g)) for j,g in zip(ix,s.assign(ix)[0]))
for name,k,g in sorted(set(groups)):
    q,r=accepted[name,k,g]
    sp=next(v for hi,v in zip([Q(1),Q(11,10),Q(6,5),Q(2)],[1,.9,.75,.6]) if r<=hi)
    z=Decimal(r.numerator)/Decimal(r.denominator)
    posted=np.array([float((z*int(p)).quantize(Decimal('.01'),rounding=ROUND_HALF_UP)) for p in s.price])
    y,F=delivery(s.names.index(name),k,tuple(s.names.index(c) for c in g),sp)
    lo,hi=lp(y,posted-s.cost,s.caps[k],F,.1)
    assert lo>=-1e-10 and hi<=.08+1e-10
    verified.append([name,k,g,float(q),float(r),*posted,lo,hi])
assert len(verified)==339
save('Verified-four-offsets.csv',['site','size','members','offset','multiplier','charge_1','charge_2','charge_3','charge_4','charge_5','charge_6','min_margin','max_margin'],verified)
print('LP verified',len(verified), 'minimum',min(z[-2] for z in verified),'maximum',max(z[-1] for z in verified))
# Compare independent full-grid counts to exact rational enumeration.
for rec in csv.DictReader(open(out/'Grid-policy.csv')):
    i=[.01,.005,.001].index(float(rec['step']))
    name='Rounded-radii.csv' if int(rec['rounded']) else 'Radius-by-layout.csv'
    n=sum(int(row['full'])==1 and float(row[['rad_010','rad_005','rad_001'][i]])>=float(rec['delta'])-1e-10 for row in csv.DictReader(open(out/name)))
    assert n==int(rec['zero'])
print('Matched all 18 zero-offset counts.')
