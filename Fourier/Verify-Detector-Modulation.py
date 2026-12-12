"""Analytic rectangular fixture for the omitted-band comparison, not instrument data."""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import quad
out=Path(__file__).parent
def expint(x,lo,hi):
    d=hi-lo; return d*np.exp(1j*x*(lo+hi)/2)*np.sinc(x*d/(2*np.pi))
rows=[]
for intervals in [[(.125,.875,1)],[(.125,.38,1.2),(.61,.811,.74)],[(.16,.215,.5),(.37,.58,1.38),(.63,.7,.9)]]:
    energy=sum((hi-lo)*c*c for lo,hi,c in intervals)
    def U(x):return sum(c*expint(x,lo,hi) for lo,hi,c in intervals)
    def base(x):return abs(U(x))**2/(2*np.pi)
    for R0 in (1.,3.7,7.):
        for m in (3,7,13):
            omega=np.linspace(-m//2,m//2,m)*(2*R0+1.7)
            miss=[];err=[]
            for shift in omega:
                a,b=shift-R0,shift+R0
                d=quad(base,a,b,epsabs=2e-12)[0]
                mod=quad(lambda x:base(x+shift),-R0,R0,epsabs=2e-12)[0]
                miss.append(d);err.append(abs(d-mod))
            assert sum(miss)<=energy+2e-12
            assert min(miss)<=energy/m+2e-12
            for tol in (1e-5,.01,.05):
                for sign in (-1,1):
                    z=np.array([energy-v+sign*tol for v in miss])
                    errmax=abs(max(z)-energy)
                    assert errmax<=tol+energy/m+2e-12
                    rows.append((len(intervals),R0,m,sign,tol,energy,min(miss),sum(miss),max(err),errmax))
with (out/'Detector-Modulation-Checks.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['segments','central_band_radius','shifts','error_sign','error_size','energy','min_omission','sum_omissions','largest_change_of_variable_residual','max_estimator_error']);w.writerows(rows)
print(len(rows),'finite fixture checks of modulation identity and maximum-of-replies bound; not a proof.')
