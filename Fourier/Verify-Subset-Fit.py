"""Synthetic check of the second (cell-subset) stage of bounded-gain recovery."""
import csv
import numpy as np
from scipy.optimize import linprog

rng=np.random.default_rng(12361211)
a=.5; L=.75; c=1-a
rows=[]
for eta in (3e-2,9e-3,2e-3,7e-4,1e-4):
    s=np.sqrt(eta+eta**2)+eta
    for n in (2,4,8):
        h=L/n
        A=(np.arange(1,1<<n,dtype=np.uint32)[:,None]>>np.arange(n)&1).astype(float)
        for trial in range(5):
            base=rng.uniform(-.11,.11,size=n); base-=base.mean()
            x=np.arange(64)/64
            p=1+base[:,None]+min(.12,s/np.sqrt(L))*np.sin(2*np.pi*x)[None,:]
            pbar=p.mean(axis=1)
            assert np.isclose(p.mean(),1)
            actual_s=np.sqrt(L*np.mean((p-pbar[:,None])**2))
            assert actual_s<=s+1e-12
            m=h*np.mean(p**2,axis=1)
            z=A@m+rng.uniform(-eta,eta,size=A.shape[0])
            fit=linprog(np.ones(n),A_ub=np.r_[A,-A],b_ub=np.r_[z+eta,-z+eta],
                  bounds=[(h*(1-a)**2,h*(1+a)**2)]*n,method="highs")
            assert fit.success
            mhat=fit.x
            q=np.sqrt(m/h); qhat=np.sqrt(mhat/h)
            assert np.abs(mhat-m).sum()<=4*eta+1e-8
            assert h*np.abs(q-qhat).sum()<=2*eta/c+1e-8
            assert h*np.abs(q-pbar).sum()<=actual_s**2/(2*c)+1e-10
            qhat=qhat/(h*qhat.sum())*L
            err=L*np.mean(np.abs(p-qhat[:,None]))
            assert err<=np.sqrt(L)*s+(s**2+4*eta)/c+1e-8
            rows.append((eta,n,trial,actual_s,err))
with open("Subset-Fit-Checks.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(("effective_error","cells","trial","cell_l2_error","tv"));w.writerows(rows)
print(f"{len(rows)} synthetic subset fits, cell-variance identities and TV bounds passed.")

