"""Finite synthetic check of the lag projection. Not a continuous instrument test."""
import csv
import numpy as np

rng = np.random.default_rng(20261211)
n = 4096
j = np.arange(2304, 3328)
x = np.arange(j.size)
u = np.zeros(n)
F = lambda f: np.fft.fft(f, norm="ortho")
iF = lambda f: np.fft.ifft(f, norm="ortho")
freq = np.fft.fftfreq(n) * n
rows = []
for mode in (2, 7, 31, 103):
    u[j] = (1 + .4*np.sin(2*np.pi*mode*x/j.size)) / j.size
    U = F(u)
    for eta in (1e-6, 1e-7, 1e-8):
        for _ in range(10):
            def error():
                e=rng.normal(size=n)
                return eta*e/np.abs(e).sum()
            y0 = abs(U)**2 + error()
            radii=np.arange(1,n//2+1)
            absolute=np.bincount(np.abs(freq).astype(int),weights=abs(y0),minlength=n//2+1)
            tails=absolute.sum()-np.cumsum(absolute)
            R=int(radii[np.flatnonzero(tails[1:]<=eta+1e-15)[0]])
            r=np.zeros(n)
            # In unitary DFT, sqrt(n) times this impulse has flat spectrum of modulus 1.
            r[1536]=np.sqrt(n)
            V=F(r)
            d=abs(U+V)**2+error()-y0-abs(V)**2
            d=np.clip(d,-2,2)
            keep=(np.arange(n)>0)&(np.arange(n)<n//2)
            P=lambda z:F(iF(z)*keep)
            underlying=U*np.conj(V)
            assert np.max(abs(P(underlying+np.conj(underlying))-underlying))<1e-13
            assert np.linalg.norm(P(underlying+np.conj(underlying))-np.conj(underlying))>0
            band=abs(freq)<=R+1e-10
            uh=np.zeros(n,complex)
            uh[band]=P(d)[band]/np.conj(V[band])
            err=float(np.linalg.norm(uh-U)**2)
            assert float(np.sum(abs(U[~band])**2)) <= 2*eta+1e-12
            assert err <= (2*np.pi**2+2)*eta+1e-12
            rows.append((mode,eta,R,err))
with open("L1-Threshold-Checks.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(("mode","l1_tolerance","selected_band","squared_spectral_error"));w.writerows(rows)
print(f"{len(rows)} seeded discrete lag-separation, adaptive-band, and error-bound checks passed.")

