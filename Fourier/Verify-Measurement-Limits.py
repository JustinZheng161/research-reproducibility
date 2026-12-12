"""Verification and finite numerical illustrations. Requires NumPy."""
import csv
from fractions import Fraction as F
from pathlib import Path
import numpy as np

def walsh(n):
    assert n>=1 and (n&(n-1))==0
    a=np.ones((1,1),dtype=np.int64)
    while len(a)<n:
        a=np.block([[a,a],[a,-a]])
    return a

def signs(n):
    p=q=np.ones(1,dtype=np.int64)
    while len(p)<n:
        p,q=np.r_[p,q],np.r_[p,-q]
    return np.r_[p,-p],p,q

def simplex(v):
    u=np.sort(v)[::-1]
    lam=(np.cumsum(u)-1)/np.arange(1,len(u)+1)
    rho=np.flatnonzero(u>lam)[-1]
    return np.maximum(v-lam[rho],0)

def reconstruct(h, y_obs):
    z=np.r_[1,2*np.sqrt(np.clip(y_obs,1,4))-3]
    bp=h.T@z/len(h)
    return simplex(bp)

def verify_algebra():
    ntest=0
    for n in (1,2,4,8,16,32,64,128,256):
        s,p,q=signs(n)
        assert np.all(np.abs(s)==1) and s.sum()==0
        corr=(np.correlate(p,p,'full')+np.correlate(q,q,'full'))
        target=np.zeros(2*n-1,dtype=np.int64)
        target[n-1]=2*n
        assert np.array_equal(corr,target)
        h=walsh(n)
        assert np.array_equal(h@h.T,n*np.eye(n,dtype=np.int64))
        assert np.array_equal(h[0],np.ones(n,dtype=np.int64))
        ntest+=1
    # Analytic sharpness witnesses for the dictionary constants.
    assert F(4-1,2)==F(3,2)
    for k in (3,6,9,12):
        t=F(1,2**k)
        assert (F(4)-(2-t)**2)/(2*t)==2-t/2
    return ntest

def verify_noisy_histograms():
    rng=np.random.default_rng(20261211)
    rows=[]
    for n in (2,4,8,16,32,64,128,256):
        h=walsh(n)
        for eps in (1e-4,1e-3,1e-2,1e-1):
            bound=np.sqrt(n-1)*eps
            worst=0
            for i in range(25):
                p=rng.dirichlet(np.full(n,0.3 if i%2 else 3.0))
                y=((3+h[1:]@p)/2)**2
                assert np.max(np.abs(reconstruct(h,y)-p))<1e-12
                noise=eps*rng.choice([-1.0,1.0],size=n-1)
                recovered=reconstruct(h,y+noise)
                assert np.min(recovered)>=0 and abs(recovered.sum()-1)<1e-12
                error=np.sum(np.abs(recovered-p))
                assert error<=bound+1e-12
                worst=max(worst,error)
            rows.append((n,eps,worst,bound))
    return rows

def smooth_step(t):
    x=np.asarray(t,dtype=float)
    a=np.zeros_like(x); b=np.zeros_like(x)
    pos=x>0
    a[pos]=np.exp(-1/x[pos])
    pos=x<1
    b[pos]=np.exp(-1/(1-x[pos]))
    return a/(a+b)

def _moments(n,z):
    """Rudin--Shapiro polynomial and the first two Euler derivatives."""
    p=[np.ones_like(z),np.zeros_like(z),np.zeros_like(z)]
    q=[v.copy() for v in p]
    k=1
    while k<n:
        zk=z**k
        u=[zk*q[0],zk*(q[1]+k*q[0]),zk*(q[2]+2*k*q[1]+k*k*q[0])]
        p,q=[x+y for x,y in zip(p,u)],[x-y for x,y in zip(p,u)]
        k*=2
    zn=z**n
    return ((1-zn)*p[0],
            (1-zn)*p[1]-n*zn*p[0],
            (1-zn)*p[2]-2*n*zn*p[1]-n*n*zn*p[0])

def _cell_rule(nq):
    k,w=np.polynomial.legendre.leggauss(nq)
    regions=[(.025,.125),(.125,.875),(.875,.975)]
    tau=np.concatenate([lo+(k+1)*(hi-lo)/2 for lo,hi in regions])
    qw=np.concatenate([w*(hi-lo)/2 for lo,hi in regions])
    psi=smooth_step((tau-.025)/.10)*smooth_step((1-tau-.025)/.10)
    return tau,qw*psi

def _traces(n,freqs,nq,ordinary_only=False):
    b,L,amp=.125,.75,.5
    h=L/(2*n);t,v=_cell_rule(nq)
    vm=np.array([v,v*t,v*t*t]).T
    out=[]
    for j in range(0,len(freqs),2048):
        xi=freqs[j:j+2048]
        xh=xi*h
        M0,M1,M2=(np.exp(1j*xh[:,None]*t)@vm).T
        S0,S1,S2=_moments(n,np.exp(1j*xh))
        fac=amp*h*np.exp(1j*xi*b)
        F0=M0*S0
        if ordinary_only:
            out.append(fac*F0)
        else:
            F2=F0*(1+b*b)+2*b*h*(M0*S1+M1*S0)+h*h*(M0*S2+2*M1*S1+M2*S0)
            out.append(np.c_[fac*F0,fac*F2])
    return np.concatenate(out)

def _all_masks(n,xi,nq):
    ordinary=_traces(n,xi,nq)
    shift_plus=_traces(n,xi+8*np.pi,nq,True)
    shift_minus=_traces(n,xi-8*np.pi,nq,True)
    return np.c_[ordinary,ordinary[:,0]+(shift_plus-shift_minus)/(8j)]

def spectral_grid():
    """Full symmetric band with fixed frequency mesh; maxima are still sampled."""
    b,L,amp=.125,.75,.5
    t,v=_cell_rule(64)
    gamma=v.sum()
    rows=[]
    for n in (16,64,256,1024):
        m=2*n; h=L/m
        base_step=.25
        r=int(np.floor((2*np.pi/h)/base_step));xi=np.arange(2*r+1)*.125
        fine=_all_masks(n,xi,64)
        coarse=fine[::2]
        # Compare cell quadrature orders on a representative subset of the dense mesh.
        ij=np.linspace(0,len(xi)-1,121,dtype=int)
        quadrature=np.max(np.abs(fine[ij]-_all_masks(n,xi[ij],32)))
        assert quadrature<1e-10
        # Direct composite quadrature catches moment and modulation-sign errors.
        if n==16:
            s,_,_=signs(n)
            x=(b+h*(np.arange(m)[:,None]+t[None,:])).ravel()
            q=(amp*h*s[:,None]*v[None,:]).ravel()
            masks=np.c_[np.ones(len(x)),1+x*x,1+.25*np.sin(8*np.pi*x)]
            direct=np.exp(1j*xi[ij,None]*x[None,:])@(q[:,None]*masks)
            assert np.max(np.abs(fine[ij]-direct))<1e-12
        peaks=np.abs(coarse).max(axis=0); fine_peaks=np.abs(fine).max(axis=0)
        assert np.all(fine_peaks+1e-13>=peaks)
        rows.append((m,2*amp*L*gamma,2*r+1,*peaks,max(fine_peaks-peaks),quadrature))
    return rows

def main():
    ntest=verify_algebra()
    rows=verify_noisy_histograms()
    traces=spectral_grid()
    folder=Path(__file__).parent
    with (folder/'Histogram-Checks.csv').open('w',newline='') as f:
        out=csv.writer(f);out.writerow(['cells','intensity_noise','largest_observed_tv','proved_bound']);out.writerows(rows)
    with (folder/'Sampled-Trace-Illustration.csv').open('w',newline='') as f:
        out=csv.writer(f);out.writerow(['cells','tv_separation','grid_points','peak_w1','peak_w2','peak_w3','max_increase_with_half_spacing','max_quadrature_difference']);out.writerows(traces)
    print(f'{ntest} exact Walsh orthogonality and balanced sign checks.')
    print('Exact sharp metric constant examples: lower 3/2 attained; upper 2 approached.')
    print(f'{len(rows)*25} seeded noisy histograms passed the proved bound, with exact-data smoke checks.')
    print('Finite frequency illustration (not a numerical proof of the sup norm):')
    for line in traces: print(line)
if __name__=='__main__':main()

