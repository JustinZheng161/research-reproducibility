"""Check Table 3 using quadrature of the physical-coordinate integrand."""
import csv
from pathlib import Path
from math import pi

import numpy as np

root = Path(__file__).resolve().parent
nodes, weights = np.polynomial.legendre.leggauss(48)

def quad(f, p, q):
    x = p[..., None] + (q-p)[..., None]*(nodes+1)/2
    return np.sum(f(x) * weights * (q-p)[..., None]/2, axis=-1)

diffs = []
with (root/'Resolution-Table.csv').open(newline='') as f:
    for row in csv.DictReader(f):
        n = int(row['cells'])
        h = .75/n
        t = h**.5/4
        lo = .125 + np.arange(n)*h
        hi = lo + h
        for field, xi in (('step_dc',0.), ('step_max', float(row['step_peak_abs_freq']))):
            def carrier(x):
                return np.exp(1j*xi*x)

            def int_f(p,q):
                steps = max(1,int(np.ceil(4*abs(xi)*(q-p)/(2*pi))))
                ls = np.linspace(p,q,steps+1)
                return quad(carrier,ls[:-1],ls[1:]).sum()

            def int_g(a,b):
                return quad(
                    lambda x: carrier(x)*np.sin(2*pi*(x-a[...,None])/h),
                    a,b
                ).sum()

            f0 = int_f(0.,1.) + int_f(0.,.25)
            jl = lo < .25-1e-15
            g0 = t*(int_g(lo,hi)+int_g(lo[jl],np.minimum(.25,hi[jl])))
            computed = abs(2*np.real(np.conj(f0)*g0))
            old = float(row[field])
            diffs.append(abs(computed-old))
            assert abs(computed-old) < 1e-12
            print(f'n={n:3d} {field:8s} xi={xi:5.2f} reference={old:.12g} independently={computed:.12g}')
print(f'16 physical-coordinate quadrature checks: max absolute difference {max(diffs):.4g}')
