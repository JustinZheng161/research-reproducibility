"""Compute sampled midpoint errors using analytic cell transforms."""
import csv
from decimal import Decimal, ROUND_CEILING
import numpy as np

L, b, step = 0.75, 0.125, 0.25

def expint(xi, lo, hi):
    width = hi-lo
    return width*np.exp(1j*xi*(lo+hi)/2)*np.sinc(xi*width/(2*np.pi))

rows = []
for n in (6, 8, 24, 32, 96, 128, 384, 512):
    h = L/n
    t = h**0.5/4
    w = 2*np.pi/h
    r = int(np.floor(w/step))
    xi = np.arange(r+1)*step
    g = np.zeros(xi.size, dtype=complex)
    gp = np.zeros_like(g)
    for j in range(n):
        lo = b+j*h
        hi = lo+h
        def sint(upper):
            return (np.exp(-1j*w*lo)*expint(xi+w,lo,upper)
                 -np.exp(1j*w*lo)*expint(xi-w,lo,upper))/(2j)
        g += t*sint(hi)
        if lo < .25:
            gp += t*sint(min(hi,.25))
    f = expint(xi, 0, 1)
    f2 = f+expint(xi,0,.25)
    identity = np.abs(2*np.real(np.conj(f)*g))
    err = np.abs(2*np.real(np.conj(f2)*(g+gp)))
    k = int(np.argmax(err))
    bound = 32*t*h
    # Upward rounding from high-precision exact h (L=3/4).
    h_dec = Decimal(3)/(4*Decimal(n))
    bound_print = (8*h_dec*h_dec.sqrt()).quantize(Decimal("0.0000001"),rounding=ROUND_CEILING)
    assert identity.max() < 1e-12
    assert max(err) <= bound+1e-12
    assert (err[0]<1e-12 and xi[k]>0) if n%6==0 else (k==0 and err[0]>0)
    rows.append((n,2*r+1,4*t*L/np.pi,identity.max(),err[0],err[k],xi[k],bound,float(bound_print)))
with open("Resolution-Table.csv","w",newline="") as f:
    wr=csv.writer(f)
    wr.writerow(("cells","grid_points","tv_pair","midpoint_identity","step_dc","step_max","step_peak_abs_freq","global_bound","global_bound_rounded_up"))
    wr.writerows(rows)
with open("Resolution-Table.tex","w") as f:
    f.write(r"""\begin{table}[htbp]
\caption{Midpoint error for the step mask on the nonnegative half of
a symmetric frequency grid. Zero entries in the DC column denote
analytic cancellation. The full-family bound is rounded up.}\label{tab:resolution}
\small\centering
\begin{tabular}{@{}cccccc@{}}
\toprule
Cells & Grid size & At zero & Sampled peak & Peak \( |\xi| \) & Full-family bound\\
\midrule
""")
    for n,k,tv,identity,dc,peak,fr,bound,bp in rows:
        f.write(f"{n} & {k} & {0 if dc<1e-12 else dc:.4g} & {peak:.4g} & {fr:g} & {bp:.7f}"+r" \\"+"\n")
    f.write(r"""\bottomrule
\end{tabular}
\end{table}
""")
print("Eight analytic-integral grid cases passed; four have nonzero-frequency peaks and zero DC.")
