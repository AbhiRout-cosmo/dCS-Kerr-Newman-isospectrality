# Two-channel charge sweep (Sec. VII C, App. E): regenerates data/charge/charge_sweep_q.csv
# on the Reissner-Nordstrom backbone. Abscissa q = Q/M; numerics in 2M=1 with r_+ + r_- = 1,
# Q_num = sqrt(r_+ r_-) = q/2. Output written to ./charge_sweep_q.csv (compare with data/).
# The archived file was produced with the same operators and the exact-asymptotic-series
# superpotential start; this script uses the closed-form W (Wmode='analytic'); the two agree
# to <2e-7 in every entry.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
import numpy as np, sympy as sp, time
from cf_gen import run
N3, N1 = 168/(320*np.pi), 72/(320*np.pi)
grid = [((1,1),(0,1),0.37367169-0.08896231j), ((6399,6400),(1,6400),0.373672-0.088963j),
        ((1599,1600),(1,1600),0.373739-0.088969j), ((399,400),(1,400),0.373939-0.088990j),
        ((497,500),(3,500),0.374311-0.089029j), ((99,100),(1,100),0.374733-0.089074j),
        ((95,100),(5,100),0.379471-0.089473j), ((9,10),(1,10),0.386218-0.089814j)]
out = open('charge_sweep_q.csv','w')
out.write('rp,rm,Q_num(2M=1),q=Q/M,ReMw0,ImMw0,ReC3,ImC3,ReC1,ImC1,Re_dw,Im_dw\n')
for (ap,aq),(bp,bq),seed in grid:
    t=time.time(); rp=sp.Rational(ap,aq); rm=sp.Rational(bp,bq)
    Qn=float(sp.sqrt(rp*rm)); q=2*Qn
    w0,c3=run(rp,rm,seed,Wmode='analytic',lT=3)
    _, c1=run(rp,rm,seed,Wmode='analytic',lT=1)
    dw=N3*c3+N1*c1
    out.write(f'{rp},{rm},{Qn:.10f},{q:.10f},{w0.real:.12f},{w0.imag:.12f},{c3.real:.12e},{c3.imag:.12e},'
              f'{c1.real:.12e},{c1.imag:.12e},{dw.real:.12e},{dw.imag:.12e}\n'); out.flush()
    print(f'q={q:.5f}  w0={w0:.8f}  dw={dw:.8f}  ({time.time()-t:.0f}s)', flush=True)
