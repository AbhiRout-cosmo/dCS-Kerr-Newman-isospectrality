# Charged backbone: complex-scaling vs continued-fraction charge ratios (Table XII). Writes b5.json.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np, json
from cs_rn import *
f=lambda z:"%.6f%+.6fi"%(z.real,z.imag)
LV={0:(0.747343368836-0.177924631378j,-8.295144780085e-01-4.339408807137e-01j,4.761590493623e-01+1.949203115204e-01j),
    0.0998749218:(0.747863433602-0.177980924540j,-8.450564134398e-01-4.422393426568e-01j,4.916270446317e-01+2.011967423767e-01j),
    0.1989974874:(0.749466608629-0.178147336162j,-8.935987460229e-01-4.682273892010e-01j,5.411340330395e-01+2.213939107481e-01j)}
R3=168/(320*np.pi); R1=72/(320*np.pi)
res={}
for (rp,rm),q in [((1,0),0),((399/400,1/400),0.0998749218),((99/100,1/100),0.1989974874)]:
    bg=RN(rp,rm); w0,c3L,c1L=LV[q]; tL=R3*c3L+R1*c1L
    for N in (1520,3040):
        g=Grid(bg,0.5,36,N); o=cores(g,w0)
        rel=lambda a,b:abs(a-b)/abs(b)
        print(f"q={q:.4f} N={N}: om={f(o['om'])} ({rel(o['om'],w0):.1e}) C3={f(o[3])} ({rel(o[3],c3L):.1e}) C1={f(o[1])} ({rel(o[1],c1L):.1e}) tot={f(o['tot'])} ({rel(o['tot'],tL):.1e}) defect3={o['def3']:.1e}",flush=True)
        res[f"{q}_{N}"]=dict(q=q,N=N,om=[o['om'].real,o['om'].imag],C3=[o[3].real,o[3].imag],C1=[o[1].real,o[1].imag],tot=[o['tot'].real,o['tot'].imag])
json.dump(res,open('b5.json','w'),indent=1)
# ratios
for N in (1520,3040):
    t0=complex(*res[f"0_{N}"]['tot'])
    for q in (0.0998749218,0.1989974874):
        tq=complex(*res[f"{q}_{N}"]['tot']); RL=(R3*LV[q][1]+R1*LV[q][2])/(R3*LV[0][1]+R1*LV[0][2])
        print(f"N={N} q={q:.4f}: R_cs={f(tq/t0)}  R_Leaver={f(RL)}  diff={abs(tq/t0-RL):.1e}  (R-1)_cs/(R-1)_L={(tq/t0-1)/(RL-1):.6f}")
