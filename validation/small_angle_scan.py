# Complex-scaling cores at small scaling angles and longer domains (App. F3).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import numpy as np
from cs import *
f=lambda z:"%.6f%+.6fi"%(z.real,z.imag)
LV={3:-0.8295144780-0.4339408807j,1:0.4761590494+0.1949203115j}
for th,S,N in [(0.40,36,1520),(0.40,48,2026),(0.40,60,2533),(0.40,80,3377),(0.35,36,1520),(0.35,60,2533),(0.35,80,3377),(0.44,36,1520),(0.44,60,2533)]:
    G=Grid(th,S,N); o,H=cores(G)
    print(f"th={th} S={S} N={N} h={G.h:.4f}: C3={f(o[3])} ({abs(o[3]-LV[3])/abs(LV[3]):.1e}) C1={f(o[1])} ({abs(o[1]-LV[1])/abs(LV[1]):.1e}) tot={f(o['tot'])} | |H(ends)|/max={abs(H[[0,-1]]).max()/abs(H).max():.1e}",flush=True)
