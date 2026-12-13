# Headline result (Sec. VII B, Eq. absshift): polar l'=2 mixing shift at Q=0.
# Units of the solver: 2M=1 (M*omega = omega/2). Prints the two overlap cores C3, C1,
# the dimensionless coefficient S = N3*C3 + N1*C1, the physical coefficient A = 4 pi^3 S
# (M dw+_mix = A chi^2 zeta, kappa = 8 pi), and the ratio to the axial shift M dw- = 8 pi c-_02 zeta.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
import numpy as np
from cf_gen import run
N3, N1 = 168/(320*np.pi), 72/(320*np.pi)          # normalisation ratios, Eq. (normratio)
seed = 0.37367169-0.08896231j                      # M*omega of the Schwarzschild l=2 fundamental
w0, C3 = run(1, 0, seed, Wmode='analytic', lT=3)
_,  C1 = run(1, 0, seed, Wmode='analytic', lT=1)
S = N3*C3 + N1*C1; A = 4*np.pi**3*S
c02 = -0.7733-0.3946j                              # axial coefficient c-_02 (Sec. VII D); M dw- = 8 pi c-_02 zeta
print(f"omega0 (2M=1)     = {w0:.12f}   (M omega0 = {w0/2:.10f})")
print(f"C3                = {C3:.10f}")
print(f"C1                = {C1:.10f}")
print(f"S                 = {S:.6f}")
print(f"A = 4 pi^3 S      = {A:.4f}")
print(f"M dw-  = 8 pi c-_02 = {8*np.pi*c02:.3f}  (axial, per zeta)")
print(f"|dw+_mix/dw-|      = {abs(A)/abs(8*np.pi*c02):.3f} chi^2")
