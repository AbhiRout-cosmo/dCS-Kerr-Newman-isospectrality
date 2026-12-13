# App. B7: the O(a) map k_{mu nu} between lowering the static-metric perturbation with the
# full slow-rotation metric and with the static one. Prints True for every component.
import sympy as sp
r,th,M,a=sp.symbols('r theta M a',positive=True); f=1-2*M/r
g0=sp.diag(-f,1/f,r**2,r**2*sp.sin(th)**2); gam=sp.zeros(4); gam[0,3]=gam[3,0]=-2*M*sp.sin(th)**2/r
H=sp.Matrix(4,4,lambda i,j: sp.Symbol('h%d%d'%(min(i,j),max(i,j))))  # hat h (lower, static)
hup=g0.inv()*H*g0.inv(); g=g0+a*gam
hlow=(g*hup*g).applyfunc(sp.expand)
k=sp.simplify((hlow.diff(a)).subs(a,0))
w=2*M/r**3; s=2*M*sp.sin(th)**2/(r*f)
exp={(0,0):-2*w*H[0,3],(0,1):-w*H[1,3],(0,2):-w*H[2,3],(3,3):2*s*H[0,3],(0,3):s*H[0,0]-w*H[3,3],(1,3):s*H[0,1],(2,3):s*H[0,2]}
for i in range(4):
  for j in range(i,4):
    e=exp.get((i,j),0); print((i,j), sp.simplify(k[i,j]-e)==0)
