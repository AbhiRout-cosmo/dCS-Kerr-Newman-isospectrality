# Linearised Einstein tensor in RW gauge -> dG.pkl (input to test2.py).
import sympy as sp, pickle
t,r,th,ph=sp.symbols('t r theta phi'); M,w,eps=sp.symbols('M omega epsilon')
X=[t,r,th,ph]; f=1-2*M/r
H0,H1,H2,K=[sp.Function(n)(r) for n in ('H0','H1','H2','K')]
P=(3*sp.cos(th)**2-1)/2; E=sp.exp(-sp.I*w*t)
g0=sp.diag(-f,1/f,r**2,r**2*sp.sin(th)**2)
h=sp.zeros(4); h[0,0]=f*H0*P*E; h[0,1]=h[1,0]=H1*P*E; h[1,1]=H2/f*P*E; h[2,2]=r**2*K*P*E; h[3,3]=r**2*sp.sin(th)**2*K*P*E
g=g0+eps*h
gi0=g0.inv(); gi=gi0-eps*gi0*h*gi0   # first order inverse
def lin(e): return sp.diff(e,eps).subs(eps,0)
# Christoffel to first order: Gamma = Gamma0 + eps*dGamma
Gam=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
Gam0=[[[sp.simplify(Gam[a][b][c].subs(eps,0)) for c in range(4)] for b in range(4)] for a in range(4)]
dGam=[[[sp.expand(lin(Gam[a][b][c])) for c in range(4)] for b in range(4)] for a in range(4)]
# delta Ricci: dR_bc = nabla_a dGam^a_bc - nabla_c dGam^a_ba  (Palatini)
def nabla(a,b,c,dG):  # covariant derivative index a of tensor dG^x_{yz} -> component (x=a contracted later)
    pass
dR=sp.zeros(4)
for b in range(4):
  for c in range(4):
    s=0
    for a in range(4):
      s+=sp.diff(dGam[a][b][c],X[a])-sp.diff(dGam[a][b][a],X[c])
      for d in range(4):
        s+=Gam0[a][a][d]*dGam[d][b][c]-Gam0[d][a][b]*dGam[a][d][c]-Gam0[d][a][c]*dGam[a][b][d]
        s-=(Gam0[a][c][d]*dGam[d][b][a]-Gam0[d][c][b]*dGam[a][d][a]-Gam0[d][c][a]*dGam[a][b][d])
    dR[b,c]=s
# delta G_bc = dR_bc - 1/2 h_bc R0 - 1/2 g0_bc dR ; R0=0
dRs=sum(gi0[a,b]*dR[a,b] for a in range(4) for b in range(4))
dG=sp.zeros(4)
for b in range(4):
  for c in range(4):
    dG[b,c]=sp.expand(sp.powsimp(sp.expand((dR[b,c]-g0[b,c]*dRs/2)/E)))
pickle.dump(dG,open('dG.pkl','wb'))
print("done")
