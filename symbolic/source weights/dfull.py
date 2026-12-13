# independent end-to-end recomputation of D_{3->2} and D_{1->2} from the C-tensor on slow Kerr
import sympy as sp, itertools, pickle, sys
t,r,th,ph=sp.symbols('t r theta phi'); M,w,a=sp.symbols('M omega a'); X=[t,r,th,ph]
lsrc=int(sys.argv[1]); R=sp.Function('R')(r); f=1-2*M/r
g=sp.zeros(4); g[0,0]=-f; g[1,1]=1/f; g[2,2]=r**2; g[3,3]=r**2*sp.sin(th)**2
g[0,3]=g[3,0]=-2*M*a*sp.sin(th)**2/r
def tr1(e): e=sp.expand(e); return e.subs(a,0)+a*sp.diff(e,a).subs(a,0)
g0=g.subs(a,0); gi0=g0.inv(); h=(g-g0)/a; gi=(gi0-a*gi0*h*gi0)
Gam=[[[tr1(sum(gi[i,d]*(sp.diff(g[d,j],X[k])+sp.diff(g[d,k],X[j])-sp.diff(g[j,k],X[d])) for d in range(4))/2) for k in range(4)] for j in range(4)] for i in range(4)]
Rm={}
for i,j,k,l in itertools.product(range(4),repeat=4):
    if k<l:
        e=sp.diff(Gam[i][j][l],X[k])-sp.diff(Gam[i][j][k],X[l])+sum(Gam[i][k][m]*Gam[m][j][l]-Gam[i][l][m]*Gam[m][j][k] for m in range(4))
        Rm[(i,j,k,l)]=tr1(e); Rm[(i,j,l,k)]=-Rm[(i,j,k,l)]
    elif k==l: Rm[(i,j,k,l)]=0
Rud={(i,j,k,l):tr1(sum(gi[j,m]*Rm[(i,m,k,l)] for m in range(4))) for i,j,k,l in itertools.product(range(4),repeat=4)}
sq=sp.sqrt(r**4*sp.sin(th)**2)   # sqrt(-g), no O(a) term
sq=r**2*sp.sin(th)
def eps(i,j,k,l): return sp.LeviCivita(i,j,k,l)*(-1)/sq
P=sp.legendre(lsrc,sp.cos(th)); thv=R*P*sp.exp(-sp.I*w*t)
v=[sp.diff(thv,x) for x in X]
vcd=[[tr1(sp.diff(v[d],X[c])-sum(Gam[m][c][d]*v[m] for m in range(4))) for d in range(4)] for c in range(4)]
def dualR(d,A,b,c): return sum(eps(b,c,e,f_)*Rud[(d,A,e,f_)] for e in range(4) for f_ in range(4) if len({b,c,e,f_})==4)/2
Cu={}
for mu in range(4):
  for nu in range(mu,4):
    s=0
    for c in range(4):
      for d in range(4):
        s+=vcd[c][d]*(dualR(d,mu,nu,c)+dualR(d,nu,mu,c))/2
    Cu[(mu,nu)]=Cu[(nu,mu)]=tr1(s)
print('C^ done',flush=True)
def low(A,B,full=True):
    gg=g if full else g0
    return tr1(sum(gg[A,m]*gg[B,n]*Cu[(m,n)] for m in range(4) for n in range(4)))
out={}
for full in (True,False):
    Cl={k:sp.diff(low(*k,full=full),a).subs(a,0)/sp.exp(-sp.I*w*t) for k in [(0,1),(1,1),(0,2),(1,2),(2,2),(3,3)]}
    out[full]=Cl
pickle.dump(out,open(f'Clow_{lsrc}.pkl','wb')); print('saved',flush=True)
