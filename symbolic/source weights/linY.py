# Linearised Einstein tensor in RW gauge with generic Y(theta), Legendre-reduced -> GY.pkl (App. C).
import sympy as sp, pickle
t,r,th,ph=sp.symbols('t r theta phi'); M,w,L=sp.symbols('M omega L')
X=[t,r,th,ph]; f=1-2*M/r
H0,H1,H2,K=[sp.Function(n)(r) for n in ('H0','H1','H2','K')]
Y=sp.Function('Y')(th); E=sp.exp(-sp.I*w*t)
g0=sp.diag(-f,1/f,r**2,r**2*sp.sin(th)**2); gi0=g0.inv()
h=sp.zeros(4); h[0,0]=f*H0*Y*E; h[0,1]=h[1,0]=H1*Y*E; h[1,1]=H2/f*Y*E; h[2,2]=r**2*K*Y*E; h[3,3]=r**2*sp.sin(th)**2*K*Y*E
gi1=-gi0*h*gi0
G0=[[[sp.simplify(sum(gi0[i,d]*(sp.diff(g0[d,j],X[k])+sp.diff(g0[d,k],X[j])-sp.diff(g0[j,k],X[d])) for d in range(4))/2) for k in range(4)] for j in range(4)] for i in range(4)]
dGm=[[[sp.expand(sum(gi0[i,d]*(sp.diff(h[d,j],X[k])+sp.diff(h[d,k],X[j])-sp.diff(h[j,k],X[d]))+gi1[i,d]*(sp.diff(g0[d,j],X[k])+sp.diff(g0[d,k],X[j])-sp.diff(g0[j,k],X[d])) for d in range(4))/2) for k in range(4)] for j in range(4)] for i in range(4)]
def dRic(b,c):
    s=0
    for a in range(4):
        s+=sp.diff(dGm[a][b][c],X[a])-sp.diff(dGm[a][b][a],X[c])
        for d in range(4):
            s+=G0[a][a][d]*dGm[d][b][c]-G0[d][a][b]*dGm[a][d][c]-G0[d][a][c]*dGm[a][b][d]
            s-=(G0[a][c][d]*dGm[d][b][a]-G0[d][c][b]*dGm[a][d][a]-G0[d][c][a]*dGm[a][b][d])
    return s
dR={}
for (b,c) in [(0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(3,3)]: dR[(b,c)]=dRic(b,c)
Rs=sum(gi0[a,a]*dR[(a,a)] for a in range(4))   # g0 diagonal; off-diag dR terms contracted with zero
y,yp=sp.symbols('y yp')
def red(e):
    e=sp.expand(e/E)
    d3=sp.Derivative(Y,(th,3)); d2=sp.Derivative(Y,(th,2)); d1=sp.Derivative(Y,th)
    Ypp=-sp.cos(th)/sp.sin(th)*d1-L*Y
    Yppp=sp.diff(Ypp,th).subs(d2,Ypp)
    e=e.subs(d3,Yppp).subs(d2,Ypp)
    e=sp.expand(e.subs(d1,yp).subs(Y,y))
    return e
G={}
for k in [(0,0),(0,1),(1,1),(0,2),(1,2)]:
    G[k]=red(dR[k]-g0[k]*Rs/2)
G[(2,2)]=red(dR[(2,2)]-g0[2,2]*Rs/2); G[(3,3)]=red(dR[(3,3)]-g0[3,3]*Rs/2)
pickle.dump(G,open('GY.pkl','wb')); print('ok')
