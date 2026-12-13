# exact symbolic-in-L check of all eight weights at a rational test point
import sympy as sp, pickle
t,r,th,ph=sp.symbols('t r theta phi'); M,w,L=sp.symbols('M omega L'); y,yp=sp.symbols('y yp')
G=pickle.load(open('GY.pkl','rb'))
fun={'H0':sp.Lambda(r,(1+3*r)/(r**2+3)+sp.Rational(4,5)*(2*r-1)/(r**3+2)),'H2':sp.Lambda(r,(1+3*r)/(r**2+3)),
     'H1':sp.Lambda(r,(r**2-2)/(r**4+1)),'K':sp.Lambda(r,(r+5)/(r**2+r+7))}
def sub(e):
    for n_,Lm in fun.items(): e=e.replace(sp.Function(n_),Lm)
    return e.doit()
th1=sp.pi/3; cot1=1/sp.sqrt(3)
def comp(e,yv,ypv): return sub(e.subs(th,th1).subs({y:yv,yp:ypv}).subs(t,0))
A={}
for k,nm in [((0,1),'tr'),((1,1),'rr'),((0,2),'tth'),((1,2),'rth')]:
    A[nm]=comp(G[k],1,0) if nm in ('tr','rr') else comp(G[k],0,1)
TFyp=comp(G[(2,2)]-G[(3,3)]/sp.sin(th)**2,0,1); XT=TFyp/cot1
n=(L-2)/2; f=1-2*M/r; I=sp.I
H2f=fun['H2'](r); Kf=fun['K'](r)
psi=r/(n+1)*(Kf+(r-2*M)/(n*r+3*M)*(H2f-r*sp.diff(Kf,r)))
VZ=f*(2*n**2*(n+1)*r**3+6*n**2*M*r**2+18*n*M**2*r+18*M**3)/(r**3*(n*r+3*M)**2)
LHS=f*sp.diff(f*sp.diff(psi,r),r)+(w**2-VZ)*psi
W=dict(rr=(r-2*M)**2/(n*r+3*M), TF=(r-2*M)/r**2, rth=2*(r-2*M)**2/(r*(n*r+3*M)),
 dtth=-2*I*(r-2*M)**2/(w*r*(n*r+3*M)), ddtr=I*(r-2*M)**3/(w*(n+1)*(n*r+3*M)),
 tr=I*(r-2*M)*(12*M**3+2*M**2*n*r-30*M**2*r+2*M*n**2*r**2-4*M*n*r**2+3*M*w**2*r**4+12*M*r**2-2*n**2*r**3+n*w**2*r**5)/(w*r**2*(n+1)*(n*r+3*M)**2),
 dtr=-I*(r-2*M)**2*(18*M**2+5*M*n*r-15*M*r+n**2*r**2-3*n*r**2)/(w*r*(n+1)*(n*r+3*M)**2),
 tth=2*I*(r-2*M)*(6*M**2+M*n*r-3*M*r+n**2*r**2+n*r**2)/(w*r**2*(n*r+3*M)**2))
S=(W['rr']*A['rr']+W['TF']*XT+W['rth']*A['rth']+W['tth']*A['tth']+W['dtth']*sp.diff(A['tth'],r)
   +W['tr']*A['tr']+W['dtr']*sp.diff(A['tr'],r)+W['ddtr']*sp.diff(A['tr'],r,2))
for rv in [sp.Rational(27,10),sp.Rational(53,10),sp.Rational(111,10)]:
    res=(LHS-S).subs({M:1,w:sp.Rational(37,100)-sp.I*sp.Rational(9,100),r:rv})
    res=sp.simplify(sp.nsimplify(sp.together(res)))
    print('r=',rv,' residual (exact, symbolic in L):',res,flush=True)
