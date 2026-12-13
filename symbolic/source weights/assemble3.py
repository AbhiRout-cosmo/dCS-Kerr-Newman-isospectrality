# End-to-end rebuild of D_{l->l'} from the C-tensor and the App. C weights. Usage: python assemble3.py 3 2 (needs Clow_3.pkl, Npoly.pkl).
import sympy as sp, pickle, sys
t,r,th,ph=sp.symbols('t r theta phi'); M,w=sp.symbols('M omega'); I=sp.I
lsrc=int(sys.argv[1]); LP=int(sys.argv[2]); R=sp.Function('R')(r); f=1-2*M/r
out=pickle.load(open(f'Clow_{lsrc}.pkl','rb'))
lp=LP; n=sp.Rational((lp-1)*(lp+2),2); x=sp.cos(th)
P2=sp.legendre(lp,x); dP2=sp.diff(P2,th); T2=sp.Rational(lp*(lp+1),2)*P2+sp.cos(th)/sp.sin(th)*dP2
def basis_set(kind):
    Ls=[lsrc-1,lsrc+1] if lsrc>1 else [0,2]
    Ls=[L for L in Ls if not (kind!='s' and L==0)]
    out=[]
    for L in Ls:
        PL=sp.legendre(L,sp.cos(th)); d=sp.diff(PL,th)
        out.append((L, PL if kind=='s' else (d if kind=='v' else sp.Rational(L*(L+1),2)*PL+sp.cos(th)/sp.sin(th)*d)))
    return out
pts=[sp.pi/3,sp.pi/4,sp.pi/6,sp.pi/5]
def proj(e,kind):
    bs=basis_set(kind); cs=sp.symbols('k0:%d'%len(bs))
    eqs=[sp.Eq(e.subs(th,p), sum(c*b.subs(th,p) for c,(L,b) in zip(cs,bs))) for p in pts[:len(bs)]]
    sol=sp.solve(eqs,cs,dict=True)[0]
    chk=sp.simplify(e.subs(th,pts[-1])-sum(sol[c]*b.subs(th,pts[-1]) for c,(L,b) in zip(cs,bs)))
    assert chk==0, ('projection remainder',kind,chk)
    return sp.simplify([sol[c] for c,(L,b) in zip(cs,bs) if L==lp][0])
Rpp=sp.solve(sp.diff(r**2*f*sp.diff(R,r),r)/r**2+(w**2/f-lsrc*(lsrc+1)/r**2)*R, sp.diff(R,r,2))[0]
R0,R1=sp.symbols('R0 R1')
def red(e):
    e=sp.expand(e)
    for _ in range(3):
        e=e.subs(sp.Derivative(R,(r,3)),sp.diff(Rpp,r)).subs(sp.Derivative(R,(r,2)),Rpp)
    e=e.subs(sp.Derivative(R,(r,2)),Rpp)
    return sp.simplify(e.subs(sp.Derivative(R,r),R1).subs(R,R0))
W=dict(rr=(r-2*M)**2/(n*r+3*M), TF=(r-2*M)/r**2, rth=2*(r-2*M)**2/(r*(n*r+3*M)),
 dtth=-2*I*(r-2*M)**2/(w*r*(n*r+3*M)), ddtr=I*(r-2*M)**3/(w*(n+1)*(n*r+3*M)),
 tr=I*(r-2*M)*(12*M**3+2*M**2*n*r-30*M**2*r+2*M*n**2*r**2-4*M*n*r**2+3*M*w**2*r**4+12*M*r**2-2*n**2*r**3+n*w**2*r**5)/(w*r**2*(n+1)*(n*r+3*M)**2),
 dtr=-I*(r-2*M)**2*(18*M**2+5*M*n*r-15*M*r+n**2*r**2-3*n*r**2)/(w*r*(n+1)*(n*r+3*M)**2),
 tth=2*I*(r-2*M)*(6*M**2+M*n*r-3*M*r+n**2*r**2+n*r**2)/(w*r**2*(n*r+3*M)**2))
import pickle as pk
Ndn,Nup=pk.load(open('Npoly.pkl','rb')); lsy=sp.Symbol('l'); P_,Q_=sp.symbols('R0 R1')
l=lsrc
if lp==l-1: ref=-24*M*(r-2*M)*Ndn.subs(lsy,l)/(r**7*(l-1)*(2*l+1)*((l-2)*(l+1)*r+6*M)**2)
else:       ref=-24*M*(r-2*M)*Nup.subs(lsy,l)/(r**7*(l+2)*(2*l+1)*(l*(l+3)*r+6*M)**2)
ref=ref.subs({sp.Symbol('omega'):w}).subs({P_:R0,Q_:R1})
for full in (False,):
    C=out[full]
    tau={k:-2*v for k,v in C.items()}
    t_tr=proj(tau[(0,1)],'s'); t_rr=proj(tau[(1,1)],'s')
    t_tth=proj(tau[(0,2)],'v'); t_rth=proj(tau[(1,2)],'v')
    t_TF=proj(tau[(2,2)]-tau[(3,3)]/sp.sin(th)**2,'t')
    S=(W['rr']*t_rr+W['TF']*t_TF+W['rth']*t_rth+W['tth']*t_tth+W['dtth']*sp.diff(t_tth,r)
       +W['tr']*t_tr+W['dtr']*sp.diff(t_tr,r)+W['ddtr']*sp.diff(t_tr,r,2))
    S=red(S)
    diff=sp.simplify(S-ref); summ=sp.simplify(S+ref)
    print('l=%d -> lp=%d:  S-ref = %s ;  S+ref = %s'%(lsrc,lp,diff,summ),flush=True)
    if diff!=0 and summ!=0:
        for rv in [3,5,9]:
            print('   ratio S/ref at r=%d, R0=1,R1=0: %s ; R0=0,R1=1: %s'%(rv, sp.N((S/ref).subs({r:rv,M:1,w:sp.Rational(37,100),R0:1,R1:0})), sp.N((S/ref).subs({r:rv,M:1,w:sp.Rational(37,100),R0:0,R1:1}))))
