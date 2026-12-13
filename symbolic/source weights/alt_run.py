# Overlaps for the contravariant (diag) and covariant (full) variables; prints ratio 2.14+0.18i. App. B7.
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../..', 'solvers'))
DATA=os.path.join(HERE, '../..', 'data')
import sympy as sp, pickle, sys, numpy as np
import cf_gen as cg
r,M,w=sp.symbols('r M omega'); R0,R1=sp.symbols('R0 R1')
res=pickle.load(open('Sfull.pkl','rb'))
def make(S):
    S=-S.subs(M,sp.Rational(1,2))
    S=sp.cancel(sp.together(S)); num,den=sp.fraction(S); num=sp.expand(num)
    pR=sp.factor(num.coeff(R0))/sp.factor(den); qR=sp.factor(num.coeff(R1))/sp.factor(den)
    print('den',sp.factor(den))
    def bo(rpn,rmn,lT=3):
        rs_,w_=cg.rs_,cg.w_
        p=pR.subs({r:rs_,w:w_}); q=qR.subs({r:rs_,w:w_}); f=(rs_-rpn)*(rs_-rmn)/rs_**2
        qc=q/rs_; pc=p/rs_-q/rs_**2; pcadj=pc-sp.diff(qc,rs_)+qc*sp.diff(f,rs_)/f
        L=lambda e: sp.lambdify((rs_,w_),e,'numpy'); return L(pc),L(qc),L(pcadj)
    return bo
out={}
for full in (False,True):
    C={}
    for lT in (3,1):
        cg.build_ops=make(res[lT][full])
        w0,c=cg.run('1','0',0.37367169-0.08896231j,theta=0.5,S=60,Ng=30001,Wmode='analytic',lT=lT); C[lT]=c
    Ssum=168/(320*np.pi)*C[3]+72/(320*np.pi)*C[1]
    out[full]=(C[3],C[1],Ssum); print('full' if full else 'diag',C[3],C[1],Ssum,flush=True)
print('ratio full/diag:',out[True][2]/out[False][2],' |ratio|=',abs(out[True][2]/out[False][2]))
