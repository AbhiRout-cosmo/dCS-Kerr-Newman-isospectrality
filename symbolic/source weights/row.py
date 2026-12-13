# Cross terms X1, X2 and the row-operation variant of the mixing coefficient (App. B7).
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../..', 'solvers'))
DATA=os.path.join(HERE, '../..', 'data')
import sympy as sp, pickle, sys, numpy as np
import cf_gen as cg
src=open('alt_run.py').read(); src=src[:src.index("out={}")]; exec(src)
r,M=sp.symbols('r M')
res=pickle.load(open('Sfull.pkl','rb'))
def S_of(eps):
    C={}
    for lT in (3,1):
        Se=res[lT][False]+eps*(res[lT][True]-res[lT][False])
        cg.build_ops=make(Se)
        w0,c=cg.run('1','0',0.37367169-0.08896231j,theta=0.5,S=60,Ng=30001,Wmode='analytic',lT=lT); C[lT]=c
    return 168/(320*np.pi)*C[3]+72/(320*np.pi)*C[1], C
S0,_=S_of(0); S1,_=S_of(1); Sm,_=S_of(-1)
X=(S1-Sm)/4; Y=(S1+Sm)/2-S0
print('S_contra',S0); print('S_cov(adj)',S1); print('X (cross)',X,' Y',Y)
print('S_row = S+X =',S0+X,' ratio',(S0+X)/S0, abs((S0+X)/S0))
