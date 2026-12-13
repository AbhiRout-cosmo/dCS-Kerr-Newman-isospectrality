# Authoritative weak-charge fit: reads charge_sweep_q.csv, fits R-1 = g2 q^2 + g4 q^4 (intercept fixed)
import os, sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'solvers'))
DATA=os.path.join(HERE, '..', 'data')
import csv, numpy as np, sys
rows=list(csv.reader(open(sys.argv[1] if len(sys.argv)>1 else os.path.join(DATA,'charge','charge_sweep_q.csv'))))[1:]
q=np.array([float(r[3]) for r in rows]); dw=np.array([float(r[10])+1j*float(r[11]) for r in rows])
R=dw/dw[0]; m=(q>0)&(q<0.21)
def fit(qq,RR,k=2):
    A=np.vstack([qq**(2*j+2) for j in range(k)]).T; c=np.linalg.lstsq(A,RR-1,rcond=None)[0]; return c,A@c-(RR-1)
print("FULL PRECISION")
c,res=fit(q[m],R[m]); cm,resm=fit(q[m],np.abs(R[m]))
for qi,Ri,ri in zip(q[m],R[m],res): print(f"  q={qi:.7f}  R={Ri.real:.7f}{Ri.imag:+.7f}i  model-data={ri.real:+.2e}{ri.imag:+.2e}i |{abs(ri):.2e}|")
print("  gamma2=%.5f%+.5fi gamma4=%.4f%+.4fi max|res|=%.2e"%(c[0].real,c[0].imag,c[1].real,c[1].imag,np.max(abs(res))))
print("  c2mag=%.5f c4mag=%.4f max|res|=%.2e"%(cm[0].real,cm[1].real,np.max(abs(resm))))
# as printed (q 7 dp, R 7 dp)
qp=np.round(q[m],7); Rp=np.round(R[m].real,7)+1j*np.round(R[m].imag,7)
c2,res2=fit(qp,Rp); print("PRINTED 7dp: gamma2=%.5f%+.5fi gamma4=%.4f%+.4fi max|res|=%.2e"%(c2[0].real,c2[0].imag,c2[1].real,c2[1].imag,np.max(abs(res2))))
qp=np.round(q[m],7); Rp=np.round(R[m].real,6)+1j*np.round(R[m].imag,6)
c3,res3=fit(qp,Rp); print("q 7dp, R 6dp: gamma2=%.5f%+.5fi gamma4=%.4f%+.4fi max|res|=%.2e"%(c3[0].real,c3[0].imag,c3[1].real,c3[1].imag,np.max(abs(res3))))
print("STABILITY")
for lo,hi,k in [(0,0.21,2),(0.03,0.21,2),(0,0.16,2),(0,0.21,3),(0,0.45,3)]:
    mm=(q>lo)&(q<hi)&(q>0); cc,rr=fit(q[mm],R[mm],k); print(f"  q in ({lo},{hi}) terms={k} n={mm.sum()}: gamma2={cc[0]:.5f} max|res|={np.max(abs(rr)):.1e}")
for qi,Ri in zip(q[q>0.3],R[q>0.3]): print(f"  finite q={qi:.4f}: R={Ri:.6f} |R|={abs(Ri):.4f}")
