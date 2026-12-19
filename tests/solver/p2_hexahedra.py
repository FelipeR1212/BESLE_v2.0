"""Independent fixed-face P2 reference. Optional offline check with SciPy >=1.13.

Use OPENBLAS_NUM_THREADS=1. Trilinear conforming H8 elements, exact integration,
uniform unit mesh scaling, E=p=1. Multiply by pL/E=5 micrometres for the 10 mm
cube loaded by 100 MPa with E=200 GPa, nu=0.30. No BESLE data is read.
"""
import itertools
import json
import numpy as np
import scipy
from scipy import sparse as sp
from scipy.sparse.linalg import cg

def solve(n, fixed):
    h=1./n
    nu=.30
    mu=1/(2*(1+nu))
    la=2*mu*nu/(1-2*nu)
    o=np.ones(n)
    # Exact P1 mass, stiffness and derivative-value matrices.
    d=np.r_[1,2*o[:-1],1]
    M=h/6*sp.diags([o,2*d,o],[-1,0,1])
    K=sp.diags([-o,d,-o],[-1,0,1])/h
    D=.5*sp.diags([o,np.r_[-1,np.zeros(n-1),1],-o],[-1,0,1])
    # G[i,j] integrates d_i N_a d_j N_b, using C-order indices.
    def G(i,j):
        a=[K if k==i==j else D if k==i else D.T if k==j else M for k in range(3)]
        return sp.kron(a[0],sp.kron(a[1],a[2],format='csr'),format='csr')
    g={(i,j): G(i,j) for i,j in itertools.product(range(3), repeat=2)}
    lap=sum(g[i,i] for i in range(3))
    # Isotropic weak form for each component pair.
    A=sp.bmat([[la*g[i,j]+mu*g[j,i]+(mu*lap if i==j else 0)
                for j in range(3)] for i in range(3)],format="csr")
    xyz=np.indices((n+1,)*3).reshape(3,-1)
    weights=h*d/2
    f=np.zeros(xyz.shape)
    f[0,xyz[0]==n]=np.outer(weights,weights).ravel()
    assert abs(f.sum()-1)<1e-12
    # The uniaxial control constrains one normal plane per axis.
    mask=np.tile(xyz[0]>0,(3,1)) if fixed else xyz>0
    b=f[mask]
    a=A[mask.ravel()][:,mask.ravel()]
    u=np.zeros_like(f)
    pre=sp.diags(1/a.diagonal())
    v,info=cg(a,b,M=pre,rtol=1e-11,atol=0,maxiter=4000)
    assert info==0
    residual=np.linalg.norm(a@v-b)/np.linalg.norm(b)
    assert residual<5e-10
    u[mask]=v
    mean=float((f*u).sum()*5)
    if not fixed:
        analytic=xyz*h*np.array([1,-nu,-nu])[:,None]
        assert np.max(abs(u-analytic))<1e-9 and abs(mean-5)<1e-9
    return dict(n=n,elements=n**3,unknowns=int(len(b)),relative_residual=float(residual),
                area_mean_ux_um=mean)

if __name__=="__main__":
    control=solve(8,False)
    runs=[solve(n,True) for n in (4,8,12,16,24,32,40,48)]
    assert all(i['area_mean_ux_um']<j['area_mean_ux_um'] for i,j in zip(runs,runs[1:]))
    print(json.dumps(dict(numpy=np.__version__,scipy=scipy.__version__,control=control,clamped=runs),indent=2))
