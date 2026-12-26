"""givens.q in NumPy, operation for operation: writes fills.csv and prints every number in the article."""
import numpy as np, csv
def big(a,b):
    t=b/a;u=np.sqrt(1+t*t);c=np.sign(a)/u;return c,c*t,u*abs(a)
def cs(a,b):
    if b==0: return (-1.,0.,-a) if a<0 else (1.,0.,a)
    if abs(a)<abs(b):
        x=big(b,a);return x[1],x[0],x[2]
    return big(a,b)
def rot(A,i,j,c,s):
    A=A.copy();x,y=A[i].copy(),A[j].copy();A[i]=c*x+s*y;A[j]=c*y-s*x;return A
def step(A,j,i):
    c,s,_=cs(A[j,j],A[i,j]);return rot(A,j,i,c,s)
def enc(c,s): return 1. if c==0 else .5*s*np.sign(c) if abs(s)<abs(c) else 2*np.sign(s)/c
def dec(p):
    if p==1: return 0.,1.
    if abs(p)<1: return np.sqrt(1-(2*p)**2),2*p
    return 2/p,np.sqrt(1-(2/p)**2)
def pack(A):
    A=A.copy();m,n=A.shape
    for j in range(min(n,m-1)):
        for i in range(j+1,m):
            c,s,_=cs(A[j,j],A[i,j]);h=enc(c,s);c,s=dec(h);x,y=A[j,j:].copy(),A[i,j:].copy()
            A[j,j:]=c*x+s*y;A[i,j:]=c*y-s*x;A[i,j]=h
    return A
def qty(P,y):
    y=np.array(y,float);m,n=P.shape
    for j in range(min(n,m-1)):
        for i in range(j+1,m):
            c,s=dec(P[i,j]);y[j],y[i]=c*y[j]+s*y[i],c*y[i]-s*y[j]
    return y
def upd(lam,W,u):
    n=len(W);S=np.vstack([np.sqrt(lam)*W,u])
    for j in range(n): S=step(S,j,n)
    return S[:n]
def fit(U,W=None,lam=1.):
    W=np.zeros((U.shape[1],)*2) if W is None else W
    for u in U: W=upd(lam,W,u)
    return W
def bs(R,y):
    x=np.zeros(len(y))
    for i in reversed(range(len(y))): x[i]=(y[i]-R[i]@x)/R[i,i]
    return x
beta=lambda W:bs(W[:-1,:-1],W[:-1,-1])
def dn(W,u):
    n=len(W);S=np.vstack([W,u])
    for j in range(n):
        r,b=S[j,j],S[n,j]
        if b==0: continue
        h=(r-b)*(r+b)
        if h<=0: raise ValueError('downdate')
        c=np.sqrt(h)/r;s=b/r;w=(S[j]-s*S[n])/c;S[n]=c*S[n]-s*w;S[j]=w
    return S[:n]
def jacobi(A,sw=50):
    n=len(A);V=np.eye(n);off=[];tol=1e-14*np.sqrt((A**2).sum())
    o=lambda A:np.sqrt(((A-np.diag(np.diag(A)))**2).sum())
    off.append(o(A))
    for _ in range(sw):
        for i in range(n):
            for j in range(i+1,n):
                if A[i,j]==0: continue
                tau=(A[j,j]-A[i,i])/(2*A[i,j]);t=(-1. if tau<0 else 1.)/(abs(tau)+np.sqrt(1+tau*tau))
                c=1/np.sqrt(1+t*t);A=rot(rot(A,i,j,c,-t*c).T,i,j,c,-t*c);V=rot(V,i,j,c,-t*c)
        off.append(o(A))
        if off[-1]<=tol: break
    k=np.argsort(-np.diag(A));return np.diag(A)[k],V[k],off
if __name__=='__main__':
    np.set_printoptions(precision=7,suppress=False,linewidth=140)
    g=np.random.default_rng(1958);n=2000
    sym=g.choice(['RY','TD','SHOP','ENB'],n);sp=np.round(g.gamma(4,1,n)+.5,3);im=np.round(g.gamma(3,2,n),3)
    tb=np.where(np.arange(n)<1000,.6,1.);sl=np.round(.5+.4*sp+tb*im+g.normal(0,3,n),3)
    with open('fills.csv','w') as f:
        f.write('sym,spread,impact,slip\n');[f.write(f'{a},{b:.3f},{c:.3f},{d:.3f}\n') for a,b,c,d in zip(sym,sp,im,sl)]
    U=np.column_stack([np.ones(n),sp,im,sl]);W=fit(U);print('W\n',W);B=np.linalg.lstsq(U[:,:3],U[:,3],rcond=None)[0]
    print('beta',beta(W),'lstsq',B,'diff',abs(beta(W)-B).max(),'rss',W[-1,-1]**2,'s',np.sqrt(W[-1,-1]**2/(n-3)))
    M=np.zeros((4,4))
    for k in range(4): M=fit(fit(U[500*k:500*k+500]),M)
    print('merge diff',abs(M-W).max())
    D=W
    for u in U[:500]: D=dn(D,u)
    print('dn',beta(D),beta(fit(U[500:])),abs(beta(D)-beta(fit(U[500:]))).max())
    for lam in (1.,.99):
        S=np.zeros((4,4));P=[]
        for i,u in enumerate(U):
            S=upd(lam,S,u)
            if i>=19 and i%10==9: P.append((i+1,beta(S)[2]))
        P=np.array(P);np.save(f'/tmp/p{lam}.npy',P);print(lam,P[[98,108,118,148,-1]])
    e=1e-9;L=np.array([[1,1,2],[e,0,e],[0,e,e]]);X=L[:,:2];print('Lauchli',beta(fit(L)),'XtX',X.T@X,np.linalg.det(X.T@X),'cond',np.linalg.cond(X))
    # window drift: rolling 250 rows, one shock row of size 1e6 that enters then leaves
    for K in (0,1e4,1e6,1e8):
        Z=U[:1500].copy()
        if K: Z[400,1:]*=K
        T=fit(Z[:250])
        try:
            for t in range(250,1500): T=dn(upd(1.,T,Z[t]),Z[t-250])
            print('shock',K,'err',abs(beta(T)-beta(fit(Z[1250:]))).max())
        except ValueError as x: print('shock',K,'fails at',t)
    # bucket version
    for K in (1e8,):
        Z=U[:1500].copy();Z[400,1:]*=K;bk=[fit(Z[i:i+50]) for i in range(0,1500,50)];T=np.zeros((4,4))
        for b in bk[-5:]:T=fit(b,T)
        print('buckets',abs(beta(T)-beta(fit(Z[1250:]))).max())
    C=np.array([[4,2,1,.5],[2,3,1,.5],[1,1,2,.5],[.5,.5,.5,1]]);d,V,o=jacobi(C);print('jacobi',d,np.linalg.eigvalsh(C)[::-1],'\n',V,'\n',o)
    C=U[:,:3].T@U[:,:3];d,V,o=jacobi(C);print(d,abs(V.T@(d[:,None]*V)-C).max()/C.max())
    A=np.array([[3,5,4],[4,15,2],[0,12,3.]]);A1=step(A,0,1);print(A1);A1=step(A1,0,2);print(step(A1,1,2))
