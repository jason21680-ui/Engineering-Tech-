"""Numerical falsification tests; not a formal proof. Python 3, NumPy, SciPy."""
import numpy as np
from scipy.optimize import linprog
from math import pi
def threshold_loss(loss):
    loss=np.asarray(loss,dtype=float); lo=np.arcsin(np.sqrt(loss)); hi=np.full_like(lo,pi/2)
    for _ in range(65):
        a=(lo+hi)/2
        k=np.sqrt(np.maximum(0,1-loss/np.sin(a)**2))
        left=k*(np.tan(a)/a-1)
        lo,hi=np.where(left<1,a,lo),np.where(left<1,hi,a)
    a=(lo+hi)/2
    p=loss/(2*np.sin(a)**2*(1+np.sqrt(np.maximum(0,1-loss/np.sin(a)**2))))
    return a,p
def threshold(delta):
    return threshold_loss(1-np.asarray(delta))
def bound_loss(loss,r):
    loss,r=np.broadcast_arrays(loss,r)
    a,p=threshold_loss(loss); rs=np.sqrt(np.divide(1,p,out=np.full_like(p,np.inf),where=p>0)-1)
    mid=2/(1+r*r)*np.arcsin(np.clip((1+r*r)/(2*r)*np.sqrt(loss),0,1))
    return np.where(r<=1,np.arcsin(np.sqrt(loss))/r,np.where(r<rs,mid,2*a*p))
def bound(delta,r):
    return bound_loss(1-np.asarray(delta),r)
def main():
    rng=np.random.default_rng(687); count=0; minimum=np.inf; fails=0
    for n in [2,3,4,8,16,32]:
        for _ in range(10):
            N=5000
            w=rng.dirichlet(np.full(n,.35),N)
            x=rng.lognormal(0,2,(N,n)); x[:,0]=0
            x/=np.sum(w*x,axis=1)[:,None]
            r=np.sqrt(np.sum(w*(x-1)**2,axis=1))
            t=np.exp(rng.uniform(-6,3,N))
            # Avoid catastrophic cancellation in 1-|z|^2 near fidelity one.
            loss=np.zeros(N)
            for i in range(n):
                for j in range(i):
                    loss+=4*w[:,i]*w[:,j]*np.sin(t*(x[:,i]-x[:,j])/2)**2
            gap=t-bound_loss(np.clip(loss,0,1),r)
            minimum=min(minimum,gap.min()); fails+=np.count_nonzero(gap < -1e-9); count+=N
    print('random states',count,'violations',fails,'min slack',minimum)
    # Independent LP on fixed discrete energy grid, optimizing polygonal lower approximation to |z|.
    # A finite grid is NOT a proof for continuous or arbitrarily high energies.
    margins=[]
    for d in [.01,.25,.5,.9,.99]:
        a,p=threshold(d); rs=float(np.sqrt(1/p-1))
        print('delta',d,'r*',rs,'alpha',float(2*a*p))
        for r in [.6,1.,(1+rs)/2,rs,rs*1.5]:
            t=float(bound(d,r))*.98
            b=1+r*r
            x=np.unique(np.r_[np.linspace(0,max(20,3*b),1200),np.geomspace(max(20,3*b),1000+3*b,300),b,1-r if r<=1 else 0,1+r])
            angles=np.arange(192)*2*pi/192
            A=np.column_stack([np.cos(t*x[None,:]-angles[:,None]),-np.ones(len(angles))])
            eq=np.vstack([np.r_[np.ones(len(x)),0],np.r_[x,0],np.r_[x*x,0]])
            res=linprog(np.r_[np.zeros(len(x)),1],A_ub=A,b_ub=np.zeros(len(angles)),A_eq=eq,b_eq=[1,1,b],bounds=(0,None),method='highs')
            if res.success: margins.append(res.fun-np.sqrt(d))
            else: print('LP failed',d,r,res.message)
    print('LP cases',len(margins),'minimum margin above target root fidelity',min(margins))
    print('exact-tail witnesses (delta=.5, r=3)')
    d=.5;r=3.;a,p=map(float,threshold(d)); S=1+r*r
    for k in [10,100,1000]:
        n=1+pi*k/a
        b=((n+1)+np.sqrt((n+1)**2-4*n*p*S))/(2*n*p) if (n+1)**2>=4*n*p*S else np.nan
        if np.isnan(b):continue
        q=(1-p*b)/((n-1)*b)
        w=np.array([1-p,p-q,q]); x=np.array([0,b,n*b]);t=2*a/b
        print(k,'time',t,'mean',w@x,'second',w@(x*x),'fidelity',abs(w@np.exp(1j*t*x))**2)
if __name__=='__main__':main()
