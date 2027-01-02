"""Independent layered (6-component) model: isotropic hyperelastic, beta=1, fibres through depth."""
import numpy as np,ndm
from ndm import Mat,ES
gx,gw=np.polynomial.legendre.leggauss(6)
def fib(n):
    ed=np.linspace(-1,1,n+1);c=(ed[1:]+ed[:-1])/2;d=1/n
    return (c[:,None]+d*gx).ravel(),np.tile(gw,n)*d   # t in[-1,1], sum w=2
class Lay:
    def __init__(s,c,nf=24,*,full=False):
        s.full=full  # Full for the historical 3100002 study, Scalar since 0.6.7
        s.C=ndm.Case(c);s.h=c['h'];s.c=c;s.t,s.w=fib(nf)
        s.zt=s.C.z*2/s.h;s.A=s.C.A;s.ax=np.where(s.C.isx,0,1)
        s.EA=1000*s.h*s.C.M['full'].eb
    def stress(s,m,q,t,tan=False):
        """q strain (abs) mid(3)+incr(3) -> sigma[...,3]"""
        e=q[:3]+np.multiply.outer(t,q[3:]);a=(e[:,0]+e[:,1])/2;x=(e[:,0]-e[:,1])/2;y=e[:,2]/2;r=np.hypot(x,y)
        s1=m.sb(a+r);s2=m.sb(a-r);rr=np.where(r<1e-15,1,r);cx=np.where(r<1e-15,1,x/rr);cy=np.where(r<1e-15,0,y/rr)
        p=(s1+s2)/2;d=(s1-s2)/2;S=np.stack([p+d*cx,p-d*cx,d*cy],-1)
        if not tan:return S
        t1=m.eb_t(a+r);t2=m.eb_t(a-r);G=np.where(r<1e-12,t1/2,d/(2*rr))   # sigma12=G*gamma12 (local)
        # local->global: strain vector (ex,ey,g). n1=(1+cx)/2=cos^2, n2=sin^2, cs=cy/2
        c2=(1+cx)/2;s2_=(1-cx)/2;cs=cy/2
        v1=np.stack([c2,s2_,cs],-1);v2=np.stack([s2_,c2,-cs],-1);v3=np.stack([-2*cs,2*cs,cx],-1)
        D=t1[:,None,None]*v1[:,:,None]*v1[:,None]+t2[:,None,None]*v2[:,:,None]*v2[:,None]+G[:,None,None]*v3[:,:,None]*v3[:,None]
        return S,D
    def resp(s,m,q,tan=False,tw=None):
        t,w=tw or (s.t,s.w);W=w*s.h/2*1000
        r=s.stress(m,q,t,tan);S=r[0] if tan else r
        er=q[s.ax]+s.zt*q[s.ax+3];i=np.arange(len(er))
        if s.full:
            rs=s.stress(m,q,s.zt,tan)
            dl=-(rs[0] if tan else rs)
            dl[i,s.ax]+=m.ss(er)
        else:
            dl=np.zeros((len(er),3))
            dl[i,s.ax]=m.ss(er)-m.sb(er)
        F=np.concatenate([(W[:,None]*S).sum(0)+(s.A[:,None]*dl).sum(0),(W[:,None]*t[:,None]*S).sum(0)+((s.A*s.zt)[:,None]*dl).sum(0)])
        if not tan:return F
        if s.full:
            DD=-rs[1];DD[i,s.ax,s.ax]+=m.es_t(er)
        else:
            DD=np.zeros((len(er),3,3))
            DD[i,s.ax,s.ax]=m.es_t(er)-m.eb_t(er)
        J=np.zeros((6,6))
        for D,W_,t_ in((r[1],W,t),(DD,s.A,s.zt)):
            for a in(0,1):
                for b in(0,1):J[3*a:3*a+3,3*b:3*b+3]+=np.einsum('i,ijk->jk',W_*t_**(a+b),D)
        return F,J
    def goal(s,L): return np.concatenate([np.array(L['n'])*1e3,-np.array(L['m'])*1e6*2/s.h])
    def solve(s,m,g,q=None,it=150,tol=1e-8):
        if q is None:q=np.zeros(6);q[:2]=-1e-5
        sc=max(1e3,np.abs(g).max());reg=np.diag([1.,1,.4,.33,.33,.13])*s.EA
        def F(q):return s.resp(m,q,True)
        f,J=F(q)
        mu=1e-6
        for i in range(it):
            r=g-f;n=np.abs(r).max()/sc
            if n<tol:return q,n
            for _ in range(8):
                try:d=np.linalg.solve(J+mu*reg,r)
                except np.linalg.LinAlgError:mu*=100;continue
                if np.isfinite(d).all() and np.abs(d).max()<.03:break
                mu=mu*10
            big=np.abs(d).max()
            if big>.02:d*=.02/big
            g0=r@d;lo,al,hi=0.,1.,None;best=None
            for _ in range(25):
                f1=s.resp(m,q+al*d);gg=(g-f1)@d
                if abs(gg)<=.5*abs(g0) or (gg>0 and al>=1):break
                if gg<0:hi=al
                else:lo=al
                al=(lo+(hi or 1))/2
            q=q+al*d;mu=max(mu*.2,1e-12) if al>.5 else min(mu*3,1.)
            if np.abs(q).max()>.2:return q,9.
            f,J=F(q)
        return q,np.abs(g-f).max()/sc
    def lim(s,q,tension=False,n=720):
        """max utilisation of concrete limit strain over directions/faces; and steel"""
        th=np.arange(n)*np.pi/n;c,sn=np.cos(th),np.sin(th);v=np.stack([c*c,sn*sn,c*sn],-1)
        a=v@(q[:3]-q[3:]);b=v@(q[:3]+q[3:]);u=0
        for x,o in((a,b),(b,a)):
            if tension:
                L=np.where(o>0,.00015-.00005*np.minimum(o/np.where(x>0,x,1),1),.00015);u=max(u,(np.where((x>0)&(x>=o),x/L,0)).max())
            else:
                L=ndm.ult_c(o,np.where(x<0,x,-1));u=max(u,(np.where((x<0)&(x<=o),x/L,0)).max())
        er=q[s.ax]+s.zt*q[s.ax+3];return u,er.max()/.025,er
    def ok(s,kind,g,q=None):
        q,n=s.solve(s.C.M[kind],g,q)
        if n>1e-7:return None
        u=s.lim(q);return q,max(u[0],u[1])
    def cap(s,kind,g,hi=4.,it=13):
        lo=0.;q=None
        for _ in range(it):
            m=(lo+hi)/2;r=s.ok(kind,g*m,None)
            if r and r[1]<=1:lo=m;q=r[0]
            else:hi=m
        return lo
