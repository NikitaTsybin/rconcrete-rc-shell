"""Independent NDM strip solver (SP 63.13330.2018 6.1.20-6.1.26, 8.1.7, 8.1.15, 8.1.20-8.1.30, 8.2.7, 8.2.14-8.2.18).
Units N, mm, MPa per 1000 mm strip. +N tension, +M tension at z=-h/2."""
import numpy as np
import os

# Только при сравнении. Генератор всегда использует допущения исходного архива.
EXPERIMENT = os.environ.get("RC_AUDIT_MODEL", "archive") == "experimental"
CON={i+1:v for i,v in enumerate([(11.5,27500,15,1.35),(14.5,30000,18.5,1.55),(17,32500,22,1.75),(19.5,34500,25.5,1.95),(22,36000,29,2.1),(25,37000,32,2.25),(27.5,38000,36,2.45)])}  # B20..B50 tables 6.7,6.8,6.11
STL={0:(435.,400.,500.),1:(340.,340.,390. if EXPERIMENT else 400.)}
ES=2e5
class Mat:
    def __init__(s,c,st,kind):
        rb,eb,rbn,rbtn=CON[c]; rs,rsc,rsn=STL[st]
        s.eb=eb; s.rt=0.
        if kind=='full': s.rb,s.rs,s.rsc=rb,rs,rsc
        elif kind=='long': s.rb,s.rs,s.rsc=.9*rb,rs,min(rs,500.)
        else: s.rb,s.rs,s.rsc=rbn,rsn,rsn
        s.rt=rbtn if kind=='pre' else 0.
        r=s.rb; e1=.6*r/eb
        # stress knots (strain, stress), piecewise linear, flat continuation
        k=[(-.002,-r),(-e1,-.6*r),(0,0)]
        if s.rt: k+=[(.6*s.rt/eb,.6*s.rt),(1e-4,s.rt)]
        s.k=np.array(k)
        # segments lo,hi,slope,icpt
        S=[(-np.inf,-.002,0.,-r)]
        for (a,sa),(b,sb) in zip(k[:-1],k[1:]):
            m=(sb-sa)/(b-a); S.append((a,b,m,sa-m*a))
        S.append((k[-1][0],np.inf,0.,s.rt)); s.S=[x for x in S if x[2] or x[3]]
    def sb(s,e): return np.interp(e,s.k[:,0],s.k[:,1])
    def eb_t(s,e):
        t=np.zeros_like(e)
        for lo,hi,m,_ in s.S: t=np.where((e>lo)&(e<=hi),m,t)
        return t
    def ss(s,e): return np.clip(ES*e,-s.rsc,s.rs)
    def es_t(s,e): return np.where((ES*e>-s.rsc)&(ES*e<s.rs),ES,0.)
def conc(m,h,e,k,tan=False):
    e=np.asarray(e,float);k=np.where(np.abs(k)<1e-16,1e-16,k)
    N=0*e;M=0*e;I0=0*e;I1=0*e;I2=0*e
    for lo,hi,a,b in m.S:
        with np.errstate(all='ignore'): za=(lo-e)/k;zb=(hi-e)/k
        z1=np.clip(np.minimum(za,zb),-h/2,h/2);z2=np.clip(np.maximum(za,zb),-h/2,h/2)
        d=1000*(z2-z1); zm=(z1+z2)/2; q=(z1*z1+z1*z2+z2*z2)/3
        c=a*e+b; g=a*k
        N=N+d*(c+g*zm); M=M-d*(c*zm+g*q)
        I0=I0+d*a;I1=I1+d*a*zm;I2=I2+d*a*q
    return (N,M,I0,I1,I2) if tan else (N,M)
def forces(m,h,e,k,A,z,tan=False):
    """A [...,R] mm2, z [R]"""
    r=conc(m,h,e,k,tan); x=np.asarray(e)[...,None]+np.asarray(k)[...,None]*z
    f=A*(m.ss(x)-m.sb(x)); N=r[0]+f.sum(-1); M=r[1]-(f*z).sum(-1)
    if not tan: return N,M
    t=A*(m.es_t(x)-m.eb_t(x))
    return N,M,r[2]+t.sum(-1),r[3]+(t*z).sum(-1),r[4]+(t*z*z).sum(-1)
def ult_c(o,x):   # limit for the most compressed face x given other face o (x<=o)
    r=np.where(o<0,o/np.where(x==0,-1e-300,x),0.); return -(.0035-.0015*r)
def solve(m,h,N,M,A,z,x0=None,it=120):
    """batched equilibrium by safeguarded Newton on the convex potential"""
    N=np.asarray(N,float);M=np.asarray(M,float);n=N.size
    sc=np.maximum.reduce([np.full(n,1e3),np.abs(N),np.abs(M)*2/h,np.full(n,h*m.rb)])
    EA=1000*h*m.eb+ES*A.sum(-1); EI=1000*h**3*m.eb/12+ES*(A*z*z).sum(-1)
    e=N/EA*1.;k=-M/EI*1.
    if x0 is not None: e,k=x0[0].copy(),x0[1].copy()
    err=np.full(n,np.inf);act=np.arange(n)
    for i in range(it):
        a=act
        n0,m0,i0,i1,i2=forces(m,h,e[a],k[a],A[a],z,True)
        fn=(N[a]-n0);fm=(M[a]-m0)
        er=np.hypot(fn/sc[a],fm/sc[a]*2/h); err[a]=er
        go=er>1e-11
        if not go.any(): break
        a=a[go];act=a;fn,fm,i0,i1,i2=[v[go] for v in(fn,fm,i0,i1,i2)]
        reg=1e-9*(1+0*i)
        ra=i0+reg*EA[a];rc=i2+reg*EI[a]
        D=ra*rc-i1*i1
        # gradient system: [i0 i1; i1 i2] d = [fn; -fm]
        de=(rc*fn+i1*fm)/D;dk=(-i1*fn-ra*fm)/D
        big=np.maximum(np.abs(de),np.abs(dk)*h/2)/.02; s=1/np.maximum(big,1); de*=s;dk*=s
        g0=-(fn*de-fm*dk)      # directional derivative <0
        al=np.ones(a.size);lo=np.zeros(a.size);hi=np.full(a.size,np.nan);ok=np.zeros(a.size,bool)
        for j in range(30):
            nn,mm=forces(m,h,e[a]+al*de,k[a]+al*dk,A[a],z)
            g=-((N[a]-nn)*de-(M[a]-mm)*dk)
            ok|=(np.abs(g)<=.5*np.abs(g0))|((g<0)&(al>=1))
            if ok.all():break
            hi=np.where(~ok&(g>0),al,hi);lo=np.where(~ok&(g<=0),al,lo)
            al=np.where(ok,al,(lo+np.where(np.isnan(hi),1,hi))/2)
        e[a]+=al*de;k[a]+=al*dk
        if (np.abs(e[a])>.5).all():break
    return e,k,err
def adm(m,h,e,k,z,tol=1e-9):
    a=e-np.abs(k)*h/2;b=e+np.abs(k)*h/2
    x=np.max(e[...,None]+k[...,None]*z,-1)
    return (a>=ult_c(b,a)*(1+tol)-1e-13)&(x<=.025*(1+tol))
# ---- interaction boundary
def _grid(n):
    t=np.linspace(0,1,n); return t
NB=300;NO=400
def boundary(h,z1,z2,n=None):
    """closed strain contour (e,k); z1,z2 outer bars at bottom/top (signed)."""
    n=n or NB;t=_grid(n); out=[]
    for sg,zs in((-1,z1),(1,z2)):       # tension at bottom / top.  face_t = sg*h/2
        dt=h/2+abs(zs)                  # distance compressed face -> bar
        # comp limit, other face o from -.002 -> 0
        o=-.002*(1-t); x=None
        # x: x=-(.0035-.0015*o/x) -> x^2+.0035x-.0015*o=0 ... x = most compressed
        x=(-.0035-np.sqrt(.0035**2+4*.0015*o))/2    # o<0 : x^2+.0035x-.0015o=0
        x=np.where(o<=-.002,-.002,x)
        q1=(o,x)
        # pivot B: x=-.0035, bar strain from ~0 to .025, clustered near small strains
        s0=.0035*(h-dt)/h*-1
        bs=s0+(.025-s0)*t**2; k_=(bs+.0035)/dt; q2=(-.0035+k_*h,np.full(n,-.0035))
        # pivot A: bar=.025, x from -.0035 to uniform .025
        # cluster around -0.0035..0.003
        u=np.concatenate([np.linspace(-.0035,.004,n),.004+(.025-.004)*t[1:]])
        k_=(.025-u)/dt; q3=(u+k_*h,u)
        ft=np.concatenate([q1[0],q2[0],q3[0]]);fc=np.concatenate([q1[1],q2[1],q3[1]])
        out.append(((ft+fc)/2, sg*(ft-fc)/h))
    e=np.concatenate([out[0][0],out[1][0][::-1]]);k=np.concatenate([out[0][1],out[1][1][::-1]])
    return e,k
def onset_curve(h,n=None):
    # tension face x limit, other face o: x=.00015-.00005*max(o,0)/x ; compressive face until ult_c
    n=n or NO;t=np.linspace(0,1,n); out=[]
    for sg in(-1,1):
        o=np.concatenate([1e-4*(1-t),-.0006*t[1:],-.0006-(.0035-.0006)*t[1:]])
        x=np.where(o>0,(.00015+np.sqrt(np.maximum(.00015**2-4*.00005*np.maximum(o,0),0)))/2,.00015)
        x=np.where(o>=1e-4,1e-4,x)
        out.append(((x+o)/2,sg*(x-o)/h))
    e=np.concatenate([out[0][0][::-1],out[1][0]]);k=np.concatenate([out[0][1][::-1],out[1][1]])
    return e,k
def ray(Nc,Mc,n,m,closed=False,want=False,origin=None):
    """first crossing t>0 of ray t*(n,m) with polyline(s) Nc[B,P]; returns t (inf none)"""
    ref=max(np.abs(Nc).max(),1.);refm=max(np.abs(Mc).max(),1.)
    X=Nc/ref;Y=Mc/refm;n=np.asarray(n)[:,None]/ref;m=np.asarray(m)[:,None]/refm
    if origin is not None: X=X-np.asarray(origin[0])[:,None]/ref;Y=Y-np.asarray(origin[1])[:,None]/refm
    c=X*m-Y*n; d=X*n+Y*m; nn=n*n+m*m
    c1,c2=c[:,:-1],c[:,1:];hit=((c1<=0)&(c2>0))|((c1>=0)&(c2<0))|((c2==0)&(c1!=0))
    w=np.where(hit,c1/np.where(c1==c2,1,c1-c2),0); lam=np.where(hit,(d[:,:-1]+w*(d[:,1:]-d[:,:-1]))/np.where(nn==0,1,nn),np.inf)
    lam=np.where(lam>1e-12,lam,np.inf)
    j=lam.argmin(1);b=np.arange(len(j));L=lam[b,j]
    if want: return L,j,w[b,j]
    return L
class Case:
    def __init__(s,c,path=None):
        s.path=path or os.environ.get("RC_AUDIT_PATH","ray")
        if s.path not in ("ray","fixed"):
            raise ValueError("Выберите путь ray или fixed")
        s.c=c;s.h=c['h'];h=s.h
        s.z=np.concatenate([[(r[0]-h/2)*(1 if g%2==0 else -1) for r in c['rows'][g]] for g in range(4)])
        s.A=np.concatenate([[r[1]*100 for r in c['rows'][g]] for g in range(4)])
        s.D=np.concatenate([[r[2] for r in c['rows'][g]] for g in range(4)]);s.cov=np.concatenate([[r[0] for r in c['rows'][g]] for g in range(4)])
        s.g=np.concatenate([[g]*len(c['rows'][g]) for g in range(4)]);s.isx=s.g<2;s.bot=s.g%2==0
        s.M={k:Mat(c['concrete'],c['steel'],k) for k in('full','long','pre','ser')}
        s.cache={}
    def weights(s,th):
        cs=np.cos(th)**2;sn=np.sin(th)**2
        w=np.where(s.isx[None,:],cs[:,None],sn[:,None]);return np.where(w<1e-14,0,w)*s.A
    def dom(s,kind,which):
        key=(kind,which)
        if key not in s.cache:
            sel={'x':s.isx,'y':~s.isx,'a':s.isx|True}[which]
            e,k=boundary(s.h,s.z[sel&s.bot].min(),s.z[sel&~s.bot].max())
            m=s.M[kind];N,M=conc(m,s.h,e,k);x=e[:,None]+k[:,None]*s.z;q=m.ss(x)-m.sb(x)
            s.cache[key]=(N,M,q)
        return s.cache[key]
    def curve(s,kind,th):
        """N,M boundary for angles th (generic, non axis)"""
        N,M,q=s.dom(kind,'a');W=s.weights(th)
        return N[None]+W@q.T, M[None]-(W*s.z)@q.T
    def curve_ax(s,kind,ax):
        N,M,q=s.dom(kind,ax);W=np.where(s.isx if ax=='x' else ~s.isx,s.A,0.)
        return N+q@W, M-q@(W*s.z)
    def lam(s,F,kind,n=180,refine=True):
        """load factor of force tensor F over all strip directions, critical angle (deg)"""
        def at(th):
            a,b=proj(F,th);out=np.full(th.size,np.inf)
            for i0 in range(0,th.size,400):
                q=slice(i0,i0+400);nc,mc=s.curve(kind,th[q]);out[q]=ray(nc,mc,a[q],b[q])
            for q in np.where((np.abs(np.sin(th))<1e-7)|(np.abs(np.cos(th))<1e-7))[0]:
                nc,mc=s.curve_ax(kind,'x' if abs(np.sin(th[q]))<.5 else 'y');out[q]=ray(nc[None],mc[None],a[q:q+1],b[q:q+1])[0]
            out[np.hypot(a/1e3,b/1e6)<1e-9]=np.inf
            return out
        th=np.concatenate([np.arange(n)*np.pi/n,princ(F)]);v=at(th);j=v.argmin()
        if not refine: return v[j],np.degrees(th[j])
        best=(v[j],th[j]);idx=np.argsort(v)[:1];w=np.pi/n
        cand=[th[j]]+[th[i] for i in range(n) if v[i]<=v[(i+1)%n] and v[i]<=v[i-1] and v[i]<v[j]*1.02]
        for c0 in cand[:6]:
            c=c0;ww=w
            for _ in range(3):
                t=np.linspace(c-ww,c+ww,21);u=at(t);q=u.argmin()
                if u[q]<best[0]:best=(u[q],t[q])
                c=t[q];ww/=9
        return best[0],np.degrees(best[1])%180
    def wood(s,F,kind,rule):
        """returns min over signs of margin: Kx*Ky (variable) or min(Kx,Ky) (classic) and base ray factors"""
        T=(F['n'][2]*1e3,F['m'][2]*1e6);res=[]
        base=[]
        for i,ax in enumerate('xy'):
            c=s.curve_ax(kind,ax);p=(F['n'][i]*1e3,F['m'][i]*1e6)
            base.append(ray(c[0][None],c[1][None],[p[0]],[p[1]])[0] if p!=(0,0) else np.inf)
        if min(base)<1: return min(base),-1
        if T==(0,0): return min(base),np.inf
        for sg in(-1,1):
            K=[]
            for i,ax in enumerate('xy'):
                c=s.curve_ax(kind,ax);p=(F['n'][i]*1e3,F['m'][i]*1e6)
                K.append(ray(c[0][None],c[1][None],[sg*T[0]],[sg*T[1]],origin=([p[0]],[p[1]]))[0])
            res.append(K[0]*K[1] if rule=='v' else min(K))
        return min(base),min(res)
    # ---- cracks
    def cracks(s,F,th,detail=False):
        h=s.h;W=s.weights(th);a,b=proj(F,th);a=a*1.;n=th.size
        res=dict(w=np.zeros((n,s.A.size)),r=np.zeros(n),bad=np.zeros(n,bool))
        nz=np.hypot(a/1e3,b/1e6)>1e-9
        e,k=s.cache.setdefault('on',onset_curve(h));m=s.M['pre']
        if 'onf' not in s.cache:
            N,M=conc(m,h,e,k);x=e[:,None]+k[:,None]*s.z;s.cache['onf']=(N,M,m.ss(x)-m.sb(x))
        N,M,q=s.cache['onf'];L=np.full(n,np.inf);E=np.zeros(n);K=np.zeros(n)
        for i0 in range(0,n,300):
            sl=slice(i0,i0+300);nc=N[None]+W[sl]@q.T;mc=M[None]-(W[sl]*s.z)@q.T
            l,j,w=ray(nc,mc,a[sl],b[sl],want=True);L[sl]=l;E[sl]=e[j]+w*(e[j+1]-e[j]);K[sl]=k[j]+w*(k[j+1]-k[j])
        I=np.where(nz&(L<=1+1e-9))[0]
        res['L']=L
        if I.size==0:return res
        ms=s.M['ser']
        sel=W[I]>0
        # L характеризует достижение границы при пропорциональной нагрузке.
        # Для FixedN независимо пересекаем ту же ломаную сначала осевой
        # силой, затем моментом при уже приложенной продольной силе.
        cn,cm=a[I]*L[I],b[I]*L[I]
        axial=np.zeros(I.size,bool)
        if s.path=="fixed":
            active=np.flatnonzero(np.abs(b[I])>1e-4)
            for start in range(0,len(active),128):
                ids=active[start:start+128]
                t=I[ids]
                nc=N[None]+W[t]@q.T
                mc=M[None]-(W[t]*s.z)@q.T
                zero=np.zeros(t.size)
                u,j,w=ray(nc,mc,a[t],zero,want=True)
                first=(a[t]>0)&(u<=1+1e-8)
                axial[ids]=first
                cn[ids[first]]=a[t[first]]*u[first]
                cm[ids[first]]=0.
                rest=~first
                if rest.any():
                    z=zero[rest]
                    v,j[rest],w[rest]=ray(nc[rest],mc[rest],z,b[t[rest]],
                                           origin=(a[t[rest]],z),want=True)
                    if np.any(~np.isfinite(v)|(v>1+1e-6)):
                        raise ValueError(f"FixedN: не найдена граница, сечение {s.c.get('id')}")
                    cn[ids[rest]]=a[t[rest]]
                    cm[ids[rest]]=b[t[rest]]*v
                E[t]=e[j]+w*(e[j+1]-e[j])
                K[t]=k[j]+w*(k[j+1]-k[j])
        ec,kc,er1=solve(ms,h,cn,cm,W[I],s.z)
        ea,ka,er2=solve(ms,h,a[I],b[I],W[I],s.z,(ec,kc))
        zz=np.where(sel,s.z,0)
        bad=(er1>1e-8)|(er2>1e-8)
        for x,y in((ec,kc),(ea,ka)):
            lo=x-np.abs(y)*h/2;hi=x+np.abs(y)*h/2;mx=np.where(sel,x[:,None]+y[:,None]*s.z,-9).max(1)
            bad|=(lo<ult_c(hi,lo)*(1+1e-9))|(mx>.025*(1+1e-9))
        xa=ea[:,None]+ka[:,None]*s.z;sg=ms.ss(xa);sc=ms.ss(ec[:,None]+kc[:,None]*s.z)
        # x_t from pre-crack state
        hi=E[I]+np.abs(K[I])*h/2;lo=E[I]-np.abs(K[I])*h/2
        xt=np.where(lo>=0,h,np.where(hi<=0,0,h*hi/np.where(hi-lo==0,1,hi-lo)))
        mn=ea-np.abs(ka)*h/2;mxs=ea+np.abs(ka)*h/2
        ph=1+.2*np.clip(1+mn/(.6*s.M['pre'].rt/m.eb),0,1)
        wd=np.zeros_like(xa)
        for face in(s.bot,~s.bot):
            Wf=W[I][:,face]
            tension=Wf*(xa[:,face]>0)
            At=tension.sum(1)
            # В архивной модели диаметр определялся по всей грани.
            # С версии 0.6.2 площадь и периметр берём по тем же растянутым рядам.
            bars=tension if EXPERIMENT else Wf
            perimeter=(bars/s.D[face]).sum(1)
            d=np.divide(bars.sum(1),perimeter,out=np.zeros_like(At),where=perimeter>0)
            for j in np.where(face)[0]:
                ht=np.minimum(np.maximum(xt,2*s.cov[j]),h/2)
                with np.errstate(all='ignore'):ls=.5*1000*ht/At*d
                ls=np.clip(ls,np.maximum(10*d,100),np.minimum(40*d,400))
                psi=np.clip(1-.8*np.maximum(sc[:,j],0)/np.maximum(sg[:,j],1e-30),.2,1)
                wd[:,j]=np.where((sg[:,j]>0)&sel[:,j]&(mxs>0),.5*ph*psi*sg[:,j]/ES*ls,0)
        res['w'][I]=wd;res['r'][I]=1/L[I];res['bad'][I]=bad;res['smax']=np.where(sel,sg,-1e9).max()
        if detail:res.update(onset_N=cn,onset_M=cm,axial=axial,I=I,E=E[I],K=K[I],ec=ec,kc=kc,ea=ea,ka=ka,sg=sg,sc=sc,ph=ph)
        return res
    def tension_edges(s,F):
        # Если деформация одной грани нулевая, а второй положительная,
        # в сечении с трещиной усилия несут только стержни. Для упругих
        # рядов исключаем кривизну из N, M. В переменной t = tan(theta)
        # получаем многочлен степени не выше 4. Его корни лишь добавляют
        # углы для обычной проверки с нелинейными диаграммами.
        n,m=F['n'],F['m']
        if max(n[0],n[1])+abs(n[2])<=0:
            return []
        npoly=np.array([n[0],2*n[2],n[1]])
        mpoly=np.array([m[0],2*m[2],m[1]])*1000
        angles=[]
        def polynomial(values):
            return np.array([values[s.isx].sum(),0.,values[~s.isx].sum()])
        for sign in (-1,1):
            depth=s.h/2+sign*s.z
            # При повороте эпюры первыми достигают площадки наиболее
            # удалённые от нулевой грани ряды. Их усилия известны.
            for last in np.unique(depth):
                elastic=s.A*depth*(depth<=last)
                yielded=s.A*(depth>last)*s.M['ser'].rs/1000
                n0=npoly-polynomial(yielded)
                m0=mpoly+polynomial(yielded*s.z)
                eq=np.convolve(m0,polynomial(elastic))+np.convolve(n0,polynomial(elastic*s.z))
                for root in np.roots(eq[::-1]):
                    if abs(root.imag)<1e-8:
                        angles.append(np.arctan(root.real)%np.pi)
        return angles

    def service(s,F,Fl,n=180):
        best=[0,0,0];bad=False;arg=[0,0]
        def run(th):
            nonlocal bad
            f=s.cracks(F,th);l=s.cracks(Fl,th);bad|=bool(f['bad'].any()|l['bad'].any())
            lg=1.4*l['w'].max(1);sh=(f['w']+.4*l['w']).max(1)
            for i,v in enumerate((sh,lg)):
                j=v.argmax()
                if v[j]>best[i]:best[i]=v[j];arg[i]=th[j]
            best[2]=max(best[2],f['r'].max(),l['r'].max());return sh,lg
        th=np.concatenate([np.arange(n)*np.pi/n,princ(F),princ(Fl)])
        if EXPERIMENT:
            th=np.r_[th,s.tension_edges(F),s.tension_edges(Fl)]
        sh,lg=run(th)
        for v in(sh,lg):
            top=v.max()
            # Порядок обхода углов не должен отдавать приоритет плоской
            # площадке перед более высокими пиками (пример 1100191).
            local=[i for i in range(n) if v[i]>.9*top and v[i]>=v[(i-1)%n] and v[i]>=v[(i+1)%n]]
            c=sorted(local,key=lambda i:-v[i])[:4]
            if c: run(np.concatenate([np.linspace(th[i]-np.pi/n,th[i]+np.pi/n,41) for i in c]))
        return best[0],best[1],best[2],bad,np.degrees(arg[0]),np.degrees(arg[1])
def proj(F,th):
    c,s=np.cos(th),np.sin(th);f=lambda t:t[0]*c*c+t[1]*s*s+2*t[2]*c*s
    return f(F['n'])*1e3,f(F['m'])*1e6
def princ(F):
    r=[]
    for t in(F['n'],F['m']):
        if t[2] or t[0]!=t[1]:
            a=.5*np.arctan2(2*t[2],t[0]-t[1]);r+=[a%np.pi,(a+np.pi/2)%np.pi]
    return np.array(r)
def amplify(c,F,Fl,kind,*,trace=None):
    """8.1.7 + 8.1.15 wall strip along Y; returns list of tensors (both signs for indeterminate direction) or None if N>=Ncr"""
    N=-F['n'][1]
    if N<=0 or not c.get('wall'):return [F]
    H,L0=c['wall'];h=c['h']/1e3;ea=max(H/600,h/30,.01);M=F['m'][1];out=[]
    def both(moment, compression):
        if not EXPERIMENT:
            return abs(moment)<1e-9
        return abs(moment)<=1e-9 or abs(moment)<compression*ea
    add=c.get('eccentricity')=='add'
    for branch in ((1,-1) if add or both(M,N) else (np.sign(M),)):
        moment=M+branch*N*ea if add else branch*max(abs(M),N*ea)
        M0=abs(moment)
        sg=np.sign(moment) if moment else branch
        r=c['rows'][2 if sg>0 else 3][0][0]/1e3;arm=h/2-r
        Nl=-Fl['n'][1];Ml=Fl['m'][1]
        if Nl>0:
            Ml=Ml+branch*Nl*ea if add else (branch if both(Ml,Nl) else np.sign(Ml))*max(abs(Ml),Nl*ea)
        m1=M0+N*arm;ml=sg*Ml+Nl*arm
        ph=1+min(max(ml/m1,0),1);de=min(max(M0/N/h,.15),1.5)
        Is=sum(x[1]*1e-4*(h/2-x[0]/1e3)**2 for g in(2,3) for x in c['rows'][g]);I=h**3/12
        D=.15/(ph*(.3+de))*CON[c['concrete']][1]*1e3*(I-Is)+.7*2e8*Is
        Nc=np.pi**2*D/L0**2
        if trace is not None:
            trace.append((kind, int(branch), N, Nc))
        if N>=Nc:return None
        eta=1/(1-N/Nc);out.append(dict(n=list(F['n']),m=[F['m'][0],sg*M0*eta,F['m'][2]],eta=eta,ncr=Nc,D=D))
    return out
