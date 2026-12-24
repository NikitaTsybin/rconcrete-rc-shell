#!/usr/bin/env python3
"""Independent numerical references; not normative certification.
N, M for shell cases: kN/m, kN*m/m. NDM internal results: N, N*mm.
Concrete: numerical Gauss quadrature split at material breakpoints.
Inverse: SciPy root with independent strain and residual checks.
"""
from pathlib import Path
import json, math, copy
import numpy as np
from scipy.optimize import root, minimize_scalar, brentq
OUT=Path(__file__).resolve().parents[1]/'tests/data/independent_reference.json'
CONC=[(8.5,24000,11,1.1),(11.5,27500,15,1.35),(14.5,30000,18.5,1.55),(17,32500,22,1.75),(19.5,34500,25.5,1.95),(22,36000,29,2.1),(25,37000,32,2.25),(27.5,38000,36,2.45),(30,39000,39.5,2.6),(33,39500,43,2.75)]
STEEL=[(435,400,500),(340,340,400)]; ES=200000.
GP,GW=np.polynomial.legendre.leggauss(3)
def material(c=2,s=0,service=False,long=False):
    rb,eb,rbser,rt=CONC[c];rs,rsc,rsser=STEEL[s]
    return dict(rb=rbser if service else rb*(.9 if long else 1),eb=eb,rt=rt,rs=rsser if service else rs,rsc=rsser if service else rsc)
def diagram(e,p,tension):
    rb,eb,rt=p['rb'],p['eb'],p['rt'];xp=[-.002,-.6*rb/eb,0.];yp=[-rb,-.6*rb,0.]
    if tension:xp += [.6*rt/eb,.0001];yp += [.6*rt,rt]
    return np.interp(e,xp,yp)
def nm(h,p,bars,e,q,tension):
    # q=k*h; integrate in dimensionless coordinate x=z/h.
    rb,eb,rt=p['rb'],p['eb'],p['rt'];knots=[-.002,-.6*rb/eb,0.]
    if tension:knots += [.6*rt/eb,.0001]
    cuts=[-.5,.5]
    if q:cuts += [(v-e)/q for v in knots if -.5<(v-e)/q<.5]
    cuts=np.sort(cuts);mid=(cuts[1:]+cuts[:-1])/2;half=np.diff(cuts)/2
    x=mid[:,None]+half[:,None]*GP;w=half[:,None]*GW;sig=diagram(e+q*x,p,tension)
    n=1000*h*np.sum(w*sig);m=-1000*h*h*np.sum(w*x*sig)
    a,z=np.asarray(bars).T;eps=e+q*z/h
    force=100*a*(np.clip(ES*eps,-p['rsc'],p['rs'])-diagram(eps,p,tension))
    return np.array([n+sum(force),m-np.dot(force,z)])
def admissible(h,bars,e,q,tension=False):
    lo=e-abs(q)/2;hi=e+abs(q)/2;comp=.0035 if hi>=0 else .0035-.0015*hi/lo
    if lo < -comp-1e-10:return False
    if max(abs(e+q*z/h) for a,z in bars)>.025+1e-10:return False
    if tension and hi>0 and hi>.00015-.00005*max(lo,0)/hi+1e-10:return False
    return True
def solve(h,p,bars,load,seed=(0.,0.)):
    target=np.asarray(load)*[1000.,1e6];scale=np.array([max(abs(target[0]),1e5),max(abs(target[1]),h*1e5)])
    for start in [seed,(.0005,0),(-.0005,0),(0.,-.001),(0.,.001),(.001,-.003),(.001,.003)]:
        sol=root(lambda y:(nm(h,p,bars,*y,False)-target)/scale,start,tol=1e-10)
        if np.max(np.abs(sol.fun))<1e-9 and admissible(h,bars,*sol.x):return sol.x
    raise ValueError(f'No admissible witness: {load}')
def f(n=(0,0,0),m=(0,0,0)):return [list(n),list(m)]
ZERO=f()
# Four independent groups [X bottom,X top,Y bottom,Y top]; cover, area, diameter.
ASYM=[[[25,8,12],[55,6,16]],[[30,7,10],[70,5,20]],[[42,9,16],[85,4,12]],[[35,6,12],[65,8,16],[100,3,20]]]
SYM=[ASYM[0],ASYM[0],ASYM[2],ASYM[2]]
MANY=[[[20,5,12],[40,5,16],[65,5,20]],[[28,6,12],[55,4,16]],[[30,4,10],[50,4,12],[80,4,16],[110,4,20]],[[35,5,12],[60,5,16],[90,5,20]]]
def project(F,t):
    c=math.cos(t);s=math.sin(t);return np.asarray(F)@np.array([c*c,s*s,2*c*s])
def layout(h,rows,t):
    w=[math.cos(t)**2,math.cos(t)**2,math.sin(t)**2,math.sin(t)**2];bars=[];faces=[];diam=[]
    for face in range(2):
        group=[(a*w[i],(-1 if face==0 else 1)*(h/2-cover),d) for i in [face,face+2] for cover,a,d in rows[i] if a*w[i]>=1e-14]
        bars += [(a,z) for a,z,d in group];faces += [face]*len(group);diam.append(sum(a for a,z,d in group)/sum(a/d for a,z,d in group))
    return bars,np.array(faces),np.array(diam)
def build_ndm():
    rng=np.random.default_rng(20261224);out=[]
    def add(id,h,ab,at,a,p,e,q,tension,inverse):
        bars=[(a[0],ab-h/2),(a[1],h/2-at)];assert admissible(h,bars,e,q,tension)
        n,m=nm(h,p,bars,e,q,tension);out.append(dict(id=id,h=h,ab=ab,at=at,**p,areas=a,e=e,k=q/h,tension=tension,n=float(n),m=float(m),inverse=inverse))
    for c in range(10):
        for s in range(2):
            for j,(service,long,e,q) in enumerate([(False,False,-.0012,0),(False,False,-.00015,-.002),(False,True,-.0003,.002),(False,False,.0018,.0006),(True,False,.000025,.000018),(True,False,-.0001,-.0003),(True,False,-.0007,.00045),(False,False,0.,0.)]):
                h=float(rng.choice([180,240,300,450,700]));ab=float(rng.uniform(.09,.24)*h);at=float(rng.uniform(.09,.24)*h);a=rng.uniform(3,30,2).tolist()
                add(f'C{c}_S{s}_{j}',h,ab,at,a,material(c,s,service,long),e,q,service,j in [0,1,2,4,5,6])
    for i in range(48):
        c=int(rng.integers(10));s=int(rng.integers(2));h=float(rng.uniform(180,650));ab=float(rng.uniform(.1,.3)*h);at=float(rng.uniform(.1,.3)*h);a=rng.uniform(2,35,2).tolist();e=float(rng.uniform(-.001,.001));q=float(rng.uniform(-.003,.003))
        if admissible(h,[(a[0],ab-h/2),(a[1],h/2-at)],e,q):add(f'R{i}',h,ab,at,a,material(c,s),e,q,False,True)
    # Material sensitivity at admissible bending/compression state: both Rsc values explicit.
    for rc in [400,435]:
        p=material();p['rsc']=rc;add(f'Rsc_{rc}',300,25,30,[14,10],p,-.0012,-.003,False,False)
    return out

def build_uls():
    out=[];h=300.;p=material()
    actions=[('zero',ZERO,ASYM),('biaxial_tension',f((200,240,20)),ASYM),('biaxial_compression',f((-650,-500,45)),ASYM),('pure_bending',f(m=(55,0,0)),ASYM),('pure_shear',f((0,0,100)),ASYM),('pure_twist',f(m=(0,0,35)),ASYM),('noncoaxial',f((120,-220,55),(45,-30,18)),ASYM),('noncoaxial_reverse',f((120,-220,55),(-45,30,-18)),ASYM),('twelve_rows_loaded',f((80,-150,30),(25,-20,12)),MANY)]
    for name,F,rows in actions:
        seed=(0.,0.)
        for deg in np.arange(0,180,.5):
            t=math.radians(deg);bars,_,_=layout(h,rows,t);load=project(F,t)
            if np.max(np.abs(load))>1e-10:seed=solve(h,p,bars,load,seed)
        out.append(dict(id=name,h=h,rows=rows,design=F,expected=True,basis='360 angular equilibrium witnesses'))
    for name,F,angle in [('over_tension_x',f((1800,0,0)),0),('over_compression_y',f((0,-8000,0)),90),('over_shear',f((0,0,3000)),45)]:
        t=math.radians(angle);bars,_,_=layout(h,ASYM,t);N=project(F,t)[0];A=sum(a for a,z in bars)*100
        assert N>p['rs']*A/1000 or N<-(p['rb']*(1000*h-A)+p['rsc']*A)/1000
        out.append(dict(id=name,h=h,rows=ASYM,design=F,expected=False,basis='analytical axial bound at '+str(angle)+' deg'))
    return out

def membrane_ref(h,rows,F,L):
    # Exact for mirror-symmetric rows, zero moment and tensile Ntheta.
    p=material(service=True)
    def at(t):
        bars,faces,d=layout(h,rows,t);a=np.array([b[0] for b in bars])*100
        nc=(1000*h-sum(a))*p['rt']+sum(a)*ES*.0001
        def one(X):
            n=project(X,t)[0]*1000
            if n<=nc:return np.zeros(2),0.
            sig=n/sum(a);assert sig<p['rs'];psi=max(.2,1-.8*nc/n)
            vals=[]
            for face in range(2):
                af=sum(a[faces==face]);spacing=np.clip(.5*1000*h/2/af*d[face],max(10*d[face],100),min(40*d[face],400));vals.append(.5*1.2*psi*sig/ES*spacing)
            return np.array(vals),n/nc
        full,rf=one(F);long,rl=one(L);return [max(full+.4*long),max(1.4*long),max(rf,rl)]
    theta=np.radians(np.arange(0,180,.25));v=np.array([at(x) for x in theta]);result=[]
    for k in range(3):
        best=float(max(v[:,k]));i=int(np.argmax(v[:,k]));delta=math.radians(.25)
        opt=minimize_scalar(lambda t:-at(t%math.pi)[k],bounds=(theta[i]-delta,theta[i]+delta),method='bounded',options={'xatol':1e-10});result.append(max(best,-opt.fun))
    return result

def bending_ref(h,rows,F,L):
    p=material(service=True)
    def at(t):
        bars,faces,d=layout(h,rows,t);a,z=np.asarray(bars).T
        # All cases here are pure bending, positive M at every angle.
        # At crack initiation the outer tensile strain is 0.15 per mille,
        # and axial equilibrium N=0 determines curvature independently.
        qp=brentq(lambda q:nm(h,p,bars,.00015+q/2,q,True)[0],-.00365,-.00015,xtol=1e-15)
        ep=.00015+qp/2;assert admissible(h,bars,ep,qp,True)
        mcr=nm(h,p,bars,ep,qp,True)[1]/1e6
        ec,qc=solve(h,p,bars,[0,mcr],(ep,qp));sc=np.clip(ES*(ec+qc*z/h),-p['rsc'],p['rs'])
        def one(X):
            m=project(X,t)[1]
            if m<mcr:return np.zeros(len(a)),0.
            e,q=solve(h,p,bars,[0,m],(ec,qc));sf=np.clip(ES*(e+q*z/h),-p['rsc'],p['rs']);w=np.zeros(len(a))
            phi=1+.2*np.clip(1+(e-abs(q)/2)/(.6*p['rt']/p['eb']),0,1)
            for i in range(len(a)):
                if sf[i]<=0:continue
                face=faces[i];cover=h/2-abs(z[i]);xt=h/2+(-ep*h/qp)*(1 if face==0 else -1)
                ht=np.clip(xt,2*cover,h/2);af=sum(a[(faces==face)&(sf>0)])*100
                spacing=np.clip(.5*1000*ht/af*d[face],max(10*d[face],100),min(40*d[face],400));psi=np.clip(1-.8*max(0,sc[i])/sf[i],.2,1)
                w[i]=.5*phi*psi*sf[i]/ES*spacing
            return w,m/mcr
        wf,rf=one(F);wl,rl=one(L);return [max(wf+.4*wl),max(1.4*wl),max(rf,rl)]
    theta=np.radians(np.arange(0,180,.5));v=np.array([at(x) for x in theta]);result=[]
    for k in range(3):
        best=float(max(v[:,k]));i=int(np.argmax(v[:,k]));delta=math.radians(.5)
        opt=minimize_scalar(lambda t:-at(t%math.pi)[k],bounds=(theta[i]-delta,theta[i]+delta),method='bounded',options={'xatol':1e-9});result.append(max(best,-opt.fun))
    return result
def build_sls():
    out=[]
    for name,F,L in [('membrane_uncracked',f((100,110,10)),f((65,70,5))),('membrane_biaxial',f((1100,1000,90)),f((900,820,60))),('membrane_rotated',f((850,1050,-130)),f((700,820,-80))),('membrane_equal',f((1000,1000,0)),f((800,800,0)))]:
        ref=membrane_ref(300,SYM,F,L);out.append(dict(id=name,h=300,rows=SYM,full=F,long=L,width_short=ref[0],width_long=ref[1],ratio=ref[2],basis='closed-form central tension per projected strip'))
    for name,rows,F,L in [('bending_nine_rows',ASYM,f(m=(85,70,8)),f(m=(65,50,5))),('bending_twelve_rows',MANY,f(m=(90,75,-12)),f(m=(70,55,-8)))]:
        ref=bending_ref(300,rows,F,L);out.append(dict(id=name,h=300,rows=rows,full=F,long=L,width_short=ref[0],width_long=ref[1],ratio=ref[2],basis='independent Gauss quadrature and SciPy inverse, 0.5 degree scan'))
    moved=copy.deepcopy(ASYM)
    for i in [2,3]:
        for row in moved[i]:row[0]+=15
    F=f(m=(45,90,8));L=f(m=(35,70,6))
    for name,rows in [('same_area_original_covers',ASYM),('same_area_y_inward_15mm',moved)]:
        ref=bending_ref(300,rows,F,L);out.append(dict(id=name,h=300,rows=rows,full=F,long=L,width_short=ref[0],width_long=ref[1],ratio=ref[2],basis='same areas and diameters; only Y row covers change'))
    return out

def build_wall():
    out=[]
    for name,h,H,l0,N,M,NL,ML in [('multi_y_positive',300,3.8,3.1,1000,25,650,12),('multi_y_negative',300,3.8,3.1,1000,-25,650,-12),('zero_eccentricity_both',300,3.6,3.0,800,0,500,0),('thick',450,5.0,4.2,1600,40,1200,20)]:
        rows=ASYM;t=h/1000;ea=max(H/600,t/30,.01);I=t**3/12;Is=sum(a*1e-4*(t/2-cover/1000)**2 for layer in rows[2:] for cover,a,d in layer);effects=[]
        for sustained,n,m in [(False,N,M),(True,NL,ML)]:
            for rev in ([False,True] if m==0 else [False]):
                sign=-1 if rev or m<0 else 1;arm=t/2-rows[2 if sign>0 else 3][0][0]/1000;e=max(abs(m)/n,ea);m0=n*e
                ml=(sign if ML==0 else math.copysign(1,ML))*max(abs(ML),NL*ea)
                phi=1+np.clip((sign*ml+NL*arm)/(m0+n*arm),0,1);delta=np.clip(e/t,.15,1.5)
                D=.15*30e6/(phi*(.3+delta))*(I-Is)+.7*200e6*Is;Ncr=math.pi**2*D/l0**2;assert n<Ncr;eta=1/(1-n/Ncr)
                effects.append(dict(long_term=sustained,reverse=rev,compression_kn_m=n,m0_kn_m_per_m=sign*m0,d_kn_m2=D,ncr_kn_m=Ncr,eta=eta,my_kn_m_per_m=sign*m0*eta))
        out.append(dict(id=name,h=h,height=H,effective=l0,rows=rows,design=f((0,-N,0),(0,M,0)),design_long=f((0,-NL,0),(0,ML,0)),effects=effects))
    # Same section/forces; choose effective length using the analytical Ncr.
    for ratio in [.98,1.02]:
        v=copy.deepcopy(out[0]);v['id']='wall_N_over_Ncr_'+str(ratio)
        critical=v['effects'][0];v['effective']=math.pi*math.sqrt(critical['d_kn_m2']*ratio/critical['compression_kn_m'])
        v['expected_error']=ratio>1
        for e in v['effects']:
            e['ncr_kn_m']=math.pi**2*e['d_kn_m2']/v['effective']**2
            if e['compression_kn_m']<e['ncr_kn_m']:
                e['eta']=1/(1-e['compression_kn_m']/e['ncr_kn_m']);e['my_kn_m_per_m']=e['m0_kn_m_per_m']*e['eta']
            else:e['eta']=None;e['my_kn_m_per_m']=None
        out.append(v)
    return out

def main():
    data={'commit':'4a36d881b92d9223f9dd2845133160d4702dc19e','seed':20261224,'ndm':build_ndm(),'uls':build_uls(),'wall':build_wall(),'sls':build_sls()}
    # Сравниваем с сохранённым набором. Генератор не перезаписывает эталоны.
    expected=json.loads(OUT.read_text(encoding="utf-8"))
    def check(a,b,path):
        if isinstance(a,dict):
            if a.keys()!=b.keys():
                raise ValueError(f"{path}: разные поля")
            for key in a:
                check(a[key],b[key],f"{path}.{key}")
        elif isinstance(a,list):
            if len(a)!=len(b):
                raise ValueError(f"{path}: разная длина")
            for i,(x,y) in enumerate(zip(a,b)):
                check(x,y,f"{path}[{i}]")
        elif isinstance(a,float):
            if not math.isfinite(b) or not math.isclose(a,b,abs_tol=1e-9,rel_tol=1e-9):
                raise ValueError(f"{path}: {a} != {b}")
        elif a!=b:
            raise ValueError(f"{path}: {a} != {b}")
    check(expected,data,"reference")
    print({k:len(data[k]) for k in ['ndm','uls','wall','sls']})
if __name__=='__main__':main()
