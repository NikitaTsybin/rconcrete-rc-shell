import numpy as np,json,sys,ndm
ndm.NB=100
seed=int(sys.argv[1]);N=int(sys.argv[2]);rng=np.random.default_rng(seed)
ds=[8,10,12,14,16,18,20,22,25,28,32]
def sec():
    h=float(rng.choice([160,180,200,220,250,300,350,400,500,600,800,1000,1200]))
    c=dict(h=h,concrete=int(rng.integers(1,8)),steel=int(rng.random()<.1));R=[]
    hi={160:14,180:16,200:16,220:18,250:20,300:25}.get(int(h),32)
    dd=[d for d in ds if d<=hi and d>=(8 if h<400 else 12)]
    for g in range(4):
        d=int(rng.choice(dd));cov=float(rng.choice([25,30,40,50]) if h>200 else rng.choice([20,25,30]))+d/2+(0 if g<2 else 1)*rng.choice([12,16,20] if h<300 else [16,25,32])
        r=[[cov,float(np.pi*d*d/4/rng.choice([100,150,200,250])*10),d]]
        while rng.random()<.35 and r[-1][0]+90<h/2 and len(r)<3:
            d=int(rng.choice(dd));r.append([r[-1][0]+float(rng.choice([40,60,80])),float(np.pi*d*d/4/rng.choice([100,150,200])*10),d])
        R.append(r)
    if rng.random()<.2:
        R=[[[a[0][0],a[0][1],R[0][0][2]]] for a in R]
    c['rows']=R;return c
def tens(h,kind,c):
    ab=np.mean([sum(x[1] for x in r) for r in c['rows']])*100*435/1e3 # kN per face
    nc=ndm.CON[c['concrete']][0]*h;s=ab*h*.4e-3*2
    n=rng.normal(0,1,3)*rng.choice([.1,.5,1.])*ab*2;m=rng.normal(0,1,3)*s*rng.choice([.2,1.,1.])
    if kind=='nm0':m=m*0
    if kind=='nn0':n=n*0
    if kind=='msm':m=m*10.**rng.uniform(-6,-2)
    if kind=='nsm':n=n*10.**rng.uniform(-6,-2)
    if kind=='tens':n=np.array([abs(n[0])+ab,abs(n[1])+ab,n[2]*.3]);m=m*.1
    if kind=='comp':n=-np.array([rng.uniform(.3,1),rng.uniform(.3,1),0])*nc;n[2]=rng.normal(0,.15)*nc;m=m*rng.choice([.1,1,2])
    if kind=='sign':n=np.array([1,-1,rng.normal()*.5])*abs(n);
    if kind=='notw':n[2]=m[2]=0
    if kind=='ypred':n[:]=[n[0]*1e-3,-rng.uniform(.2,1)*nc,n[2]*.1];
    if kind=='wall':n=np.array([-rng.uniform(0,.15),-rng.uniform(.05,.7),rng.normal(0,.05)])*nc;m=np.array([.2,1,.2])*rng.normal(0,1,3)*nc*h*1e-3*rng.choice([0,.02,.1]);
    return dict(n=[float(x) for x in n],m=[float(x) for x in m])
mul=lambda F,k:dict(n=[x*k for x in F['n']],m=[x*k for x in F['m']])
FINE=True
def util(C,c,d,dl):
    r=0
    for F,k in((d,'full'),(dl,'long')):
        A=ndm.amplify(c,F,dl,k)
        if A is None:return 99.
        for a in A:r=max(r,1/C.lam(a,k,n=90,refine=FINE)[0])
    return r
def wutil(C,d,dl,rule):
    lo,hi=0,8.
    f=lambda k:all(min(C.wood(mul(F,k),q,rule))>=1 for F,q in((d,'full'),(dl,'long')))
    for _ in range(26):
        m=(lo+hi)/2
        if f(m):lo=m
        else:hi=m
    return lo
kinds=['gen']*6+['nm0','nn0','msm','nsm','tens','comp','comp','sign','notw','ypred']
for i in range(N):
    c=sec();mode=rng.choice(['str','str','str','wood','rand','wall']);k=str(rng.choice(kinds))
    if mode=='wall':k='wall'
    d=tens(c['h'],k,c);r=rng.uniform(.5,1.)
    if rng.random()<.5:dl=mul(d,r)
    else:
        p=rng.uniform(.4,1.05,6) if rng.random()<.8 else rng.uniform(-.3,1,6)
        dl=dict(n=[x*y for x,y in zip(d['n'],p)],m=[x*y for x,y in zip(d['m'],p[3:])])
    if mode=='wall':c['wall']=[float(rng.choice([2.7,3.3,4.2,6,9])),0.];c['wall'][1]=float(c['wall'][0]*rng.choice([.5,.7,.8,1,2]))
    C=ndm.Case(c);de=10.**rng.uniform(-3,np.log10(.03))*rng.choice([-1,1])
    if mode=='str':s=(1+de)/util(C,c,d,dl)
    elif mode=='wood':
        rule=str(rng.choice(['v','c']));k+='/'+rule;s=(1+de)*wutil(C,d,dl,rule)
    elif mode=='rand':s=rng.uniform(.3,1.2)/util(C,c,d,dl)
    else:
        lo,hi=0,20.
        FINE=False
        for _ in range(18):
            q=(lo+hi)/2
            if util(C,c,mul(d,q),mul(dl,q))<1:lo=q
            else:hi=q
        FINE=True;s=lo*(1+de)
    d=mul(d,s);dl=mul(dl,s);g=rng.uniform(1.1,1.4)
    c.update(id=seed*100000+i,mode=str(mode),kind=k,de=float(de),d=d,dl=dl,s=mul(d,1/g),sl=mul(dl,1/g*rng.uniform(.9,1.)))
    print(json.dumps(c),flush=True)
