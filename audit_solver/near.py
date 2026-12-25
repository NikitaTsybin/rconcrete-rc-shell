import json,sys,ndm,numpy as np
from one import run
ndm.NB=1500;rng=np.random.default_rng(5);cs=[json.loads(l) for l in open(sys.argv[1])]
cs=[c for c in cs if not c.get('wall')][:int(sys.argv[2])];T=[];mul=lambda F,k:dict(n=[x*k for x in F['n']],m=[x*k for x in F['m']])
Z=dict(n=[0.,0,0],m=[0.,0,0]);tag=[]
for c in cs:
    if rng.random()<.4: # extreme anisotropy
        for g in range(4):
            for b in c['rows'][g]:b[1]*=(.15 if g<2 else 2.)
    C=ndm.Case(c)
    for F,k in(('d','full'),('dl','long')):
        l,a=C.lam(c[F],k,n=360)
        for de in(-1e-3,-1e-4,-1e-5,1e-5,1e-4,1e-3):
            x=dict(c);x['d']=x['dl']=x['s']=x['sl']=Z;x[F]=mul(c[F],l*(1+de));T.append(x);tag.append((c['id'],F,de,l,a,c['kind']))
R=run(T);import collections;cnt=collections.Counter()
for t,r in zip(tag,R):
    ok=r['strength'] is None;cnt[(t[2],'pass' if ok else 'fail')]+=1
    if ok!=(t[2]<0):print(t,r['strength'],r.get('err'))
print(sorted(cnt.items()))
