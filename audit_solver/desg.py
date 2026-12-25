"""design(): independent check of the returned layout. usage: desg.py cases.jsonl N"""
import json,sys,ndm,numpy as np,collections
from one import run
cs=[json.loads(l) for l in open(sys.argv[1])][:int(sys.argv[2])];rs=run(cs,'design');cnt=collections.Counter();mx=[0,0];tm=[]
if not cs or len(cs)!=len(rs) or any(c['id']!=r['id'] for c,r in zip(cs,rs)):
    raise ValueError("Разные наборы сечений и ответов")
for c,r in zip(cs,rs):
    tm.append(r['t'])
    if 'err' in r:cnt['err '+r['err'][:60]]+=1;continue
    c=dict(c);c['rows']=[[[c['rows'][g][0][0],r['areas'][g],r['dia']]] for g in range(4)];C=ndm.Case(c);A=[ndm.amplify(c,c[a],c['dl'],q) for a,q in(('d','full'),('dl','long'))]
    if None in A:cnt['NCR!']+=1;print('NCR',c['id']);continue
    l=min(C.lam(F,q)[0] for L,q in zip(A,('full','long')) for F in L);w=min(min(C.wood(F,q,'v')) for L,q in zip(A,('full','long')) for F in L)
    s=C.service(c['s'],c['sl']);u=max(s[0]/.4,s[1]/.3)
    cnt['ok']+=1;mx=[max(mx[0],1/l,1/w),max(mx[1],u)]
    if l<1-1e-5 or w<1-1e-5 or u>1.0002 or s[3]:print('BAD',c['id'],l,w,u,s,r['areas']);cnt['BAD']+=1
print(cnt,'max strength util, crack util',mx,'time max/median',max(tm),np.median(tm))
