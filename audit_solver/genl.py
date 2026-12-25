import sys,json;args=sys.argv[:];sys.argv=['x',args[1],'0']
exec(open('gen.py').read())
import lay
import os
kinds=os.environ.get('KINDS',' '.join(kinds)).split();INN='KINDS' in os.environ
seed=int(args[1]);rng=np.random.default_rng(seed+7777);i=0
while i<int(args[2]):
    c=sec();k=str(rng.choice(kinds));d=tens(c['h'],k,c);p=rng.uniform(.4,1.05,6)
    if rng.random()<.5:p[:]=p[0]
    dl=dict(n=[x*y for x,y in zip(d['n'],p)],m=[x*y for x,y in zip(d['m'],p[3:])])
    L=lay.Lay(c);out=[]
    for F,q in((d,'full'),(dl,'long')):
        g=L.goal(F);hi=1.3/ (1/L.C.lam(F,q)[0]);cp=L.cap(q,g*hi,1.,14)*hi
        de=10.**rng.uniform(-2.7,-1.3)*rng.choice([-1,1]) if rng.random()<.6 and not INN else rng.uniform(-.8,-.05)
        out.append((mul(F,cp*(1+de)),cp,float(de)))
    if out[0][1]==0 or out[1][1]==0:print('zero cap',k,file=sys.stderr);continue
    g=rng.uniform(1.15,1.4);d,dl=out[0][0],out[1][0]
    c.update(id=seed*100000+i,mode='lay',kind=k,d=d,dl=dl,cf=out[0][1],cl=out[1][1],df=out[0][2],de=out[1][2],s=mul(d,1/g),sl=mul(d,rng.uniform(.5,.95)/g))
    print(json.dumps(c),flush=True);i+=1
