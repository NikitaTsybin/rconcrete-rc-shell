import json,sys,numpy as np,lay,ndm,collections
from ndm import ES
cs=[json.loads(l) for l in open(sys.argv[1])];rs=[json.loads(l) for l in open(sys.argv[2])];cnt=collections.Counter();mx=collections.defaultdict(float)
A=np.array
if not cs or len(cs)!=len(rs) or any(c['id']!=r['id'] for c,r in zip(cs,rs)):
    raise ValueError("Разные наборы сечений и ответов")
for c,r in zip(cs,rs):
    L=lay.Lay(c,nf=60);C=L.C;tw=lay.fib(3000)
    if 'err' in r:print('ERR',c['id'],r['err']);continue
    def chk(q,g,kind,tag):
        q=A(q)/1e3;f=L.resp(C.M[kind],q,tw=tw);e=np.abs(f-g).max()/max(1e3,np.abs(g).max());mx['eq '+tag]=max(mx['eq '+tag],e)
        if e>1e-5:print('EQ',c['id'],tag,e)
        return q
    for tag,F,kind,de in(('full','d','full',c['df']),('long','dl','long',c['de'])):
        g=L.goal(c[F]);x=r[tag];own=L.ok(kind,g,None);good=own is not None and own[1]<=1
        if 'err' in x:
            cnt[tag+' noconv / '+('EXISTS' if good else 'none')]+=1
            if good:print('NOCONV',c['id'],tag,c['kind'],'de',de,'own util',own[1])
            continue
        q=chk(x['q'],g,kind,tag);u=L.lim(q);rp=not(x['ce'] or x['se'])
        if (max(u[0],u[1])<=1)!=rp and abs(max(u[0],u[1])-1)>1e-5:print('LIM',c['id'],tag,u[:2],x['ce'],x['se']);cnt['LIM MISMATCH']+=1
        cnt[tag+(' pass' if rp else ' over')+'/ own '+('pass' if good else 'fail')]+=1
        if rp!=good:print('STR',c['id'],tag,c['kind'],'de',de,'rust u',u[:2],'own',own and own[1])
    v=r['service']
    res=[]
    for F in('s','sl'):
        g=L.goal(c[F]);p=L.ok('pre',g,None);un=None
        if p: un=L.lim(p[0],True)[0]
        a=L.ok('ser',g,None);res.append((un,a and a[1]))
    if 'err' in v:
        ex=all((x[0] is not None and x[0]<1) or (x[1] is not None and x[1]<=1) for x in res)
        cnt['service err / '+('EXISTS' if ex else 'none')]+=1
        if ex:print('SERR',c['id'],c['kind'],v['err'],res)
        continue
    cnt['service ok']+=1;wd=[]
    for F,ap,ck,un in(('s','full','cf',res[0][0]),('sl','sus','cs',res[1][0])):
        g=L.goal(c[F]);k=v[ck];w=np.zeros(len(C.A));wd.append(w)
        if k is None:
            q=chk(v[ap]['q'],g,'pre',ck+' unc')
            if L.lim(q,True)[0]>1+1e-6:print('UNC',c['id'],F,L.lim(q,True)[0])
            cnt['uncracked']+=1;continue
        cnt['cracked']+=1
        l=k['lambda'];qb=chk(k['before']['q'],g*l,'pre','before');ub=L.lim(qb,True)[0]
        if abs(ub-1)>1e-4:print('ONSET',c['id'],F,'limit util at onset',ub,'lambda',l)
        if un is not None and un<1-1e-6:print('FALSECRACK',c['id'],un,l)
        qa=chk(k['after']['q'],g*l,'ser','after');qp=chk(v[ap]['q'],g,'ser','applied')
        hh=L.h;m=C.M['ser'];eb,rt=m.eb,C.M['pre'].rt
        for gr in range(4):
            I=np.where(C.g==gr)[0];j=gr//2;ep=qp[j]+L.zt[I]*qp[j+3];ea=qa[j]+L.zt[I]*qa[j+3];T=ep>0
            if not T.any():continue
            At=C.A[I][T].sum();d=At/(C.A[I][T]/C.D[I][T]).sum()
            hi=qb[j]+abs(qb[j+3]);lo=qb[j]-abs(qb[j+3]);xt=hh if lo>=0 else 0 if hi<=0 else hh*hi/(hi-lo)
            for ii,x,y in zip(I,ep,ea):
                s=float(m.ss(x));sc=float(m.ss(y))
                if s<=0:continue
                ht=min(max(xt,2*C.cov[ii]),hh/2);ls=np.clip(500*ht/At*d,max(10*d,100),min(40*d,400))
                w[ii]=.5*(1+.2*np.clip(1+(qp[j]-abs(qp[j+3]))/(.6*rt/eb),0,1))*np.clip(1-.8*max(sc,0)/s,.2,1)*s/ES*ls
    lg=1.4*wd[1].max();sh=(wd[0]+.4*wd[1]).max();mx['width']=max(mx['width'],abs(lg-v['long']),abs(sh-v['short']))
    if max(abs(lg-v['long']),abs(sh-v['short']))>1e-4:print('W',c['id'],lg,v['long'],sh,v['short'])
print(len(cs),*sorted(cnt.items()),sep='\n');print(dict(mx))
