import json,sys,ndm,numpy as np
cs=[json.loads(l) for l in open(sys.argv[1])];rs=[json.loads(l) for l in open(sys.argv[2])];out=open(sys.argv[3],'w')
if not cs or len(cs)!=len(rs) or any(c['id']!=r['id'] for c,r in zip(cs,rs)):
    raise ValueError("Разные наборы сечений и ответов")
for c,r in zip(cs,rs):
    assert c['id']==r['id'];C=ndm.Case(c);o=dict(id=c['id'],mode=c['mode'],kind=c['kind']);lam=[]
    A=[ndm.amplify(c,c[a],c['dl'],q) for a,q in(('d','full'),('dl','long'))]
    if None in A:o['ncr']=1
    else:
        for L,q in zip(A,('full','long')):
            for F in L:
                l,a=C.lam(F,q);bv,v=C.wood(F,q,'v');bc,cl=C.wood(F,q,'c');lam.append((float(l),float(a),q,float(bv),float(v),float(cl)))
        o['lam']=lam
        if c.get('wall'):
            E=[(F['eta'],F['ncr'],F['m'][1]) for L in A for F in L if 'eta' in F];w=r.get('wall') or []
            o['wd']=max([abs(x[0]/y['eta']-1)+abs(x[1]/y['ncr_kn_m']-1)+abs(x[2]-y['my_kn_m_per_m'])/max(1.,abs(x[2])) for x,y in zip(E,w)]+[9*(len(E)!=len(w))])
    s=C.service(c['s'],c['sl']);o['sv']=[float(s[0]),float(s[1]),float(s[2]),bool(s[3]),float(s[4]),float(s[5])]
    o['r']={k:r.get(k) for k in('err','strength','cr','cerr','passed','same','wc','wv','t')}
    out.write(json.dumps(o)+'\n')
