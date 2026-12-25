import json,sys,collections
import numpy as np
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('files',nargs='+')
parser.add_argument('--strict', action='store_true')
args=parser.parse_args()
O=[json.loads(l) for f in args.files for l in open(f,encoding='utf-8')]
if not O or len(set(o['id'] for o in O))!=len(O):
    raise ValueError("Пустая выборка или повторяющиеся номера сечений")
errors=[]
def mismatch(o,reason):
    errors.append((o['id'],reason))

print('cases',len(O),collections.Counter(o['mode'] for o in O))
cnt=collections.Counter();mar=[];cr=[];same=collections.Counter()
for o in O:
    r=o['r'];same[r['same']]+=1
    if r['same'] is False:
        mismatch(o,'разные ответы однорядного и многорядного API')
    if 'ncr' in o or r['err']:
        mismatch(o,'расчёт не завершён')
        cnt['ncr/err agree' if ('ncr' in o)and r['err'] else 'NCR MISMATCH']+=1
        if not(('ncr' in o)and r['err']):print('NCR',o['id'],r['err'],o.get('lam'))
        continue
    if 'wd' in o and not (0<=o['wd']<=1e-9):
        mismatch(o,'стена')
    if not o['lam'] or not all(np.isfinite(x[0]) for x in o['lam']):
        mismatch(o,'некорректная граница прочности')
    if 'wd' in o:cnt['wall']+=1;cnt['WALLDIFF']+=o['wd']>1e-9
    l=min(o['lam'],key=lambda x:x[0]);ok=l[0]>=1;mar.append(l[0]-1)
    rok=r['strength'] is None
    cnt['strength '+('ok' if ok else 'fail')+'/rust '+('ok' if rok else 'fail')]+=1
    if ok!=rok:mismatch(o,'Капра–Мори');print('STR',o['id'],o['mode'],o['kind'],'lam',l,'rust',r['strength'])
    for n,i,j in(('wv',4,3),('wc',5,3)):
        v=min(min(x[i],x[3]) for x in o['lam']);w=r[n]
        if w and 'err' in w:mismatch(o,n);cnt[n+'err']+=1;continue
        wok=(w is None) or w['ok'];cnt[n+(' ok' if v>=1 else ' fail')+'/rust '+('ok' if wok else 'fail')]+=1
        if np.isnan(v):mismatch(o,n)
        if wok!=(v>=1):mismatch(o,n);print(n,o['id'],o['mode'],o['kind'],[ (x[2],x[3],x[i]) for x in o['lam']],w)
    s=o['sv'];c=r['cr']
    if c is None or s[3] or r['cerr']:
        mismatch(o,'нет подтверждённого решения по трещинам')
    if c is None:
        cnt['crack err / mine bad=%s'%s[3]]+=1
        if not s[3]:print('CERR',o['id'],o['kind'],s,r['cerr'])
        continue
    if s[3]:cnt['MINE BAD, rust ok']+=1;print('MB',o['id'],o['kind'],s,c)
    d=[c['s']-s[0],c['l']-s[1],(c['r']-s[2])/max(1,s[2])];cr.append(d)
    if (s[0]>.4 or s[1]>.3)!=(c['s']>.4 or c['l']>.3):
        mismatch(o,'разные решения при ограничениях 0,4 и 0,3 мм')
    if not np.isfinite(d).all() or max(map(abs,d))>1e-3 or (s[2]>0)!=(c['r']>0):
        mismatch(o,'раскрытие или образование трещины')
    if s[2]==0 and c['r']==0:cnt['uncracked both']+=1;continue
    if (s[2]>0)!=(c['r']>0):cnt['ONSET MISMATCH']+=1;print('ON',o['id'],o['kind'],s,c)
    elif max(abs(d[0]),abs(d[1]))>1e-3 or abs(d[2])>1e-3:cnt['WIDTH DIFF']+=1;print('W',o['id'],o['kind'],s,c)
for k,v in sorted(cnt.items()):print(k,v)
print('same',same)
cr=np.array(cr)
if len(cr):print('width diff quantiles short',np.quantile(cr[:,0],[0,.01,.5,.99,1]),'long',np.quantile(cr[:,1],[0,.01,.5,.99,1]),'ratio',np.quantile(cr[:,2],[0,.01,.5,.99,1]))
mar=np.array(mar)
if len(mar):print('margins |.|<3.1%:',(abs(mar)<.031).sum(),'<1%',(abs(mar)<.01).sum(),'<.2%',(abs(mar)<.002).sum(),'min',abs(mar).min())
t=[o['r']['t'] for o in O if o['r']['t']]
if t:print('rust t max/median',max(t),np.median(t))

if errors:
    print("Замечаний:",len(errors),errors[:20])
    if args.strict:sys.exit(1)
