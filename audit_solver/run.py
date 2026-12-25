"""python run.py strip --seeds 11 12 --n 1200 --jobs 8     полосы: прочность, Вуд, трещины, стены
python run.py layered --seeds 31 --n 100                  слоистая модель
python run.py design --seeds 11 --n 200                   независимая проверка результата design()"""
import os,argparse,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from one import EXE
H=Path(__file__).resolve().parent;O=H/'out'
p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('mode',choices=['strip','layered','design']);p.add_argument('--seeds',type=int,nargs='+',default=[11])
p.add_argument('--n',type=int,default=60);p.add_argument('--jobs',type=int,default=2)
p.add_argument('--model',choices=['archive','experimental'],default='archive')
p.add_argument('--path',choices=['ray','fixed'],default='ray')
p.add_argument('--strict',action='store_true',help='Завершить сравнение полос с ошибкой при расхождении')
a=p.parse_args()
if a.strict and a.mode!='strip':
    p.error('--strict поддерживается для strip')
if a.n<=0 or a.jobs<=0 or len(set(a.seeds))!=len(a.seeds):
    p.error("Проверьте число сечений, число потоков и уникальность зёрен")
O=O/(a.model+('-fixed' if a.path=='fixed' else ''))
print("Crack path:",a.path,flush=True)
print("Python model:",a.model,flush=True)

if not EXE.exists():sys.exit(f'Нет {EXE}. Сначала: cargo build --release --locked --example audit_cases')
O.mkdir(parents=True,exist_ok=True)
def py(*x,out=None):
    f=open(out,'w',encoding='utf-8') if out else None
    env=dict(os.environ, PYTHONUTF8='1', RC_AUDIT_PATH='ray' if x[0] in ('gen.py','genl.py') else a.path, RC_AUDIT_MODEL='archive' if x[0] in ('gen.py','genl.py') else a.model)
    try:
        subprocess.run([sys.executable,*map(str,x)],cwd=H,stdout=f,check=True,env=env)
    finally:
        if f: f.close()
def drv(mode,i,o):
    with open(i,encoding='utf-8') as f,open(o,'w',encoding='utf-8') as g:subprocess.run([str(EXE),mode,a.path],stdin=f,stdout=g,check=True)
def job(s):
    b=O/f'{a.mode}_{s}_{a.n}';c,r,o=(Path(f'{b}.{x}.jsonl') for x in('cases','rust','cmp'))
    py('genl.py' if a.mode=='layered' else 'gen.py',s,a.n,out=c)
    if len(c.read_bytes().splitlines())!=a.n:
        raise ValueError(f"Генератор не выдал {a.n} сечений для зерна {s}")
    if a.mode=='strip':drv('strip',c,r);py('cmp.py',c,r,o)
    if a.mode=='layered':drv('lay',c,r)
    return c,r,o
with ThreadPoolExecutor(a.jobs) as e:R=list(e.map(job,a.seeds))
sys.stdout.flush()
if a.mode=='strip':py('ana.py',*(['--strict'] if a.strict else []),*[x[2] for x in R])
for c,r,_ in R:
    if a.mode=='layered':py('cmpl.py',c,r)
    if a.mode=='design':py('desg.py',c,a.n)
