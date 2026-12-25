"""Запуск драйвера библиотеки: список сечений -> список ответов."""
import json,os,subprocess
from pathlib import Path
_e='.exe' if os.name=='nt' else ''
EXE=Path(os.environ.get('CARGO_TARGET_DIR',Path(__file__).resolve().parent.parent/'target')).resolve()/'release'/'examples'/('audit_cases'+_e)
def run(cs,mode='strip',path=None):
    for i,c in enumerate(cs):c.setdefault('id',i)
    o=subprocess.run([str(EXE),mode,path or os.environ.get('RC_AUDIT_PATH','ray')],input='\n'.join(map(json.dumps,cs)),text=True,encoding="utf-8",capture_output=True,check=True)
    return [json.loads(l) for l in o.stdout.splitlines()]
