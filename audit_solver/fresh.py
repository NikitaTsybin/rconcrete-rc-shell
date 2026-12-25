"""Новая выборка из 24 независимых серий для проверки изменений после 0.5.0."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import os
import re
import subprocess as sp
import sys
import time

from one import EXE

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--jobs', type=int, default=4)
parser.add_argument('--analyze', action='store_true', help='Только проверить сохранённые результаты')
options = parser.parse_args()
os.chdir(Path(__file__).resolve().parent)
out = Path('out/fresh')
out.mkdir(parents=True, exist_ok=True)
os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', RC_AUDIT_MODEL='experimental', RC_AUDIT_PATH='ray', PYTHONUTF8='1')
start = time.monotonic()


def python(script, *args, **kwargs):
    sp.run([sys.executable, script, *args], check=True, **kwargs)


def compare(seed):
    source = out / f'{seed}.input'
    with source.open('w') as stream:
        python('gen.py', str(seed), '100', stdout=stream, env=dict(os.environ, RC_AUDIT_MODEL='archive'))
    cases = [json.loads(s) for s in source.read_bytes().splitlines()]
    assert len(cases) == 100
    data, rust, result = [out / f'{seed}.{ext}' for ext in ('cases.jsonl', 'rust.jsonl', 'cmp.jsonl')]
    with data.open('w') as stream:
        for i, case in enumerate(cases):
            assert case['id'] == seed * 100000 + i
            if case.get('wall') and seed % 2:
                case['eccentricity'] = 'add'
            print(json.dumps(case), file=stream)
    with data.open() as inp, rust.open('w') as dst:
        sp.run([str(EXE), 'strip', 'ray'], stdin=inp, stdout=dst, check=True)
    python('cmp.py', data, rust, result)
    print(seed, 'ok', round(time.monotonic() - start, 1), flush=True)
    return result


def analyze():
    import ndm
    completed = out / 'stable.jsonl'
    summary = dict(angular=0, add=0, minimum=0, unstable=0, max_wall_error=0.)
    with completed.open('w') as stream:
        for seed in range(501, 525):
            def load(key):
                return [json.loads(v) for v in (out / f'{seed}.{key}.jsonl').read_bytes().splitlines()]
            cases, reports = load('cases'), load('cmp')
            assert len(cases) == len(reports) == 100
            for i, (c, item) in enumerate(zip(cases, reports)):
                assert item['id'] == c['id'] == seed * 100000 + i
                if c.get('wall'):
                    summary[c.get('eccentricity', 'minimum')] += 1
                if 'ncr' not in item:
                    print(json.dumps(item), file=stream)
                    summary['angular'] += 1
                    summary['max_wall_error'] = max(item.get('wd', 0.), summary['max_wall_error'])
                    continue
                # Если N >= Ncr, дальнейший расчёт прочности не определён.
                # Сверяем само условие и обе силы до точности диагностики Rust.
                trace = []
                for key, name in [('d', 'full'), ('dl', 'long')]:
                    if ndm.amplify(c, c[key], c['dl'], name, trace=trace) is None:
                        break
                else:
                    raise ValueError(f"Нет подтверждения предела устойчивости {c['id']}")
                duration, branch, n, critical = trace[-1]
                err = item['r']['err'] or ''
                m = re.search(r'Продольный изгиб: N = ([0-9.]+) кН/м, Ncr = ([0-9.]+) кН/м', err)
                if (not m or not n >= critical > 0 or abs(n - float(m[1])) > .00500001
                        or abs(critical - float(m[2])) > .00500001
                        or any((item['r'][key] or {}).get('err') != err for key in ('wc','wv'))):
                    raise ValueError(f"Расхождение потери устойчивости {c['id']} {trace} {err}")
                summary['unstable'] += 1
                print('N>=Ncr', c['id'], duration, branch, n, critical)
    print(summary, flush=True)
    python('ana.py', '--strict', completed)


if __name__ == '__main__':
    if not options.analyze:
        with ThreadPoolExecutor(options.jobs) as pool:
            list(pool.map(compare, range(501, 525)))
    analyze()
