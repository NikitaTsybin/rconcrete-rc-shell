"""Сверка диагностики ПС1 с волоконным интегратором на сохранённых входах."""
import collections
import json
import os
from pathlib import Path
import sys
import numpy as np

if __name__ == "__main__":
    os.environ["RC_AUDIT_MODEL"] = "experimental"
import lay
import one


def verify(section, key, goal, state, factor):
    q = np.array(state["q"]) / 1000
    target = goal * factor
    for nf in (320, 1600, 8000):
        response = section.resp(section.C.M[key], q, tw=lay.fib(nf))
        residual = max(abs(response - target)) / max(1000, max(abs(target)))
        if residual < 1e-6:
            break
    if not residual < 1e-5:
        raise ValueError(f"Невязка {residual} при λ={factor}")
    return max(section.lim(q, n=7200)[:2]), float(residual)


def verify_limit(section, key, goal, limit):
    lo, hi = limit["lambda"], limit["upper_lambda"]
    a, b = limit["lower"], limit["upper"]
    if not (0 < lo <= hi <= 1 and hi - lo <= lo * 1e-8 and
            not a["ce"] and not a["se"] and (b["ce"] or b["se"])):
        raise ValueError("Нет подтверждённых границ")
    below, e1 = verify(section, key, goal, a, lo)
    above, e2 = verify(section, key, goal, b, hi)
    # При столь близких границах разница меньше шага сетки направлений.
    # Проверяем также деформацию вдоль найденного направления напрямую.
    gov = limit["governing"]
    q = np.array(b["q"])
    if gov["material"] == "concrete":
        t = gov["angle"]
        v = np.array([np.cos(t)**2, np.sin(t)**2, np.cos(t)*np.sin(t)])
        x = v @ (q[:3] + gov["face"] * q[3:])
        y = v @ (q[:3] - gov["face"] * q[3:])
        ratio = -x / (3.5 - 1.5 * np.clip(y / x, 0, 1))
    else:
        i = np.flatnonzero(section.C.g == gov["group"])[gov["index"]]
        j = section.ax[i]
        ratio = abs(q[j] + q[j + 3] * section.zt[i]) / 25
    if not (1 - 2e-5 < below <= 1 + 1e-6 and 1 - 2e-5 < above < 1 + 2e-5
            and 1 - 1e-8 < ratio < 1 + 2e-5):
        raise ValueError(f"Предел по деформациям {below}, {above}, {ratio}")
    return max(e1, e2)


def compare(cases, results, original=None):
    counts = collections.Counter()
    worst = 0.
    if original is None:
        original = [None] * len(cases)
    for c, r, old in zip(cases, results, original, strict=True):
        if c["id"] != r["id"] or old and (r["id"] != old["id"] or r["service"] != old["service"]):
            raise ValueError("Порядок записей или результаты ПС2 изменились")
        for key, name in (("full", "d"), ("long", "dl")):
            item = r[key]
            if old and "err" not in old[key]:
                if item != old[key]:
                    raise ValueError(f"Изменено исходное решение {c['id']} {key}")
                counts[key, "unchanged"] += 1
                continue
            if "err" in item:
                raise ValueError(f"{c['id']} {key} {item['err']}")
            section = lay.Lay(c)
            goal = section.goal(c[name])
            try:
                if "limit" in item:
                    diff = verify_limit(section, key, goal, item["limit"])
                    counts[key, item["limit"]["governing"]["material"]] += 1
                else:
                    u, diff = verify(section, key, goal, item, 1.)
                    passed = not (item["ce"] or item["se"])
                    if abs(u - 1) > 1e-5 and (u <= 1) != passed:
                        raise ValueError(f"Расхождение по прочности {u}")
                    counts[key, "pass" if passed else "over"] += 1
            except ValueError as exc:
                raise ValueError(f"{c['id']} {key}: {exc}") from exc
            worst = max(worst, diff)
    print(counts, "max residual", worst)


def read(path):
    return [json.loads(row) for row in Path(path).read_bytes().splitlines()]


if __name__ == "__main__":
    # Для общей серии подаём исходные шесть усилий без усиления My у стен.
    cases = [c for path in sys.argv[1:] for c in read(path)]
    if not cases:
        raise SystemExit("Укажите один или несколько файлов *.cases.jsonl")
    for case in cases:
        case.pop("wall", None)
    compare(cases, one.run(cases, "lay", "fixed"))
