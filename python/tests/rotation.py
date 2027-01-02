"""Регрессия ПС1 по замороженным данным репозитория. Запускается с установленным wheel."""
from math import pi
import json
from pathlib import Path
import sys
import rconcrete_rc_shell as rc

DATA = Path(__file__).resolve().parents[2] / "tests" / "data" / "rotated_uls.json"


def rotation_cases():
    """100 исходных КЭ с парами РСУ и ожидаемыми площадями при 0° и 45°."""
    return json.loads(DATA.read_text(encoding="utf-8-sig"))


def rotation_input(case, angle=0):
    """Вход для design_groups / check_groups. Тензоры и ряды поворачиваются вместе."""
    if angle not in (0, 45):
        raise ValueError("Контрольный набор поддерживает 0° и 45°")
    h = case["h_mm"]
    dia = 20 if h > 1000 else 16

    def area(d, step):
        return pi * d * d / 4 * 10 / step

    base = area(dia, 250)
    shell = dict(thickness_mm=h, settings=dict(
        concrete=5, steel=0, asbx=56, astx=72, asby=88, asty=44,
        diameter_mm=32, minimum_percent=int(base * 100) / (10 * h),
        maximum_percent=10, acrcl=0.3, acrcsh=0.4))
    layers, extra = [], []
    for i, (cover, second) in enumerate(zip((56, 72, 88, 44), (122, 128, 158, 100)), 1):
        d = 32 if i % 2 else 28
        layers.append(dict(id=i, group=i, face="MinusZ" if i % 2 else "PlusZ",
                           angle_deg=angle + (90 if i > 2 else 0), cover_mm=cover,
                           area_cm2=base, diameter_mm=dia))
        extra.append(dict(source_id=i, id=i+4, cover_mm=second, diameter_mm=d,
                          limit_cm2=base+area(d, 125)))

    def tensor(x, y, t):
        if angle == 0:
            return [x, y, t]
        m = (x+y)/2
        return [m-t, m+t, (x-y)/2]

    def forces(v):
        a = [x * 9.80665 for x in v]
        return dict(n=tensor(*(x * (h/1000) for x in a[:3])), m=tensor(*a[3:]))

    loads = [dict(id=i, design=forces(u), design_long=forces(l))
             for i, u, l in case["loads"]]
    return dict(shell=shell, layers=layers, demands=loads, second_rows=extra)


def rotation(i):
    cases = rotation_cases()
    if i != "all":
        cases = [d for d in cases if d["id"] == int(i)]
    if not cases:
        raise ValueError(f"Нет КЭ {i}")
    output = []
    for case in cases:
        num = case["id"]
        a, b = [rotation_input(case, angle) for angle in (0, 45)]
        x, y = [rc.design_groups(**d) for d in (a, b)]
        checks = [rc.check_groups(**d, areas=answer["areas"])
                  for d, answer in ((a, y), (b, x))]
        delta = max(abs(u-v) for u, v in zip(x["areas"], y["areas"]))
        ref = max(abs(u-v) for z, k in [(x, "areas_0"), (y, "areas_45")]
                  for u, v in zip(z["areas"], case[k]))
        ok = (all(c["passed"] for c in checks) and max(delta, ref) <= .001
              and len(x["layers"]) == len(y["layers"]) == case["rows"])
        output.append(dict(id=num, areas_0=x["areas"], areas_45=y["areas"],
                           delta=delta, reference_delta=ref, passed=ok,
                           errors=[c["error"] for c in checks]))
    return dict(passed=all(r["passed"] for r in output), results=output)


if __name__ == "__main__":
    cases = rotation_cases()
    if len(cases) != 100 or sum(len(c["loads"]) for c in cases) != 1297:
        raise ValueError("Неполная контрольная серия")
    result = rotation(sys.argv[1] if len(sys.argv) > 1 else "all")
    print(json.dumps(result, indent=2, allow_nan=False))
    sys.exit(0 if result["passed"] else 1)
