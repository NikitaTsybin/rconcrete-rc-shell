"""ПС1 и ПС2 для плиты и стены. Запуск после установки wheel.

python service_demo.py
python service_demo.py --export input
python -m rconcrete_rc_shell design-service input/plate.json
"""
import argparse
import json
from pathlib import Path

import rconcrete_rc_shell as rc


def plate():
    """Плита с дополнительным направлением 30° и вторыми рядами по X."""
    shell = dict(thickness_mm=250, settings=dict(
        concrete=2, steel=0, minimum_percent=0.1, maximum_percent=5,
        acrcl=0.2, acrcsh=0.3))
    # По одной переменной на ряд X и Y. Два ряда 30° оставляем фиксированными.
    layers = []
    for i, (angle, cover) in enumerate([(0, 35), (90, 51), (30, 67)]):
        for j, face in enumerate(("MinusZ", "PlusZ")):
            row_id = 2*i+j+1
            layers.append(dict(id=row_id, group=row_id if i < 2 else None,
                               face=face, cover_mm=cover, angle_deg=angle,
                               diameter_mm=16, area_cm2=3.0))
    second_rows = [dict(source_id=i, limit_cm2=10, id=i+6, cover_mm=86,
                        diameter_mm=16) for i in (1, 2)]

    def load(mx):
        return dict(n=[0, 0, 0], m=[mx, 0.6*mx, 0.15*mx])

    demands = [dict(id=101, design=load(95), design_long=load(65),
                    normative=load(82), normative_long=load(60)),
               dict(id=102, design=load(-50), design_long=load(-30),
                    normative=load(-42), normative_long=load(-25))]
    return dict(shell=shell, layers=layers, demands=demands, second_rows=second_rows)


def wall():
    """Стена 3,6 м. Грани связаны по X и по Y, ось Y направлена вверх."""
    shell = dict(thickness_mm=300, wall=dict(height_m=3.6, effective_m=1.44),
                 settings=dict(concrete=5, steel=0, minimum_percent=0.1,
                               concrete_factors=dict(gamma_b3=0.85),
                               acrcl=0.3, acrcsh=0.4))
    layers = [dict(id=2*i+j+1, group=i+1, face=face, angle_deg=angle,
                   cover_mm=40+20*i, diameter_mm=16, area_cm2=3)
              for i, angle in enumerate([0, 90])
              for j, face in enumerate(["MinusZ", "PlusZ"])]

    def load(k):
        return dict(n=[20*k, -850*k, 60*k], m=[30*k, 85*k, 5*k])

    demands = [dict(id=201, design=load(1), design_long=load(0.7),
                    normative=load(0.85), normative_long=load(0.6))]
    return dict(shell=shell, layers=layers, demands=demands, vertical_deg=90)


def solve(name, data, export=None):
    answer = rc.design_service(**data)
    checked = rc.check_service(**data, areas=answer["areas"])
    if not checked["passed"]:
        raise RuntimeError(checked)
    print(f"\n{name}  {checked['total_cm2']:.3f} см²/м по всем рядам")
    for group, a, b in zip(answer["group_ids"], answer["strength_areas"], answer["areas"]):
        print(f"Группа {group}  ПС1 {a:.3f}  добор {b-a:.3f}  итог {b:.3f} см²/м")
    for row in checked["layers"]:
        print(f"Ряд {row['id']}  {row['face']}  {row['angle_deg']:g}°  "
              f"a={row['cover_mm']:g} мм  A={row['area_cm2']:.3f} см²/м")
    c = checked["service"]
    for i, (field, title) in enumerate([("long_mm", "Длительное"),
                                        ("short_mm", "Непродолжительное")]):
        print(f"{title} раскрытие {c[field]:.5f} мм, РСУ {c['combination_ids'][i]}, "
              f"грань {c['faces'][i]}, угол нормали {c['angles_deg'][i]}")
    if export is not None:
        export.mkdir(exist_ok=True, parents=True)
        for suffix, obj in [("", data), ("_check", dict(data, areas=answer["areas"])),
                            ("_result", answer)]:
            (export / f"{name}{suffix}.json").write_text(
                json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="Каталог для записи входных данных и результата")
    folder = parser.parse_args().export
    print("rconcrete-rc-shell", rc.__version__)
    solve("plate", plate(), folder)
    solve("wall", wall(), folder)
