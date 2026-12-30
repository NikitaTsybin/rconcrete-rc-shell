"""Запуск после установки wheel. Понадобится только Python и rconcrete-rc-shell."""
from math import sqrt
import rconcrete_rc_shell as rc


def orthogonal_plate():
    """Обычная плита. Сравнение двух вариантов подбора по ПС1 и ПС2."""
    shell = dict(thickness_mm=200, settings=dict(concrete=2, steel=0))
    # Сочетание для демонстрации. Моменты заданы в кН·м/м.
    def load(mx):
        return dict(n=[0, 0, 0], m=[mx, 0.65 * mx, 0.15 * mx])

    demands = [dict(id=1, design=load(60), design_long=load(42),
                    normative=load(51), normative_long=load(36))]
    # Вместимость каждого из четырёх рядов в см²/м. Порядок X−, X+, Y−, Y+.
    limits = [[dict(cover_mm=a, area_cm2=40, diameter_mm=14)]
              for a in [35, 45, 45, 35]]
    for method, mode in [("combined", "strip"), ("layered", "layered")]:
        result = rc.design_rows(shell, demands, limits, method=method)
        check = rc.check_rows(shell, demands, result["rows"], method=mode)
        if not check["passed"]:
            raise RuntimeError(check)
        values = [sum(row["area_cm2"] for row in group) for group in result["rows"]]
        cracks = check["cracks"] if mode == "strip" else check["checks"][0]
        print(f"Плита {method}. Площади X низ, X верх, Y низ, Y верх, см²/м",
              [round(v, 5) for v in values])
        print(f"Раскрытие длительное {cracks['long_mm']:.5f} мм, "
              f"кратковременное {cracks['short_mm']:.5f} мм")


def skew_plate():
    """Две симметричные сетки с дополнительными рядами под 30°."""
    shell = {"thickness_mm": 300, "settings": {"concrete": 2, "steel": 0}}  # В25, А500
    layers = []
    for group, angle, cover in [(1, 0, 50), (2, 90, 70), (3, 30, 90)]:
        for face in ["MinusZ", "PlusZ"]:
            layers.append(dict(
                id=len(layers) + 1, group=group, face=face,
                cover_mm=cover, angle_deg=angle, diameter_mm=16,
                area_cm2=3., max_area_cm2=40.,
            ))
    # В каждом тензоре сначала X и Y, затем XY. Моменты равны нулю.
    demands = [dict(
        id=1,
        design=dict(n=[1120., 720., 240. * sqrt(3.)], m=[0., 0., 0.]),
        design_long=dict(n=[672., 432., 144. * sqrt(3.)], m=[0., 0., 0.]),
    )]
    return dict(shell=shell, layers=layers, demands=demands)


def diagonal_plate():
    """Контрпример N-09. Проверяем заданные 50/5 и подбираем заново от 3/3."""
    shell = {"thickness_mm": 200, "settings": {"concrete": 2, "steel": 0}}
    layers = [
        dict(id=i, group=1 if i <= 2 else 2, face="MinusZ" if i % 2 else "PlusZ",
             angle_deg=45 if i <= 2 else 135, cover_mm=35, diameter_mm=20, area_cm2=3.)
        for i in range(1, 5)
    ]
    demands = [dict(
        id=1,
        design=dict(n=[2200., 2200., 1800.], m=[0., 0., 0.]),
        design_long=dict(n=[0., 0., 0.], m=[0., 0., 0.]),
    )]
    data = dict(shell=shell, layers=layers, demands=demands)
    fixed = rc.check_groups(**data, areas=[50., 5.])
    if not fixed["passed"]:
        raise RuntimeError(fixed["error"])
    # Для прямой задачи передаём уже заполненные физические ряды.
    forces = rc.resultants(shell, fixed["layers"], [2., 2., 0., 0., 0., 0.])
    print("N-09. Внутренние усилия, кН/м", [round(x, 6) for x in forces["n"]])
    return data


def solve(title, data):
    print("\n" + title)
    result = rc.design_groups(**data)
    report = rc.check_groups(**data, areas=result["areas"])
    if not report["passed"]:
        raise RuntimeError(report["error"])
    for group, area in zip(result["group_ids"], result["areas"]):
        print(f"Группа {group}  {area:.6f} см²/м")
    for row in result["layers"]:
        print(f"  Ряд {row['id']}  {row['face']}  {row['angle_deg']:g}°  "
              f"a={row['cover_mm']:g} мм  A={row['area_cm2']:.6f} см²/м")
    print(f"Всего {result['total_cm2']:.6f} см²/м. Проверка ПС1 пройдена.")
    return result


if __name__ == "__main__":
    print("Версия", rc.__version__)
    orthogonal_plate()
    solve("Поворот на 45° и 135°", diagonal_plate())
    solve("Группы 0°, 90°, 30°", skew_plate())
    # Расчётные усилия и поворот по данным из wheel. Исходная схема не нужна.
    a = rc.rotation_input(9917, 0)
    b = rc.rotation_input(9917, 45)
    x = solve("КЭ 9917, ориентация 0°", a)
    y = solve("КЭ 9917, ориентация 45°", b)
    for data, areas in [(a, y["areas"]), (b, x["areas"])]:
        check = rc.check_groups(**data, areas=areas)
        if not check["passed"]:
            raise RuntimeError(check["error"])
    difference = max(abs(u-v) for u, v in zip(x["areas"], y["areas"]))
    print(f"Взаимные проверки пройдены. Максимальная разница {difference:.9g} см²/м")
    if difference > 0.001:
        raise RuntimeError("Разница между ориентациями выше допуска")
