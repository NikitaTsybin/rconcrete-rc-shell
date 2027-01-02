"""Проверка и подбор арматуры в Rust. Единицы — мм, кН/м, кН·м/м, см²/м."""
import json
from math import pi
from . import _native

__version__ = _native.__version__


def default_settings():
    """Новая копия параметров расчётного ядра."""
    return json.loads(_native.DEFAULT_SETTINGS)


def _call(op, shell, **params):
    settings = shell.get("settings", {})
    defaults = default_settings()
    for data, allowed in ((settings, defaults),
                          (settings.get("concrete_factors", {}), defaults["concrete_factors"])):
        unknown = set(data) - set(allowed)
        if unknown:
            raise ValueError(f"Неизвестные параметры: {sorted(unknown)}")
    if "demands" in params:
        for d in params["demands"]:
            for key, f in d.items():
                if key != "id" and (not isinstance(f, dict) or set(f) != {"n", "m"}):
                    raise ValueError(f"Для {key} задайте n и m")
    payload = json.dumps(dict(op=op, shell=shell, **params), allow_nan=False)
    return json.loads(_native.calculate(payload))


def design_groups(shell, layers, demands, second_rows=(), *, vertical_deg=90.):
    """Слоистый подбор по прочности. Площади следуют по возрастанию group_ids."""
    return _call("groups", shell, layers=layers, demands=demands, second_rows=second_rows, vertical_deg=vertical_deg)


def check_groups(shell, layers, demands, areas, second_rows=(), *, vertical_deg=90.):
    """Фиксированная раскладка ПС1. При отказе проверьте поле error."""
    if areas is None:
        raise ValueError("Для проверки укажите площади групп")
    return _call("groups", shell, layers=layers, demands=demands,
                 areas=areas, second_rows=second_rows, vertical_deg=vertical_deg)


def design_service(shell, layers, demands, second_rows=(), *, vertical_deg=90.):
    """Подбор ПС1 и добор ПС2 для физических рядов, включая наклонные."""
    return _call("groups", shell, layers=layers, demands=demands, service=True,
                 second_rows=second_rows, vertical_deg=vertical_deg)


def check_service(shell, layers, demands, areas, second_rows=(), *, vertical_deg=90.):
    """Проверка ПС1 и ПС2 заданных площадей без добора."""
    if areas is None:
        raise ValueError("Для проверки укажите площади групп")
    return _call("groups", shell, layers=layers, demands=demands, service=True,
                 areas=areas, second_rows=second_rows, vertical_deg=vertical_deg)


def strength(shell, layers, load, *, long=False):
    """Равновесие для одного состояния и проверка деформаций заданных рядов."""
    if set(load) != {"n", "m"}:
        raise ValueError("Задайте n и m")
    return _call("strength", shell, layers=layers, load=load, long=long)


def resultants(shell, layers, q, *, long=False):
    """Усилия, деформации рядов и аналитические производные ПС1."""
    return _call("resultants", shell, layers=layers, q=q, long=long)


def design_rows(shell, demands, limits, *, method="combined", background=None):
    """Ортогональные ряды. Методы combined, classic, variable, angular, layered."""
    if background is None:
        background = [None] * 4
    return _call("design_rows", shell, demands=demands, limits=limits,
                 method=method, background=background)


def check_rows(shell, demands, rows, *, method="strip"):
    """Расчёт заданной ортогональной раскладки. Методы strip или layered."""
    return _call("check_rows", shell, demands=demands, rows=rows, method=method)


def rotation_cases():
    """100 исходных КЭ с парами РСУ и ожидаемыми площадями при 0° и 45°."""
    return json.loads(_native.ROTATION_CASES)


def rotation_input(element_id, angle=0):
    """Вход для design_groups / check_groups. Тензоры и ряды поворачиваются вместе."""
    if angle not in (0, 45):
        raise ValueError("Контрольный набор поддерживает 0° и 45°")
    case = next((v for v in rotation_cases() if v["id"] == element_id), None)
    if case is None:
        raise KeyError(element_id)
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
