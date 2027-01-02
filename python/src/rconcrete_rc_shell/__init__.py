"""Проверка и подбор арматуры в Rust. Единицы — мм, кН/м, кН·м/м, см²/м."""
import json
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
