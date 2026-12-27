"""Сверка двух путей нагружения на одинаковых сечениях в обеих моделях."""
import json
import os
from pathlib import Path

os.environ["RC_AUDIT_MODEL"] = "experimental"
import numpy as np
import lay
import ndm
import one
import service


def force(n=0., m=0.):
    return dict(n=[n, 0., 0.], m=[m, 0., 0.])


def case(name, load, area=12., long=None):
    rows = [[[cover, area, 16]] for cover in (40., 40., 50., 50.)]
    return dict(id=name, h=400., concrete=2, steel=0, rows=rows,
                d=force(), dl=force(), s=load, sl=long or load)


def examples():
    yield case("zero", force())
    yield case("clear", force(-300., 5.))
    yield case("compression", force(-1000., 200.), 4.)
    yield case("bending", force(0., 115.))
    yield case("reverse", force(-400., -135.), long=force(-300., -95.))
    yield case("tension", force(700., 0.))
    yield case("before_axial_limit", force(650., 12.))
    yield case("after_axial_limit", force(680., 12.))
    c = case("multiple", dict(n=[-220., -100., 35.], m=[125., 55., 30.]),
             long=dict(n=[-80., -40., 12.], m=[76., 24., 15.]))
    c["rows"][0].append([86., 5., 12])
    c["rows"][3].append([96., 4., 14])
    yield c


def close(actual, expected, tolerance, tag):
    np.testing.assert_allclose(actual, expected, atol=tolerance, rtol=0, equal_nan=False, err_msg=tag)


def check_layered(c, result, path):
    layer = lay.Lay(c, nf=160)
    data = result["service"]
    parts = []
    for key, name in (("s", "cf"), ("sl", "cs")):
        boundary, widths = service.reference(layer, c[key], path)
        parts.append(widths)
        rust = data[name]
        tag = f"{c['id']} {path} {key}"
        if (rust is None) != (boundary is None):
            raise AssertionError(f"{tag}: образование трещины")
        if boundary is not None:
            scale, axial = boundary
            if rust["axial_only"] != axial:
                raise AssertionError(f"{tag}: этап нагружения")
            close(rust["lambda"], scale, 2e-5, tag)
    full, sustained = parts
    long, short = 1.4 * sustained, full + .4 * sustained
    expected = np.stack([full, sustained, long, short], axis=1)
    actual = np.array(data["rows"])[:, 2:]
    close(actual, expected, 1e-4, tag)
    close([data["short"], data["long"]], [short.max(), long.max()], 1e-4, tag)
    return abs(actual - expected).max()


def check_strip(c, result, path):
    ref = ndm.Case(c, path)
    short, long, ratio, bad, *_ = ref.service(c["s"], c["sl"])
    if bad:
        raise AssertionError(f"{c['id']} {path}: не подтверждено равновесие полосы")
    rust = result["cr"]
    if (rust["r"] > 0) != (ratio > 0):
        raise AssertionError(f"{c['id']} {path}: образование трещины")
    close([rust["s"], rust["l"]], [short, long], .001, c["id"])
    close(rust["r"] / max(1, ratio), ratio / max(1, ratio), .001, c["id"])
    if c["id"] == "compression":
        close(long, .397 if path == "fixed" else .298, .001, path)
    return max(abs(rust["s"] - short), abs(rust["l"] - long))


def check_tension_diameter():
    # Сечение 50500055. В одной полосе внутренний ряд Y сжат при S,
    # но растянут при SL. Меняем только его диаметр, сохраняя площадь.
    c = case("tension_diameter", dict(n=[-6828.427, -4716.617, 655.768],
                                   m=[-414.629, -134.233, -259.975]),
             long=dict(n=[-3204.073, -2113.965, 514.121], m=[-392.607, -124.450, -184.990]))
    c.update(concrete=7, rows=[[[60., 20.944, 20]], [[41., 38.013, 22]],
                               [[71., 11.310, 12]], [[73., 10.263, 14], [133., 20.106, 16]]])
    angle = np.deg2rad([41.5])

    def widths(diameter):
        c["rows"][3][1][2] = diameter
        model = ndm.Case(c, "ray")
        full, sustained = [model.cracks(c[key], angle, detail=True) for key in ("s", "sl")]
        assert full["sg"][0, -1] < 0 < sustained["sg"][0, -1]
        return full["w"].max(), sustained["w"].max()

    a, b = widths(6), widths(16)
    close(a[0], b[0], 1e-12, c["id"])
    assert b[1] > a[1], (a, b)


def main():
    check_tension_diameter()
    cases = list(examples())
    peaks = [json.loads(Path(__file__).with_name(f"peak_{idx}.json").read_text())
             for idx in (1100191, 1200808)]
    for path in ("ray", "fixed"):
        for mode, check in (("strip", check_strip), ("lay", check_layered)):
            inputs = cases + (peaks if mode == "strip" and path == "ray" else [])
            results = one.run(inputs, mode, path)
            errors = []
            for c, result in zip(inputs, results, strict=True):
                if c["id"] != result["id"]:
                    raise ValueError("Нарушен порядок ответов")
                errors.append(check(c, result, path))
                if c["id"] == "compression":
                    print(path, mode, "compression", result.get("cr", {}).get("l",
                          result.get("service", {}).get("long")))
            print(path, mode, len(errors), "max |dw|, mm:", max(errors), flush=True)


if __name__ == "__main__":
    main()
