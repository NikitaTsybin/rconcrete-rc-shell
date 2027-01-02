"""Диагностика одного сечения по ПС1. Из корня: python audit_solver/section_3100002.py"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, root
import lay
import one

HERE = Path(__file__).resolve().parent
CASE = json.loads((HERE / "section_3100002.json").read_text())
MODES = (("full", "d"), ("long", "dl"))


def legacy(case, nf=24):
    """Воспроизводим отчёт 0.6.6 с полным вытеснением бетона в обеих моделях."""
    return lay.Lay(case, nf=nf, full=True)


def face(q, side):
    x, y, shear = q[:3] + side * q[3:]
    angle = .5 * np.arctan2(-shear, y - x)
    radius = np.hypot(x - y, shear)
    return (x + y - radius) / 2, (x + y + radius) / 2, np.degrees(angle) % 180


def bars(section, q):
    return q[section.ax] + section.zt * q[section.ax + 3]


def rust(points):
    inputs = []
    for i, factors in enumerate(points):
        case = dict(CASE, id=i)
        for (_, k), f in zip(MODES, factors):
            case[k] = {key: (np.array(value) * f).tolist() for key, value in CASE[k].items()}
        inputs.append(case)
    results = one.run(inputs, "lay-full")
    assert [r["id"] for r in results] == list(range(len(points)))
    return [[r[k] for k, _ in MODES] for r in results]


def brackets():
    # Ищем переход между двумя сошедшимися состояниями. Отказ решателя
    # нельзя использовать как свидетельство превышения деформации.
    lower, upper = np.full(2, .98), np.full(2, .992)
    left, right = rust([lower, upper])
    for a, b in zip(left, right):
        assert not a["ce"] and not a["se"] and b["ce"]
    for _ in range(26):
        mid = (lower + upper) / 2
        for j, state in enumerate(rust([mid])[0]):
            if "err" in state:
                raise RuntimeError("Не удалось ограничить переход по деформациям")
            if state["ce"] or state["se"]:
                upper[j] = mid[j]
            else:
                lower[j] = mid[j]
    left, right = rust([lower, upper])
    for a, b in zip(left, right):
        assert not a["ce"] and not a["se"] and b["ce"] and not b["se"]
    return lower, upper, left


def point(section, kind, key, start, strain):
    # Семь неизвестных: шесть компонент в промилле и доля нагрузки.
    # Задаём главную деформацию нижней грани, а не величину нагрузки.
    m = section.C.M[kind]
    goal = section.goal(CASE[key])

    def residual(x):
        f = section.resp(m, x[:6] / 1000)
        return np.r_[(f - x[6] * goal) / 1e6, face(x[:6], -1)[0] + strain]

    result = root(residual, start, tol=1e-11)
    if np.max(np.abs(residual(result.x))) > 1e-8:
        raise RuntimeError(result.message)
    return result.x


def multi_start(kind, key, initial, n=64):
    # Специально ослабленные ограничения: по любой грани достаточно
    # ε_min >= -3,5‰. Отдельное ограничение полностью сжатого сечения
    # проверяем независимо после поиска. Площадка текучести сохраняется.
    section = legacy(CASE, nf=72)
    m = section.C.M[kind]
    goal = section.goal(CASE[key]) / 1e6
    rng = np.random.default_rng(CASE["id"])
    found = []

    def eq(x):
        return section.resp(m, x[:6] / 1000) / 1e6 - x[6] * goal

    def jac(x):
        _, matrix = section.resp(m, x[:6] / 1000, True)
        return np.column_stack((matrix / 1e9, -goal))

    def margins(x):
        q = x[:6]
        return np.r_[3.5 + face(q, -1)[0], 3.5 + face(q, 1)[0],
                     25 - np.abs(bars(section, q))]

    for i in range(n):
        seed = rng.normal(size=6)
        if i % 2:
            seed += initial[:6] / 3
        seed *= rng.uniform(.05, 1.) / max(.05, -face(seed, -1)[0] / 3.5,
                        -face(seed, 1)[0] / 3.5, max(abs(bars(section, seed))) / 25)
        ans = minimize(lambda x: -x[-1], np.r_[seed, rng.uniform(.4, 1.15)],
                       jac=lambda x: np.r_[np.zeros(6), -1.], method="SLSQP",
                       constraints=[dict(type="eq", fun=eq, jac=jac),
                                    dict(type="ineq", fun=margins)],
                       bounds=[(None, None)] * 6 + [(0., 2.)],
                       options=dict(ftol=1e-10, maxiter=100))
        if (ans.success and np.max(np.abs(eq(ans.x))) < 1e-7
                and min(margins(ans.x)) >= -1e-7):
            found.append(ans.x)
    if not found:
        raise RuntimeError("Ни один старт не сошёлся")
    best = max(found, key=lambda x: x[-1])
    limit = section.lim(best[:6] / 1000, n=36000)
    return dict(trials=n, converged=len(found), best=max(x[-1] for x in found),
                near_best=sum(1 for x in found if x[-1] > best[-1] - 1e-5),
                utilization=max(limit[:2]))


def yield_factors(section, index):
    lo, hi = np.full(2, .80), np.full(2, .987)
    for _ in range(24):
        mid = (lo + hi) / 2
        for j, state in enumerate(rust([mid])[0]):
            if bars(section, np.array(state["q"]))[index] < section.C.M[MODES[j][0]].rs / 200:
                lo[j] = mid[j]
            else:
                hi[j] = mid[j]
    return hi


def sensitivity():
    from copy import deepcopy
    changed = deepcopy(CASE)
    changed["rows"][3][0][1] *= 1.02
    result = one.run([changed], "lay-full")[0]
    section = legacy(changed, nf=1200)
    checks = {}
    for kind, key in MODES:
        state = result[kind]
        assert not state["ce"] and not state["se"]
        g = section.goal(changed[key])
        x, residual = section.solve(section.C.M[kind], g, tol=1e-10)
        assert residual < 1e-8 and max(section.lim(x, n=36000)[:2]) < 1.
        checks[kind] = dict(rust=face(np.asarray(state["q"]), -1)[0],
                            fibers=face(x * 1000, -1)[0])
    return checks


def main():
    lo, hi, left = brackets()
    levels = (.80, .85, .90, .95, .97, .98, .985, .99, .992, .995, .997, 1.)
    states = rust([(f, f) for f in levels])
    yields = [yield_factors(legacy(CASE), idx) for idx in (1, 3)]
    plus_y = sensitivity()
    results = {}
    for j, (kind, key) in enumerate(MODES):
        s = legacy(CASE, nf=1200)
        m = s.C.M[kind]
        goal = s.goal(CASE[key])
        x = np.r_[left[j]["q"], lo[j]]
        mesh = {}
        for nf in (48, 144, 480, 1200):
            x = point(legacy(CASE, nf), kind, key, x, 3.5)
            mesh[nf] = x[-1]
        q, factor = x[:6], x[6]
        assert abs(factor - lo[j]) < 1e-6
        automatic = states[-1][j]["limit"]
        assert abs(automatic["lambda"] - factor) < 1e-7
        assert automatic["governing"]["material"] == "concrete"
        assert automatic["governing"]["face"] == -1
        bottom, top = face(q, -1), face(q, 1)
        theta = np.radians(bottom[2])
        opposite = np.array([np.cos(theta)**2, np.sin(theta)**2,
                             np.sin(theta)*np.cos(theta)]) @ (q[:3] + q[3:])
        assert opposite > 0 and top[0] > -2
        internal, jac = s.resp(m, q / 1000, True)
        cross = s.resp(m, np.array(left[j]["q"]) / 1000)
        # Продолжение за предел нужно лишь для диагностики, а не для расчёта прочности.
        continuation = []
        beyond = x
        for strain in (3.5, 4., 5., 7., 10., 15., 25., 40., 60.):
            beyond = point(s, kind, key, beyond, strain)
            continuation.append([strain, beyond[-1], max(abs(bars(s, beyond[:6])))])
        table = []
        for f, pair in zip(levels, states):
            state = pair[j]
            if "err" in state:
                table.append([f, state["err"]])
                continue
            if "limit" in state:
                table.append([f, "limit", f * state["limit"]["lambda"]])
                continue
            qr = np.array(state["q"])
            table.append([f, face(qr, -1)[0], *bars(s, qr), state["ce"], state["se"]])
        result = dict(automatic=automatic, yield_x2=yields[0][j], yield_y2=yields[1][j],
                      plus_two_percent_y2=plus_y[kind], rust_interval=[lo[j], hi[j]], rust_residual=left[j]["res"],
                      independent_mesh=mesh, independent_q=q.tolist(),
                      cross_residual=max(abs(cross-lo[j]*goal))/max(abs(goal)),
                      independent_residual=max(abs(internal-factor*goal))/max(abs(goal)),
                      condition=np.linalg.cond(jac), bottom=bottom, top=top,
                      opposite_strain=opposite, steel_strain=bars(s, q).tolist(),
                      steel_stress=m.ss(bars(s, q)/1000).tolist(),
                      concrete_stress=m.sb(np.array([bottom[0],top[0]])/1000).tolist(),
                      overload_percent=(1/factor-1)*100, rust_steps=table,
                      continuation=continuation, search=multi_start(kind, key, x))
        results[kind] = result
        print(kind, "Rust", result["rust_interval"], "Python", factor, "search", result["search"],
              "Y2+2%", plus_y[kind], flush=True)
    (HERE / "out").mkdir(exist_ok=True)
    (HERE / "out" / "section_3100002.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
