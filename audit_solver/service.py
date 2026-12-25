"""Независимый расчёт образования и раскрытия трещин в слоистой модели."""
import numpy as np
from ndm import ES


def onset(section, goal, path):
    """Ищем первый предел по деформациям, не используя состояния из Rust."""
    def pre(load, seed=None):
        state = section.ok("pre", load, seed)
        if state is None:
            return None
        if state[1] > 1 + 1e-6:
            raise ValueError("До образования трещины превышен другой предел")
        return state[0], section.lim(state[0], True)[0]

    trial = pre(goal)
    if trial is not None and trial[1] < 1 - 1e-8:
        return None
    start, delta = np.zeros(6), goal
    axial = False
    if path == "fixed" and np.any(goal[:3]):
        membrane = goal.copy()
        membrane[3:] = 0.
        state = pre(membrane)
        if state is None or state[1] >= 1 - 1e-8:
            delta, axial = membrane, True
        else:
            start, delta = membrane, goal - membrane
    lo, hi, seed = 0., 1., None
    for _ in range(32):
        mid = (lo + hi) / 2
        state = pre(start + mid * delta, seed)
        if state is None or state[1] >= 1:
            hi = mid
        else:
            lo, seed = mid, state[0]
    # Потеря сходимости при увеличении нагрузки сама по себе
    # не подтверждает достижение предельного растяжения.
    load = start + lo * delta
    state = pre(load, seed)
    if state is None or abs(state[1] - 1) > 2e-5:
        raise ValueError("Не подтверждена граница образования трещины")
    return lo, axial, load, state[0]


def widths(section, before, after, applied):
    c = section.C
    material = c.M['ser']
    w = np.zeros_like(c.A, dtype=float)
    for group in range(4):
        rows = np.flatnonzero(c.g == group)
        axis = group // 2

        def strains(q):
            return q[axis] + section.zt[rows] * q[axis + 3]

        strain = strains(applied)
        tension = rows[strain > 0]
        if not len(tension):
            continue
        area = c.A[tension].sum()
        diameter = area / (c.A[tension] / c.D[tension]).sum()
        hi = before[axis] + abs(before[axis + 3])
        lo = before[axis] - abs(before[axis + 3])
        depth = section.h * (1 if lo >= 0 else 0 if hi <= 0 else hi / (hi - lo))
        opposite = applied[axis] - abs(applied[axis + 3])
        phi = 1 + .2 * np.clip(1 + opposite * material.eb / (.6 * c.M['pre'].rt), 0, 1)
        for i, sigma, initial in zip(rows, material.ss(strain), material.ss(strains(after))):
            if sigma <= 0:
                continue
            height = min(max(depth, 2 * c.cov[i]), section.h / 2)
            spacing = np.clip(500 * height * diameter / area,
                              max(10 * diameter, 100), min(40 * diameter, 400))
            psi = np.clip(1 - .8 * max(initial, 0) / sigma, .2, 1)
            w[i] = .5 * phi * psi * sigma / ES * spacing
    return w


def reference(section, force, path):
    goal = section.goal(force)
    boundary = onset(section, goal, path)
    if boundary is None:
        return None, np.zeros(len(section.A))
    scale, axial, load, before = boundary
    at_crack = section.ok('ser', load, before)
    if at_crack is None:
        raise ValueError("Не подтверждено равновесие при образовании трещины")
    at_load = section.ok('ser', goal, at_crack[0])
    if at_load is None:
        raise ValueError("Не подтверждено равновесие при заданной нагрузке")
    return (scale, axial), widths(section, before, at_crack[0], at_load[0])
