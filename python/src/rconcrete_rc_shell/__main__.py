"""Вход для командной строки. Все параметры расчёта передаются через JSON."""
import argparse
import json
from pathlib import Path
import sys
import rconcrete_rc_shell as rc


def rotation(i):
    cases = rc.rotation_cases()
    if i != "all":
        cases = [d for d in cases if d["id"] == int(i)]
    if not cases:
        raise ValueError(f"Нет КЭ {i}")
    output = []
    for case in cases:
        num = case["id"]
        a, b = [rc.rotation_input(num, angle) for angle in (0, 45)]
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


def main():
    methods = {
        "design-groups": rc.design_groups, "check-groups": rc.check_groups,
        "design-service": rc.design_service, "check-service": rc.check_service,
        "strength": rc.strength, "resultants": rc.resultants,
        "design-rows": rc.design_rows, "check-rows": rc.check_rows,
    }
    parser = argparse.ArgumentParser(description="Аудит расчёта армирования оболочек")
    parser.add_argument("--version", action="version", version=rc.__version__)
    parser.add_argument("command", choices=["rotate", "input", *methods])
    parser.add_argument("source", help="Номер КЭ, all для всей серии rotate или путь к JSON")
    parser.add_argument("--angle", choices=[0, 45], type=int, default=0, help="Угол для input")
    parser.add_argument("--output", type=Path, help="Записать JSON в UTF-8")
    args = parser.parse_args()
    try:
        if args.command == "rotate":
            result = rotation(args.source)
        elif args.command == "input":
            result = rc.rotation_input(int(args.source), args.angle)
        else:
            data = json.loads(Path(args.source).read_text(encoding="utf-8-sig"))
            result = methods[args.command](**data)
        text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False)
        if args.output:
            args.output.write_text(text + "\n", encoding="utf-8")
        else:
            print(text)
        if result.get("passed") is False or result.get("verification", {}).get("passed") is False:
            return 1
        return 0
    except (ValueError, KeyError, TypeError, OSError) as exc:
        print(exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
