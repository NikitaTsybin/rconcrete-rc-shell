"""Вход для командной строки. Все параметры расчёта передаются через JSON."""
import argparse
import json
from pathlib import Path
import sys
import rconcrete_rc_shell as rc


def main():
    methods = {
        "design-groups": rc.design_groups, "check-groups": rc.check_groups,
        "design-service": rc.design_service, "check-service": rc.check_service,
        "strength": rc.strength, "resultants": rc.resultants,
        "design-rows": rc.design_rows, "check-rows": rc.check_rows,
    }
    parser = argparse.ArgumentParser(description="Подбор и проверка армирования оболочек")
    parser.add_argument("--version", action="version", version=rc.__version__)
    parser.add_argument("command", choices=list(methods))
    parser.add_argument("source", help="Путь к JSON с исходными данными")
    parser.add_argument("--output", type=Path, help="Записать JSON в UTF-8")
    args = parser.parse_args()
    try:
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
