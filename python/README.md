# rconcrete-rc-shell для Python

Модуль вызывает Rust-ядро из этого репозитория через PyO3. Готовый wheel содержит расчётное ядро, 100 примеров подбора и демонстрационный скрипт. Для установки достаточно обычного 64-разрядного CPython с GIL версии 3.10 или новее. Rust, NumPy и исходная схема МКЭ для запуска не нужны.

## Установка

Скачайте подходящий файл `.whl` из [релиза 0.6.6](https://github.com/NikitaTsybin/rconcrete-rc-shell/releases/tag/v0.6.6). Для Windows x64 выберите файл, имя которого заканчивается на `win_amd64.whl`, для Linux x64 — `manylinux…x86_64.whl`, для macOS с Apple Silicon — `macosx…arm64.whl`. Метка `cp310-abi3` означает использование стабильного ABI начиная с CPython 3.10. В релизе есть контрольные суммы SHA-256.

Для Windows из каталога загрузки выполните в PowerShell

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-index --no-deps .\rconcrete_rc_shell-0.6.6-cp310-abi3-win_amd64.whl
.\.venv\Scripts\python.exe -m rconcrete_rc_shell --version
.\.venv\Scripts\python.exe -m rconcrete_rc_shell.demo
```

Для Linux или macOS оставьте в текущей папке только wheel своей платформы и выполните

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --no-index --no-deps ./rconcrete_rc_shell-0.6.6-*.whl
python -m rconcrete_rc_shell.demo
```

Далее `python` означает интерпретатор из этого окружения. В Windows без активации подставьте `.\.venv\Scripts\python.exe`. Установка из PyPI не требуется.

## Готовый скрипт и запуск без написания кода

[Скачайте demo.py](src/rconcrete_rc_shell/demo.py) и запустите `python demo.py`. Тот же файл доступен в установленном пакете как `python -m rconcrete_rc_shell.demo`. Скрипт сначала сравнивает полосовой и слоистый подбор для обычной плиты с проверкой прочности и раскрытия трещин. Затем он решает три задачи с наклонными рядами и проверяет подобранные площади.

1. Наклонные ряды 45°/135°. Сначала проверяется заданная раскладка 50/5 см²/м на каждой грани из контрпримера N-09, затем запускается подбор от 3/3.
2. Два ортогональных направления и дополнительное направление 30°. Шесть физических рядов объединены в три группы.
3. КЭ 9917. Подбор для сеток 0°/90° и 45°/135°, перенос площадей в другую ориентацию и повторная проверка.

Командная строка принимает JSON. После активации окружения вместо `python -m rconcrete_rc_shell` можно писать `rconcrete-shell`.

```sh
python -m rconcrete_rc_shell rotate 12589
python -m rconcrete_rc_shell rotate all --output report.json
python -m rconcrete_rc_shell input 9917 --angle 45 --output plate.json
python -m rconcrete_rc_shell design-groups plate.json --output design.json
```

В `plate.json` можно менять углы, привязки и усилия. Для `check-groups` добавьте в исходный JSON поле `areas` со списком площадей из результата. Названия остальных команд совпадают с функциями Python с заменой подчёркивания на дефис. Код выхода 0 означает завершение без выявленного отказа, 1 означает отрицательный результат проверки, 2 означает ошибку ввода или расчёта. Поле `error` может описывать отсутствие подтверждённого равновесия. Это само по себе не доказывает исчерпание несущей способности.

## Вызов из Python

```python
import rconcrete_rc_shell as rc

print(rc.__version__, rc.default_settings())
data = rc.rotation_input(12589, angle=45)
result = rc.design_groups(**data)
print(result["group_ids"], result["areas"])
report = rc.check_groups(**data, areas=result["areas"])
print(report["passed"], report["error"])
```

В [demo.py](src/rconcrete_rc_shell/demo.py) приведены полные входные данные подбора с наклонными рядами. Можно импортировать эти функции для собственных проверок.

```python
from rconcrete_rc_shell.demo import skew_plate
import rconcrete_rc_shell as rc

data = skew_plate()
answer = rc.design_groups(**data)
load = data["demands"][0]["design"]
state = rc.strength(data["shell"], answer["layers"], load)
response = rc.resultants(data["shell"], answer["layers"], state["q"])
print(state["passed"], state["residual"], response["n"], response["m"])
```

### Данные и единицы

- `shell` содержит `thickness_mm`, необязательные `settings`, `wall` и `second_order`. Пример стены — `{"thickness_mm":300,"settings":{"concrete":5,"steel":0,"concrete_factors":{"gamma_b3":0.85}},"wall":{"height_m":3.6,"effective_m":1.44}}`. Коэффициенты задайте для своих условий. Для стены с наклонными рядами заранее учтите второй порядок и передайте `second_order=True`. Для прямых вызовов слоистой проверки стены также нужны уже подготовленные усилия.
- `settings` повторяет [Settings ядра](../src/lib.rs). Коды бетона 0–9 соответствуют В15, В20, В25, В30, В35, В40, В45, В50, В55, В60. Арматура 0 — А500, 1 — А400. Вернуть значения по умолчанию можно функцией `default_settings()`.
- `demands` — список сочетаний с уникальными `id`. Задайте `design`, `design_long`, а для ПС2 также `normative`, `normative_long`. Каждый набор вида `{"n":[Nx,Ny,Nxy],"m":[Mx,My,Mxy]}`. Усилия в кН/м, моменты в кН·м/м. Растяжение положительно, положительный момент растягивает нижнюю грань. Нулевые нагрузки задаются явно.
- Площадь — см²/м, привязка и диаметр — мм, угол от X к Y — градусы. Для рядов произвольных направлений `face` равна `MinusZ` или `PlusZ`. Список `areas` следует по возрастанию номера группы. Расход учитывает все повторения и фиксированные ряды. Вход `second_rows` переносит излишек площади на второй уровень. Поля совпадают с [описанием группового подбора](../ANGLE_LAYERS.md).
- Состояние `q` записано в промилле в порядке εx, εy, γxy в середине сечения и их приращения от середины до грани +Z. Сдвиг инженерный. Кривизны в 1/мм нельзя подставлять напрямую.

### Что доступно

| Функция | Назначение |
|---|---|
| `design_groups`, `check_groups` | Слоистая ПС1 с произвольными углами и связанными площадями, включая предварительный контроль по N-09 |
| `strength` | Прямое решение одного состояния ПС1 с фактическими площадями, отдельно проверяются флаги превышений |
| `resultants` | N, M, деформации рядов, матрица производных по шести компонентам и столбцы по площадям при заданном q |
| `design_rows` | Ортогональная раскладка с проверками ПС1 и ПС2. Методы `classic`, `variable`, `angular`, `combined`, `layered` |
| `check_rows` | Проверка ортогональной раскладки методами `strip` и `layered` |
| `rotation_cases`, `rotation_input` | Сохранённые 100 примеров и входные данные одного КЭ для углов 0° или 45° |

ПС2 для произвольно направленных рядов пока не реализована. Проверка готовых групп и прямое решение одного состояния имеют разные задачи. Для проверки ограничений группы используйте `check_groups`. Вызов Rust из Python полезен для сверки с внешним решателем. Сам модуль не является независимым контрольным алгоритмом.

### Ортогональные ряды

```python
import rconcrete_rc_shell as rc

shell = dict(thickness_mm=200, settings=dict(concrete=2, steel=0))

def load(mx):
    return dict(n=[0, 0, 0], m=[mx, 0.65 * mx, 0.15 * mx])

loads = [dict(id=1, design=load(60), design_long=load(42),
              normative=load(51), normative_long=load(36))]
limits = [[dict(cover_mm=a, area_cm2=40, diameter_mm=14)]
          for a in [35, 45, 45, 35]]
out = rc.design_rows(shell, loads, limits, method="combined")
print(rc.check_rows(shell, loads, out["rows"], method="strip"))
```

В этом учебном примере при запуске на Windows получены раскрытия около 0,215 и 0,332 мм для полосовой модели, 0,217 и 0,331 мм для слоистой. Первое число в каждой паре относится к продолжительному действию, второе к непродолжительному.

Четыре списка идут в порядке X низ, X верх, Y низ, Y верх. При подборе задаются вместимости рядов, при проверке фактические площади. Параметр `background` при подборе принимает четыре значения, каждое равно `None` или словарю с `area_cm2` и `diameter_mm`.

## Сборка из корня репозитория

```sh
python -m pip install "maturin>=1.12,<2"
cd python
python -m maturin build --release --locked -i python --out dist
```

Установите wheel из `python/dist` и из корня выполните `python -I python/tests/test_wheel.py`.
