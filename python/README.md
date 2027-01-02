# rconcrete-rc-shell для Python

Модуль вызывает Rust-ядро из этого репозитория через PyO3. Готовый wheel содержит расчётное ядро и два демонстрационных скрипта с учебными данными. Для установки достаточно обычного 64-разрядного CPython с GIL версии 3.10 или новее. Rust, NumPy и исходная схема МКЭ для запуска не нужны.

## Установка

В [релизе 0.6.8](https://github.com/NikitaTsybin/rconcrete-rc-shell/releases/tag/v0.6.8) выберите один wheel для своей платформы. Для сверки загрузки скачайте [SHA256SUMS](https://github.com/NikitaTsybin/rconcrete-rc-shell/releases/download/v0.6.8/SHA256SUMS). В релизе также есть учебные скрипты `demo.py` и `service_demo.py`, они включены и в сам пакет. При необходимости [соберите wheel из исходников](#сборка-из-корня-репозитория).

| Опубликованный пакет 0.6.8 | Платформа |
|---|---|
| `rconcrete_rc_shell-0.6.8-cp310-abi3-win_amd64.whl` | Windows x64 |
| `rconcrete_rc_shell-0.6.8-cp310-abi3-manylinux_2_35_x86_64.whl` | Linux x86-64 с glibc от 2.35 |
| `rconcrete_rc_shell-0.6.8-cp310-abi3-macosx_11_0_arm64.whl` | macOS от 11, Apple Silicon |

Метка `cp310-abi3` означает стабильный ABI CPython начиная с 3.10. Для готового файла выполните `python -m pip install --no-index --no-deps путь_к_файлу.whl` в выбранном окружении. [Изменения состава пакета](https://github.com/NikitaTsybin/rconcrete-rc-shell/blob/v0.6.8/python/RELEASE.md) относятся к 0.6.8.

### Установка wheel 0.6.8

Для Windows из каталога с файлом wheel выполните в PowerShell

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install --no-index --no-deps .\rconcrete_rc_shell-0.6.8-cp310-abi3-win_amd64.whl
.\.venv\Scripts\python.exe -m rconcrete_rc_shell --version
.\.venv\Scripts\python.exe -m rconcrete_rc_shell.demo
```

Для Linux или macOS оставьте в текущей папке только wheel своей платформы и выполните

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --no-index --no-deps ./rconcrete_rc_shell-0.6.8-*.whl
python -m rconcrete_rc_shell.demo
```

Далее `python` означает интерпретатор из этого окружения. В Windows без активации подставьте `.\.venv\Scripts\python.exe`. Установка из PyPI не требуется.

## Полный расчёт по группам в 0.6.8

Вызовы `design_groups` и `check_groups` выполняют ПС1. Если нужны и прочность, и трещиностойкость, выберите `design_service` и `check_service`. Они используют слоистую модель с произвольными углами рядов. Проверка ПС2 по нормали к трещине является исследовательской моделью. Её допущения и ограничения описаны в [описании расчёта](../ANGLE_LAYERS.md).

### Проверка установки

В выбранном интерпретаторе выполните

```sh
python -c "import sys, rconcrete_rc_shell as rc; print(sys.executable, rc.__version__, rc.__file__)"
python -m rconcrete_rc_shell.service_demo --export input
python -m rconcrete_rc_shell design-service input/plate.json --output plate_result.json
python -m rconcrete_rc_shell check-service input/wall_check.json --output wall_check_result.json
```

Первая команда должна показать версию 0.6.8 и путь к установленному пакету. Вторая создаёт для плиты и стены по три файла. Например, `plate.json` содержит данные для подбора, `plate_check.json` дополнительно содержит проверяемые площади, `plate_result.json` в папке `input` содержит ответ. Для нового проекта измените копию исходного JSON. Повторный запуск с тем же каталогом перезапишет примеры.

Для PyCharm или VS Code выберите интерпретатор созданного окружения. В Jupyter посмотрите `sys.executable`, установите wheel через `%pip install путь_к_файлу.whl` и перезапустите ядро. После обновления пакета в открытом сеансе также нужен перезапуск, чтобы выгрузить старое нативное расширение.

В примере `service_demo` для плиты сумма физических площадей составляет около 55,406 см²/м. Ряд 1 заполняется до 10 см²/м, оставшиеся 13,221 см²/м группы 1 переходят в ряд 7. Ожидаемые раскрытия составляют примерно 0,19993 мм и 0,29432 мм. В стене две переменные по 3 см²/м дают четыре ряда и суммарно 12 см²/м. Это ориентиры для проверки установки.

### Минимальный пример с наклонными рядами

Сохраните код как `my_plate.py` и запустите `python my_plate.py`. Данные учебные. Нормативные усилия в реальной задаче передаются из соответствующих сочетаний.

```python
import rconcrete_rc_shell as rc

shell = dict(thickness_mm=250, settings=dict(
    concrete=2, steel=0, minimum_percent=0.1, maximum_percent=5,
    acrcl=0.2, acrcsh=0.3))
layers = []
for i, (angle, cover) in enumerate([(0, 35), (90, 51), (30, 67)]):
    for j, face in enumerate(("MinusZ", "PlusZ")):
        row_id = 2*i+j+1
        layers.append(dict(
            id=row_id, group=row_id if i < 2 else None,
            face=face, angle_deg=angle, cover_mm=cover,
            diameter_mm=16, area_cm2=3.0))

def load(mx):
    return dict(n=[0, 0, 0], m=[mx, 0.6*mx, 0.15*mx])

demands = [dict(id=101, design=load(95), design_long=load(65),
                normative=load(82), normative_long=load(60))]
data = dict(shell=shell, layers=layers, demands=demands)
result = rc.design_service(**data)
for g, a, b in zip(result["group_ids"], result["strength_areas"], result["areas"]):
    print(g, "ПС1", a, "добор", b-a, "итог", b)
print("Сумма физических площадей", result["total_cm2"])
check = rc.check_service(**data, areas=result["areas"])
if not check["passed"]:
    raise RuntimeError(check)
c = check["service"]
print("Раскрытие, мм", c["long_mm"], c["short_mm"])
print("РСУ", c["combination_ids"], "нормали", c["angles_deg"])
```

### Как задать раскладку и прочитать результат

- Усилия и углы задавайте в одной местной системе. Не поворачивайте усилия второй раз, если они уже приведены к этим осям. Угол нормали к трещине и угол стержня могут различаться.
- `id` уникален для каждого ряда. `group` объединяет ряды с одной переменной площадью. `area_cm2` задаёт нижнюю границу, `max_area_cm2` при необходимости задаёт верхнюю. Ряд с `group=None` имеет фиксированную площадь и учитывается в расходе. У рядов связанной группы действуют общие допустимые границы.
- `cover_mm` измеряется от указанной грани до оси ряда. `diameter_mm` влияет на трещиностойкость. Подбор возвращает непрерывную площадь на метр. После выбора фактического диаметра и шага повторите проверку с фактическими привязками и диаметрами. Для стержней Ød с шагом s в мм площадь равна `math.pi*d**2/4*10/s` см²/м.
- Для второго уровня задайте, например, `second_rows=[dict(source_id=1, limit_cm2=10, id=7, cover_mm=86, diameter_mm=16)]`. После заполнения первого ряда остаток переходит на уровень 7. Его номер должен быть свободен. Переносимый остаток остаётся частью общей переменной. Проверяйте список `layers` в ответе, чтобы видеть фактические отметки и площади.
- На каждое РСУ нужны уникальный `id`, расчётные усилия `design`, `design_long` и нормативные `normative`, `normative_long`. В каждой паре первым идёт полное воздействие, вторым длительное. Если длительная часть отсутствует, задайте явно нулевой набор. Все РСУ одного КЭ передавайте за один вызов.
- `strength_areas` и `areas` идут в порядке `group_ids`. Это значения переменных после ПС1 и после ПС2. У симметричной стены одна переменная задаёт площадь **на каждой грани**. Итоговый расход по всем физическим рядам показывает `total_cm2`, а до добора — `strength_total_cm2`. Это площади, не масса.
- `initial_service` относится к раскладке после ПС1. `service` относится к итоговой раскладке. В обоих отчётах `long_mm` и `short_mm` — продолжительное и непродолжительное раскрытие. В массивах `combination_ids`, `faces`, `angles_deg` порядок тот же. Если раскрытие нулевое и определяющей нормали нет, соответствующие позиции равны `None`.
- `overstress` означает превышение предела напряжения стали, `unsupported` — отсутствие подтверждения по модели. Флаг `used_400` показывает применение допущения о расстоянии 400 мм при отсутствии растянутой проекции. Решение принимайте по общему `passed`. При ошибке НДМ смотрите `error` до чтения ширин. Даже если `utilization` меньше единицы, проверка стали или ПС1 может не пройти.
- В `check_service` поле `strength_passed` относится к прочности, `strength_error` содержит причину отказа, `service["passed"]` относится к ПС2. Некорректные данные или невозможность закончить подбор могут вызвать `ValueError`. Не заменяйте отсутствующие результаты нулями.

### Стена, связанные группы и проверка заданных площадей

В [готовом файле service_demo.py](src/rconcrete_rc_shell/service_demo.py) заданы стена толщиной 300 мм, высота 3,6 м, расчётная длина 1,44 м, γb3 = 0,85, две связанные группы и отдельный пример плиты с двумя сочетаниями и вторыми рядами.

```python
import rconcrete_rc_shell as rc
from rconcrete_rc_shell.service_demo import wall

data = wall()
answer = rc.design_service(**data)
print(answer["group_ids"], answer["areas"], answer["layers"])
report = rc.check_service(**data, areas=[10.0, 15.0])
print(report["passed"], report["strength_error"], report["service"])
```

Для стены `vertical_deg` задаёт физическое направление вверх относительно X, по умолчанию 90°. Если второй порядок уже учтён во входных усилиях, задайте `shell["second_order"] = True`. Для физически наклонных рядов стены Python требует таких усилий. Простой поворот входных осей с сохранением ортогональных рядов относительно вертикали поддерживается через `vertical_deg`. В задачах без поворота стен ось Y направлена вверх.

### Частые затруднения

| Симптом | Что проверить |
|---|---|
| `ModuleNotFoundError` | Сопоставьте пути из `python -m pip --version` и `python -c "import sys; print(sys.executable)"`. Название для импорта содержит подчёркивания. |
| `not a supported wheel` | Сверьте платформу, архитектуру интерпретатора и версию CPython. Имя wheel менять нельзя. |
| `AttributeError` при вызове `design_service` | Проверьте `rc.__version__`, путь импорта и отсутствие своего файла `rconcrete_rc_shell.py` в рабочей папке. |
| `ValueError` | Проверьте все четыре набора усилий, номера РСУ, размеры массивов, границы площадей и привязки. |
| Проверка не прошла | Сохраните входной JSON, версию, полный ответ и отдельно проверьте ПС1. Отказ поиска равновесия требует разбора. |

## Готовый скрипт и запуск без написания кода

[Скачайте demo.py](src/rconcrete_rc_shell/demo.py) и запустите `python demo.py`. Тот же файл доступен в установленном пакете как `python -m rconcrete_rc_shell.demo`. Скрипт сначала сравнивает полосовой и слоистый подбор для обычной плиты с проверкой прочности и раскрытия трещин. Затем он решает две задачи с наклонными рядами и проверяет подобранные площади.

1. Наклонные ряды 45°/135°. Сначала проверяется заданная раскладка 50/5 см²/м на каждой грани из контрпримера N-09, затем запускается подбор от 3/3.
2. Два ортогональных направления и дополнительное направление 30°. Шесть физических рядов объединены в три группы.

Командная строка принимает JSON. После активации окружения вместо `python -m rconcrete_rc_shell` можно писать `rconcrete-shell`.

```sh
python -m rconcrete_rc_shell.service_demo --export input
python -m rconcrete_rc_shell design-groups input/plate.json --output design.json
python -m rconcrete_rc_shell design-service input/wall.json --output wall_result.json
python -m rconcrete_rc_shell check-service input/wall_check.json --output check.json
```

Перед расчётом своей плиты измените в копии `input/plate.json` толщину, материалы, углы, привязки и усилия. Файлы `*_check.json` содержат площади из исходного примера. После нового подбора перенесите в файл проверки и изменённые входные данные, и новые площади. Для `check-groups` добавьте в исходный JSON поле `areas` со списком площадей из результата. В CLI есть восемь расчётных команд. Их названия совпадают с функциями Python с заменой подчёркивания на дефис. `default_settings()` доступна только из Python. Код выхода 0 означает завершение без выявленного отказа, 1 означает отрицательный результат проверки, 2 означает ошибку ввода или расчёта. Поле `error` может описывать отсутствие подтверждённого равновесия. Это само по себе не доказывает исчерпание несущей способности.

## Вызов из Python

```python
import rconcrete_rc_shell as rc

from rconcrete_rc_shell.service_demo import plate

data = plate()  # замените параметры и сочетания своими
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
| `default_settings()` | Словарь исходных настроек для `shell["settings"]` |
| `design_service`, `check_service` | Слоистая ПС1 и ПС2 для произвольных направлений и связанных рядов |
| `design_groups`, `check_groups` | Слоистая ПС1 с произвольными углами и связанными площадями, включая предварительный контроль по N-09 |
| `strength` | Прямое решение одного состояния ПС1 с фактическими площадями, отдельно проверяются флаги превышений |
| `resultants` | N, M, деформации рядов, матрица производных по шести компонентам и столбцы по площадям при заданном q |
| `design_rows` | Ортогональная раскладка с проверками ПС1 и ПС2. Методы `classic`, `variable`, `angular`, `combined`, `layered` |
| `check_rows` | Проверка ортогональной раскладки методами `strip` и `layered` |

У всех четырёх групповых функций есть `second_rows=()` и именованный аргумент `vertical_deg=90.` (физическая вертикаль стены от X). В `strength` и `resultants` именованный флаг `long=False` выбирает длительность одного состояния. В `design_rows` по умолчанию действуют `method="combined"` и `background=None`, в `check_rows` — `method="strip"`.

`design_groups` возвращает `group_ids`, `areas`, `layers`, `total_cm2` и `trials`. Для явного заключения с `passed` и `error` передайте площади в `check_groups`. В отличие от Rust-метода `GroupPlan::check_service_all`, который проверяет только ПС2, Python-функция `check_service` включает также ПС1. Пул `run_with_workers` относится к пакетному API Rust.

Проверка готовых групп и прямое решение одного состояния имеют разные задачи. Для проверки ограничений группы используйте `check_groups`. Вызов Rust из Python полезен для сверки с внешним решателем. Сам модуль не является независимым контрольным алгоритмом.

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


Четыре списка идут в порядке X низ, X верх, Y низ, Y верх. При подборе задаются вместимости рядов, при проверке фактические площади. Параметр `background` при подборе принимает четыре значения, каждое равно `None` или словарю с `area_cm2` и `diameter_mm`.

## Сборка из корня репозитория

Нужны Rust с Cargo, системный компоновщик и активированное окружение CPython. Для воспроизведения используйте [исходники 0.6.8](https://github.com/NikitaTsybin/rconcrete-rc-shell/tree/v0.6.8). Собирайте для целевой платформы.

```sh
python -m pip install "maturin>=1.12,<2"
cd python
python -m maturin build --release --locked -i python --out dist
```

Установите wheel из `python/dist` и из корня выполните `python -I python/tests/test_wheel.py`.
