## Расчётное ядро

Исправлен N-09 для наклонных рядов. Проверка бетона по совместному действию Nxy и Mxy выполняется в осях ортогональной сетки. Для нескольких неперпендикулярных направлений используется полное слоистое равновесие.

## Пакет для аудиторов

Скачайте один wheel под свою платформу и файл [demo.py](https://github.com/NikitaTsybin/rconcrete-rc-shell/releases/download/v0.6.6/demo.py). Метка cp310-abi3 соответствует обычному CPython от версии 3.10. В пакет входят примеры подбора и проверки по 100 КЭ. Сборка Rust на компьютере аудитора не нужна.

Пример для Windows x64

```powershell
python -m pip install --no-index --no-deps .\rconcrete_rc_shell-0.6.6-cp310-abi3-win_amd64.whl
python demo.py
python -m rconcrete_rc_shell rotate 12589
```

[Инструкция Python](https://github.com/NikitaTsybin/rconcrete-rc-shell/blob/v0.6.6/python/README.md) · [Примеры на Rust](https://github.com/NikitaTsybin/rconcrete-rc-shell/tree/v0.6.6/examples/rotation_100) · [Расчёт наклонных рядов](https://github.com/NikitaTsybin/rconcrete-rc-shell/blob/v0.6.6/ANGLE_LAYERS.md)

ПС2 для рядов произвольных направлений пока отсутствует. Python и Rust используют одно расчётное ядро.
