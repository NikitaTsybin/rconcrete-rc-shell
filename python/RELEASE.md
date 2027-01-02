# Изменения в 0.6.8

Слоистый подбор использует предварительную оценку работы при построении начальной раскладки Scalar. Проверенный фон ПС1 передаётся в ПС2 внутри одного вызова. В резервном поиске равновесия полосы применяется защищённый шаг Ньютона. Критерии приёмки сохранены.

Проверки на архивных данных перенесены в тесты репозитория. При обновлении с 0.6.7 учитывайте, что тестовые функции `rotation_cases`, `rotation_input` и команды `rotate`, `input` больше не поставляются в wheel. Расчётные функции сохранены.

В wheel входят расширение, обёртка Python, CLI и учебные скрипты. Регрессионный набор остаётся в репозитории. Команды ниже рассчитаны на установленный пакет 0.6.8.

После установки wheel создайте учебные данные плиты и стены и проверьте результат.

```sh
python -m rconcrete_rc_shell.service_demo --export input
python -m rconcrete_rc_shell design-service input/plate.json --output plate_result.json
python -m rconcrete_rc_shell check-service input/wall_check.json
```

[Инструкция для Python](https://github.com/NikitaTsybin/rconcrete-rc-shell/blob/main/python/README.md)
