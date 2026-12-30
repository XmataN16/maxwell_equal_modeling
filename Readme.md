# maxwell_equal_modeling

Численные решатели для уравнений Максвелла, скалярного волнового уравнения и
уравнения эйконала на структурированной 3D-сетке (метод конечных разностей).

## Структура

```
include/maxwell/
  types/      basic (Vec3, Real), constants, grid_types, field, material, boundary, problem
  grid/       StructuredGrid3D
  fdm/        центральные разности, граничные операторы
  io/         бинарный формат полей .mxwf
  config/     INI-подобный конфиг + сборка ProblemConfig
  solver/     ISolver, SolverFactory, генераторы начальных полей
  solvers/    WaveSolver, MaxwellSolver, EikonalSolver
  viz/        OrbitCamera, OpenGL-загрузчик, ViewerOptions
src/          реализация maxwell_core, maxwell_viz (src/viz) и CLI (main.cpp, viewer_main.cpp)
tests/        модульные тесты (свой мини-фреймворк, без внешних зависимостей)
configs/      примеры конфигураций
```

## Сборка и запуск (WSL)

Для визуализации нужен GLFW и заголовки OpenGL (в Ubuntu: `sudo apt install libglfw3-dev`).
Если GLFW не найден, CMake сам скачает и соберёт GLFW 3.4 через FetchContent
(нужна сеть; для сборки из исходников на Linux также нужны X11-заголовки).

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/maxwell_tests          # или: ctest --test-dir build --output-on-failure
./build/maxwell_app configs/wave_gaussian.cfg
./build/maxwell_viewer configs/maxwell_empty.cfg
```

Для Windows (MSYS2 UCRT64) нужно добавить `C:\msys64\ucrt64\bin` в `PATH`.
GLFW можно поставить (`pacman -S mingw-w64-ucrt-x86_64-glfw`) или положиться на
автоматическую загрузку FetchContent (этот путь проверен в сборке).
Отключить визуализацию и не тянуть GLFW: `-DMAXWELL_BUILD_VIEWER=OFF`.

## Визуализация (OpenGL 3.3 core)

`maxwell_viewer <config.cfg>` загружает и инициализирует задачу (как `maxwell_app`),
затем открывает окно с 3D-сценой: полупрозрачный параллелепипед области расчёта,
сетка на полу, рёбра и трёхцветная тройка осей (X — красный, Y — зелёный,
Z — синий, ось Z направлена вверх). Соотношение сторон области сохраняется.

Управление:

* ЛКМ + перетаскивание — вращение камеры (орбита);
* ПКМ / СКМ + перетаскивание — панорамирование;
* колесо мыши — приближение/отдаление;
* `R` или `Home` — сбросить камеру;
* `Esc` — выход.

Сейчас сцена пустая: поля, заряды и объекты ещё не отрисовываются — это
следующий шаг после визуального каркаса. Для проверки используется
`configs/maxwell_empty.cfg` (пустая задача Максвелла, E = H = 0).

Диагностические опции: `--size 1280x800`, `--frames N` (отрисовать N кадров и
выйти), `--screenshot frame.ppm` (сохранить последний кадр в бинарный PPM P6).

## Конфигурация

Текстовый формат `key = value` с секциями `[section]`, комментарии `#` и `;`.
Обязательные секции: `[solver]` (`type = wave | maxwell | eikonal`) и `[grid]`.
Остальные секции опциональны. Неизвестные ключи и секции считаются ошибкой.

### Сетка

Два способа задания:

* по границам (узлы включают концы, `h = (max - min) / (n - 1)`):
  `nx, ny, nz` + `xmin, xmax, ymin, ymax, zmin, zmax`;
* по шагу: `nx, ny, nz` + `dx, dy, dz` + опционально `xmin, ymin, zmin`
  (начало координат, по умолчанию 0). Для периодической оси период равен `n * h`.

### Границы `[boundary]`

Ключи `xmin, xmax, ymin, ymax, zmin, zmax`; значение `<тип> [число]`:

* `dirichlet [g]` — поле равно `g` на грани (по умолчанию 0);
* `neumann [g]` — производная по координате вдоль оси равна `g`;
* `periodic` — противоположные грани отождествлены (задавать на обеих);
* `absorbing` — зарезервировано для поглощающих границ (пока не реализовано).

Не указанные грани — однородный Дирихле 0. Для `WaveSolver` поддержаны
Dirichlet, Neumann и Periodic.

### Материал `[material]`

`epsilon_r`, `mu_r`, `sigma` — однородные значения (по умолчанию 1, 1, 0), либо
`epsilon_file`, `mu_file`, `sigma_file` — бинарные поля `.mxwf` (форма должна
совпадать с сеткой). Задавать значение и файл одновременно нельзя. Относительные
пути считаются от каталога конфига.

### Начальные условия

`[wave.u]`, `[wave.u_dot]`, `[maxwell.e]`, `[maxwell.h]` — секции инициализаторов
поля:

```ini
[wave.u]
type = gaussian
amplitude = 1.0           # для вектора: 1, 0, 0
center = 0, 0, 0
width = 3e-7, 3e-7, 3e-7  # сигма по осям
```

Типы: `zero`, `constant`, `gaussian`, `plane_wave` (`wave_vector`, `phase`),
`point_source` (только скаляр, для эйконала), `from_file` (`file = ...`).
Для скалярных полей используется `amplitude.x`.

### Параметры решателей

* `[wave]`: `dt` (0 — авто по CFL), `steps`; секции `[wave.u]`, `[wave.u_dot]`.
* `[maxwell]`: `dt`, `steps`; секции `[maxwell.e]`, `[maxwell.h]`.
* `[eikonal]`: `source = x, y, z` (или `initial_t_file`), `tolerance`,
  `max_iterations`.

## Бинарный формат полей `.mxwf`

Заголовок 48 байт: magic `MXWFIELD`, версия, тип данных (float64),
число компонент (1 или 3), зарезервировано, `nx`, `ny`, `nz` (uint64,
little-endian). Далее сырые `double`: индекс `i` — самый быстрый, для вектора
подряд идут компоненты x, y, z. Текстовый конфиг хранит параметры, бинарный
формат — большие массивы полей: это быстрее и компактнее YAML/JSON.

## Текущий статус

* Реализовано: типы, сетка, центральные разности (1-я и 2-я производные,
  gradient/divergence/curl/laplacian с Dirichlet/Neumann/Periodic),
  бинарный ввод-вывод, парсер конфигов, фабрика решателей, `WaveSolver`
  (явная 3D-схема второго порядка, CFL-контроль).
* `MaxwellSolver` и `EikonalSolver` пока загружают и валидируют начальное
  состояние; численные ядра (сетка Йи и fast sweeping) — следующий этап.
* Добавлен каркас OpenGL-визуализации: окно, камера, пустая 3D-сцена области.
* Следующие шаги: отрисовка полей и объектов, размещение зарядов/объектов
  мышью «на ходу», Yee FDTD для Максвелла, fast sweeping для эйконала,
  поглощающие границы/PML, аналитические профили материалов (GRIN).
