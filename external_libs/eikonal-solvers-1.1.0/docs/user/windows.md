# Сборка на Windows

Целевые варианты: Windows x64, MSVC из Visual Studio 2022 и MinGW-w64 GCC из MSYS2 UCRT64.
Работоспособность на Windows пока не подтверждена. Доступны следующие конфигурации сборки.

## MSVC

В терминале разработчика Visual Studio с установленными средствами разработки C++:

```powershell
cmake --preset windows-msvc
cmake --build --preset windows-msvc
.\build\windows-msvc\examples\Release\eikonal_multiple_sources_2d.exe
.\build\windows-msvc\examples\Release\eikonal_delayed_sources_2d.exe
```

Для сборки тестов нужен полный репозиторий и GoogleTest. Если используется vcpkg,
до первого конфигурирования:

```powershell
cmake --preset windows-msvc -DEIKONAL_BUILD_TESTS=ON "-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" -DVCPKG_MANIFEST_FEATURES=dev
cmake --build --preset windows-msvc
ctest --preset windows-msvc
```

## MSYS2 UCRT64

Открыть терминал UCRT64 и установить инструменты из того же окружения:

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja
cmake --preset windows-ucrt64
cmake --build --preset windows-ucrt64
./build/windows-ucrt64/examples/eikonal_multiple_sources_2d.exe
./build/windows-ucrt64/examples/eikonal_delayed_sources_2d.exe
```

Для тестов из полного репозитория:

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-gtest
cmake --preset windows-ucrt64 -DEIKONAL_BUILD_TESTS=ON
cmake --build --preset windows-ucrt64
ctest --preset windows-ucrt64
```

MinGW CMake создаёт обычную Windows-библиотеку. Не смешивать его с CMake из окружения MSYS,
предназначенным для программ с POSIX-слоем MSYS2. Инструменты одного каталога сборки должны
принадлежать одному выбранному окружению.

## Подключение исходников к приложению

Поместить исходники в `thirdparty/eikonal-solvers` и добавить в CMake приложения:

```cmake
add_subdirectory(thirdparty/eikonal-solvers)
target_link_libraries(my_application PRIVATE eikonal::eikonal)
```

Приложение и библиотека собираются одним компилятором. Python, GoogleTest и Google Benchmark
не нужны для обычного подключения. В полном репозитории проверочные проекты находятся
в `tests/package_smoke`:

```powershell
cmake -S tests/package_smoke/subproject -B build/windows-smoke -G "Visual Studio 17 2022" -A x64 "-DEIKONAL_SOURCE_DIR=$($PWD.Path)"
cmake --build build/windows-smoke --config Release
.\build\windows-smoke\Release\eikonal_subproject_smoke.exe
```

В терминале UCRT64 выполнить отдельную проверку подпроекта:

```bash
cmake -S tests/package_smoke/subproject -B build/windows-ucrt64-smoke -G Ninja -DCMAKE_BUILD_TYPE=Release -DEIKONAL_SOURCE_DIR="$PWD"
cmake --build build/windows-ucrt64-smoke
./build/windows-ucrt64-smoke/eikonal_subproject_smoke.exe
```
