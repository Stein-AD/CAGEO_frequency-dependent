# Vendored HighFive и HDF5

Эта папка содержит минимальный набор файлов для подключения HighFive к CMake-проекту по относительному пути. Вложенный `CMakeLists.txt` объявляет цели `HighFive::HighFive` и `HDF5::HDF5`; пути внутри него вычисляются относительно самой папки, поэтому её можно переносить вместе с проектом.

## Подключение

Папка создана в `D:/sasha/Libs/external_lib`. Например, если проект находится рядом — в `D:/sasha/MyProject` — подключите её относительным путём в `CMakeLists.txt` проекта:

```cmake
add_subdirectory("../Libs/external_lib" "${CMAKE_CURRENT_BINARY_DIR}/external_lib")

add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE HighFive::HighFive)
```

Если скопируете `external_lib` непосредственно в корень проекта, достаточно `add_subdirectory(external_lib)`.

В коде:

```cpp
#include <highfive/highfive.hpp>
```

Собирайте проект 64-разрядным MinGW toolchain, совместимым с этим пакетом. DLL находится в `external_lib/HDF5/bin/libhdf5.dll`. Для запуска добавьте эту папку в `PATH`, либо скопируйте DLL рядом с `.exe` из шага CMake:

```cmake
add_custom_command(TARGET my_app POST_BUILD
  COMMAND ${CMAKE_COMMAND} -E copy_if_different
    "$<TARGET_FILE:HDF5::HDF5>"
    "$<TARGET_FILE_DIR:my_app>"
)
```

## Содержимое

- `HighFive/include/highfive/` — заголовки HighFive 3.3.0.
- `HDF5/include/` — заголовки HDF5 2.2.0.
- `HDF5/lib/libhdf5.dll.a` — import library для MinGW-линковки.
- `HDF5/bin/libhdf5.dll` — runtime DLL.
- `HDF5/share/libhdf5.settings` — параметры исходной сборки.
- `HighFive/LICENSE`, `HDF5/LICENSE` — лицензии библиотек.

Сборка HDF5 последовательная: MPI, zlib и SZIP не включены. Дополнительные библиотеки HDF5, утилиты, исходники и build-каталоги сюда не копировались.
