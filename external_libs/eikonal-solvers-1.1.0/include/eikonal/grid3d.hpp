#pragma once

#include <cstddef>

namespace eikonal {

struct Grid3D {
    int nx = 0;
    int ny = 0;
    int nz = 0;
    float dx = 0.0F;
    float dy = 0.0F;
    float dz = 0.0F;
    float x0 = 0.0F;
    float y0 = 0.0F;
    float z0 = 0.0F;

    [[nodiscard]] std::size_t size() const {
        return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) *
               static_cast<std::size_t>(nz);
    }

    [[nodiscard]] std::size_t column_major_index(int ix, int iy, int iz) const {
        return static_cast<std::size_t>(iz) +
               (static_cast<std::size_t>(nz) *
                (static_cast<std::size_t>(iy) +
                 (static_cast<std::size_t>(ny) * static_cast<std::size_t>(ix))));
    }
};

} // namespace eikonal
