#include "gaussian_smoothing_3d.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <vector>


namespace {

constexpr int kLaneBlock = 32;

// Temporary storage has 32 lanes per row and may exceed the grid size.
std::size_t PackedOffset(int row)
{
    return static_cast<std::size_t>(row) * kLaneBlock;
}

// Reuse scratch space on each OpenMP worker.
thread_local std::vector<float> thread_row;
thread_local std::vector<float> thread_packed;

// Large matched windows may extend past either edge more than once.
inline int BoundaryIndex(long long index, int size, bool replicate_edges)
{
    if (replicate_edges)
        return static_cast<int>(std::clamp(index, 0LL, static_cast<long long>(size - 1)));
    if (index < 0 || index >= size) {
        const long long period = 2LL * size;
        index %= period;
        if (index < 0) index += period;
        if (index >= size) index = period - 1 - index;
    }
    return static_cast<int>(index);
}

// Filter one block of independent strided lines. Values are packed as
// [axis coordinate][lane], which keeps all inner operations contiguous and
// lets the compiler vectorize across lanes without changing the sum order of
// any individual line.
inline void CorrelatePackedBlock(
    const float* packed, const int axis_size, const int lanes,
    const float* weights, const int nw,
    float* output, int output_axis_stride, const bool replicate_edges)
{
    const int radius = nw / 2;
    for (int axis_index = 0; axis_index < axis_size; ++axis_index) {
        std::array<float, kLaneBlock> sums{};
        for (int weight_index = 0; weight_index < nw; ++weight_index) {
            const long long coordinate = static_cast<long long>(axis_index) - radius + weight_index;
            const int source_index = BoundaryIndex(coordinate, axis_size, replicate_edges);
            const float* source = packed + PackedOffset(source_index);
            const float weight = weights[weight_index];
            #pragma omp simd
            for (int lane = 0; lane < lanes; ++lane) {
                sums[lane] += source[lane] * weight;
            }
        }

        float* destination = output + axis_index * output_axis_stride;
        #pragma omp simd
        for (int lane = 0; lane < lanes; ++lane) {
            destination[lane] = sums[lane];
        }
    }
}

inline void FilterPackedAxisBlockInPlace(
    float* data, const int axis_size, int axis_stride,
    const int lane_offset, const int lanes,
    const float* weights, const int nw, float* packed, const bool replicate_edges = false)
{
    for (int axis_index = 0; axis_index < axis_size; ++axis_index) {
        const float* source = data + axis_index * axis_stride + lane_offset;
        std::copy_n(source, lanes, packed + PackedOffset(axis_index));
    }
    CorrelatePackedBlock(packed, axis_size, lanes, weights, nw,
                         data + lane_offset, axis_stride, replicate_edges);
}

int KernelSize(int dimension, float sigma, float truncate, int radius = -1)
{
    if (radius >= 0)
    {
        if (radius > (std::numeric_limits<int>::max() - 1) / 2)
            throw std::invalid_argument("Explicit Gaussian radius is too large");
        return 2 * radius + 1;
    }

    const float requested = truncate * sigma + 0.5f;
    if (requested >= dimension / 2)
        return 2 * ((dimension - 1) / 2) + 1;
    return 2 * static_cast<int>(requested) + 1;
}

std::vector<float> MakeKernel(bool enabled, int dimension, float sigma, int order,
                              float truncate, int radius = -1)
{
    if (!enabled)
        return {};
    const int size = KernelSize(dimension, sigma, truncate, radius);
    std::vector<float> kernel(size);
    Gauss::GaussianKernel1D(sigma, size / 2, kernel.data(), true, order);
    return kernel;
}

} // namespace


void Gauss::ReverseKernel(float* kernel, const int radius)
{
    std::reverse(kernel, kernel + 2 * radius + 1);
}


void Gauss::Correlate1D(const float* input, const int ni, const float* weights, const int nw, float* output,
                        const bool replicate_edges /* = false */)
{
    int i, j, shift, diff;
    // Weights array consists of two portions of elements: [size1 elements] | [size2 elements]
    int size2 = nw / 2;
    // size1 = size2 when nw is even and size1 = size2 + 1 when nw is odd
    int size1 = size2 + nw % 2;
    float sum;

    // Explicit matched radii may span both boundaries or several reflections.
    // Preserve the original fast loops for ordinary, shorter kernels.
    if (replicate_edges || nw > ni) {
        for (i = 0; i < ni; ++i) {
            sum = 0.0f;
            for (j = 0; j < nw; ++j) {
                const long long coordinate = static_cast<long long>(i) - size2 + j;
                const int source = BoundaryIndex(coordinate, ni, replicate_edges);
                sum += input[source] * weights[j];
            }
            output[i] = sum;
        }
        return;
    }

    // Left boundary
    for (i = 0; i < size2; ++i)
    {
        sum = 0.0f;
        // Sum reflected size2 - i elements
        shift = size2 - i - 1;
        #pragma omp simd reduction(+:sum)
        for (j = 0; j < size2 - i; ++j)
        {
            sum += input[shift - j] * weights[j];
        }
        // Sum other size1 + i elements
        shift = size2 - i;
        #pragma omp simd reduction(+:sum)
        for (j = size2 - i; j < nw; ++j)
        {
            sum += input[j - shift] * weights[j];
        }
        output[i] = sum;
    }

    // Inner elements
    for (i = size2; i < ni - (size1 - 1); ++i)
    {
        sum = 0.0f;
        shift = i - size2;
        #pragma omp simd reduction(+:sum)
        for (j = 0; j < nw; ++j)
        {
            sum += input[shift + j] * weights[j];
        }
        output[i] = sum;
    }

    // Right boundary
    for (i = ni - (size1 - 1); i < ni; ++i)
    {
        sum = 0.0f;
        diff = i - (ni - (size1 - 1)) + 1;
        // Sum first nw - diff elements
        shift = ni + diff - nw;
        #pragma omp simd reduction(+:sum)
        for (j = 0; j < nw - diff; ++j)
        {
            sum += input[shift + j] * weights[j];
        }
        // Sum other  elements
        shift = ni - 1 + nw - diff;
        #pragma omp simd reduction(+:sum)
        for (j = nw - diff; j < nw; ++j)
        {
            sum += input[shift - j] * weights[j];
        }
        output[i] = sum;
    }
}


// Kernel with option for reverse
void Gauss::GaussianKernel1D(const float sigma, const int radius, float* kernel, const bool reverse/* = True*/, const int order/* = 0*/)
{
    if (radius == 0 && order == 0) {
        kernel[0] = 1.0f;
        return;
    }
    // Prepare for computations
    const float sigma2 = sigma*sigma;
    const float c = -1.0f / sigma2;
    const int n = 2*radius + 1;
    float sum = 0.0f;

    int x_start = -radius;
    int x_step = 1;
    if (reverse)
    {
        x_start = radius;
        x_step = -1;
    }
    for (int i = 0; i < n; ++i) {
        const float x = x_start + i * x_step;
        const float cx = c*x;
        const float value = std::exp(0.5f*cx*x);
        kernel[i] = value;
        sum += value;
    }

    // Normalize kernel
    const float osum = 1.0f / sum;
    for (int i = 0; i < n; ++i)
    {
        kernel[i] *= osum;
    }
    // Process cases of order != 0
    if (order == 1)
    {
        for (int i = 0; i < n; ++i)
        {
            const float x = x_start + i * x_step;
            kernel[i] *= c*x; // phi'(x) = c * x * phi(x)
        }
    }
    else if (order == 2)
    {
        for (int i = 0; i < n; ++i)
        {
            const float x = x_start + i * x_step;
            const float cx = c*x;
            kernel[i] *= (c + cx*cx); // phi''(x) = (c + c^2 * x^2) * phi(x)
        }
    }
    else if (order > 2)
    {
        throw std::invalid_argument("Gaussian kernel order > 2 is not implemented yet.");
    }
}


void Gauss::GaussianFilter1D(const float* input, const int ni, const float sigma, float* output, const int order/* = 0*/, const float truncate/* = 4.0f*/)
{
    const std::vector<float> kernel = MakeKernel(true, ni, sigma, order, truncate);
    Correlate1D(input, ni, kernel.data(), static_cast<int>(kernel.size()), output);
}


void Gauss::GaussianFilter1D(const float* input, const int ni, const float* reversed_kernel, const int nk, float* output)
{
    Correlate1D(input, ni, reversed_kernel, nk, output);
}


void Gauss::GaussianFilter2D(
    const float* input, const int nx, const int ny,
    const bool smooth_x, const bool smooth_y,
    const float sigma_x, const float sigma_y,
    float* output,
    const int order_x /* = 0 */, const int order_y /* = 0 */, const float truncate /* = 4.0f */
)
{
    const std::vector<float> kernel_x = MakeKernel(smooth_x, nx, sigma_x, order_x, truncate);
    const std::vector<float> kernel_y = MakeKernel(smooth_y, ny, sigma_y, order_y, truncate);
    const int nk_x = static_cast<int>(kernel_x.size());
    const int nk_y = static_cast<int>(kernel_y.size());

    const bool aliases_input = input == output;
    #pragma omp parallel
    {
        thread_row.resize(ny);
        thread_packed.resize(PackedOffset(nx));

        // Y is contiguous, so distinct input/output arrays need no row
        // gather or scatter.
        if (smooth_y) {
            #pragma omp for schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                const int base = ix * ny;
                if (aliases_input) {
                    std::copy_n(input + base, ny, thread_row.data());
                    Correlate1D(thread_row.data(), ny, kernel_y.data(),
                                nk_y, output + base);
                } else {
                    Correlate1D(input + base, ny, kernel_y.data(),
                                nk_y, output + base);
                }
            }
        } else if (!aliases_input) {
            #pragma omp for schedule(static)
            for (int i = 0; i < nx * ny; ++i) {
                output[i] = input[i];
            }
        }

        // Filter 32 neighbouring strided lines together. Accumulation
        // order within each line is unchanged, but SIMD operates across
        // contiguous lanes.
        if (smooth_x) {
            #pragma omp for schedule(static)
            for (int iy = 0; iy < ny; iy += kLaneBlock) {
                const int lanes = std::min(kLaneBlock, ny - iy);
                FilterPackedAxisBlockInPlace(
                    output, nx, ny, iy, lanes, kernel_x.data(),
                    nk_x, thread_packed.data());
            }
        }
    }
}


void Gauss::GaussianFilter2DInPlaceBatch(
    float** arrays, const int array_count,
    const int nx, const int ny,
    const bool smooth_x, const bool smooth_y,
    const float sigma_x, const float sigma_y,
    const int order_x, const int order_y,
    const float truncate)
{
    if (array_count <= 0) {
        return;
    }

    const std::vector<float> kernel_x = MakeKernel(smooth_x, nx, sigma_x, order_x, truncate);
    const std::vector<float> kernel_y = MakeKernel(smooth_y, ny, sigma_y, order_y, truncate);
    const int nk_x = static_cast<int>(kernel_x.size());
    const int nk_y = static_cast<int>(kernel_y.size());

    #pragma omp parallel
    {
        thread_row.resize(ny);
        thread_packed.resize(PackedOffset(nx));

        for (int array_index = 0; array_index < array_count; ++array_index) {
            float* const data = arrays[array_index];

            if (smooth_y) {
                #pragma omp for schedule(static)
                for (int ix = 0; ix < nx; ++ix) {
                    float* const values = data + ix * ny;
                    std::copy_n(values, ny, thread_row.data());
                    Correlate1D(thread_row.data(), ny, kernel_y.data(), nk_y, values);
                }
            }

            if (smooth_x) {
                #pragma omp for schedule(static)
                for (int iy = 0; iy < ny; iy += kLaneBlock) {
                    const int lanes = std::min(kLaneBlock, ny - iy);
                    FilterPackedAxisBlockInPlace(
                        data, nx, ny, iy, lanes, kernel_x.data(), nk_x,
                        thread_packed.data());
                }
            }
        }
    }
}


void Gauss::GaussianFilter2DAndSecondDerivatives(
    float* input, int nx, int ny,
    float sigma_x, float sigma_y,
    float* output, float* output_dx2, float* output_dxy, float* output_dy2,
    float truncate/* = 4.0f*/
)
{
    const std::vector<float> kernel_x = MakeKernel(true, nx, sigma_x, 0, truncate);
    const std::vector<float> kernel_dx = MakeKernel(true, nx, sigma_x, 1, truncate);
    const std::vector<float> kernel_dx2 = MakeKernel(true, nx, sigma_x, 2, truncate);
    const std::vector<float> kernel_y = MakeKernel(true, ny, sigma_y, 0, truncate);
    const std::vector<float> kernel_dy = MakeKernel(true, ny, sigma_y, 1, truncate);
    const std::vector<float> kernel_dy2 = MakeKernel(true, ny, sigma_y, 2, truncate);
    const int nk_x = static_cast<int>(kernel_x.size());
    const int nk_y = static_cast<int>(kernel_y.size());

    const bool aliases_input = input == output || input == output_dx2 ||
                               input == output_dxy || input == output_dy2;
    #pragma omp parallel
    {
        thread_row.resize(ny);
        thread_packed.resize(PackedOffset(nx));

        // All Y rows are contiguous. Reuse the order-zero result for the
        // two outputs that need the same Y pass.
        #pragma omp for schedule(static)
        for (int ix = 0; ix < nx; ++ix) {
            const int base = ix * ny;
            const float* source = input + base;
            if (aliases_input) {
                std::copy_n(source, ny, thread_row.data());
                source = thread_row.data();
            }
            Correlate1D(source, ny, kernel_y.data(), nk_y, output + base);
            std::copy_n(output + base, ny, output_dx2 + base);
            Correlate1D(source, ny, kernel_dy.data(), nk_y,
                        output_dxy + base);
            Correlate1D(source, ny, kernel_dy2.data(), nk_y,
                        output_dy2 + base);
        }

        // X is strided. Blocking adjacent Y positions converts four sets
        // of gathers/scatters into contiguous SIMD operations.
        #pragma omp for schedule(static)
        for (int iy = 0; iy < ny; iy += kLaneBlock) {
            const int lanes = std::min(kLaneBlock, ny - iy);
            FilterPackedAxisBlockInPlace(output, nx, ny, iy, lanes,
                                         kernel_x.data(), nk_x,
                                         thread_packed.data());
            FilterPackedAxisBlockInPlace(output_dx2, nx, ny, iy, lanes,
                                         kernel_dx2.data(), nk_x,
                                         thread_packed.data());
            FilterPackedAxisBlockInPlace(output_dxy, nx, ny, iy, lanes,
                                         kernel_dx.data(), nk_x,
                                         thread_packed.data());
            FilterPackedAxisBlockInPlace(output_dy2, nx, ny, iy, lanes,
                                         kernel_x.data(), nk_x,
                                         thread_packed.data());
        }
    }
}


void Gauss::GaussianFilter3D(
    const float* input, const int nx, const int ny, const int nz,
    const bool smooth_x, const bool smooth_y, const bool smooth_z,
    const float sigma_x, const float sigma_y, const float sigma_z,
    float* output,
    const int order_x /* = 0 */, const int order_y /* = 0 */, const int order_z /* = 0 */,
    const float truncate /* = 4.0 */,
    const int radius_x /* = -1 */, const int radius_y /* = -1 */, const int radius_z /* = -1 */,
    const bool replicate_edges /* = false */)
{
    const std::vector<float> kernel_x = MakeKernel(smooth_x, nx, sigma_x, order_x, truncate, radius_x);
    const std::vector<float> kernel_y = MakeKernel(smooth_y, ny, sigma_y, order_y, truncate, radius_y);
    const std::vector<float> kernel_z = MakeKernel(smooth_z, nz, sigma_z, order_z, truncate, radius_z);
    const int nk_x = static_cast<int>(kernel_x.size());
    const int nk_y = static_cast<int>(kernel_y.size());
    const int nk_z = static_cast<int>(kernel_z.size());

    const int plane = ny * nz;
    const int point_count = nx * plane;
    const bool aliases_input = input == output;
    #pragma omp parallel
    {
        thread_row.resize(nz);
        thread_packed.resize(PackedOffset(std::max(nx, ny)));

        // Z is contiguous and is read directly whenever input and output
        // are distinct.
        if (smooth_z) {
            #pragma omp for schedule(static)
            for (int line = 0; line < nx * ny; ++line) {
                const int base = line * nz;
                if (aliases_input) {
                    std::copy_n(input + base, nz, thread_row.data());
                    Correlate1D(thread_row.data(), nz, kernel_z.data(), nk_z,
                                output + base, replicate_edges);
                } else {
                    Correlate1D(input + base, nz, kernel_z.data(), nk_z,
                                output + base, replicate_edges);
                }
            }
        } else if (!aliases_input) {
            #pragma omp for schedule(static)
            for (int i = 0; i < point_count; ++i) {
                output[i] = input[i];
            }
        }

        // Y-lines are grouped by contiguous Z lanes.
        if (smooth_y) {
            #pragma omp for collapse(2) schedule(static)
            for (int ix = 0; ix < nx; ++ix) {
                for (int iz = 0; iz < nz; iz += kLaneBlock) {
                    const int lanes = std::min(kLaneBlock, nz - iz);
                    FilterPackedAxisBlockInPlace(
                        output + ix * plane, ny, nz, iz, lanes,
                        kernel_y.data(), nk_y, thread_packed.data(), replicate_edges);
                }
            }
        }

        // X-lines are grouped over the flattened, contiguous YZ plane.
        if (smooth_x) {
            #pragma omp for schedule(static)
            for (int lane = 0; lane < plane; lane += kLaneBlock) {
                const int lanes = std::min(kLaneBlock, plane - lane);
                FilterPackedAxisBlockInPlace(
                    output, nx, plane, lane, lanes, kernel_x.data(), nk_x,
                    thread_packed.data(), replicate_edges);
            }
        }
    }
}


void Gauss::GaussianFilter3DInPlaceBatch(
    float** arrays, const int array_count,
    const int nx, const int ny, const int nz,
    const bool smooth_x, const bool smooth_y, const bool smooth_z,
    const float sigma_x, const float sigma_y, const float sigma_z,
    const int order_x, const int order_y, const int order_z,
    const float truncate)
{
    if (array_count <= 0) {
        return;
    }

    const std::vector<float> kernel_x = MakeKernel(smooth_x, nx, sigma_x, order_x, truncate);
    const std::vector<float> kernel_y = MakeKernel(smooth_y, ny, sigma_y, order_y, truncate);
    const std::vector<float> kernel_z = MakeKernel(smooth_z, nz, sigma_z, order_z, truncate);
    const int nk_x = static_cast<int>(kernel_x.size());
    const int nk_y = static_cast<int>(kernel_y.size());
    const int nk_z = static_cast<int>(kernel_z.size());

    const int plane = ny * nz;
    #pragma omp parallel
    {
        thread_row.resize(nz);
        thread_packed.resize(PackedOffset(std::max(nx, ny)));

        // Keeping a single parallel region for all arrays removes 18 OpenMP
        // team launches from structure-tensor smoothing.  Each pass has an
        // implicit barrier before the following axis or array begins.
        for (int array_index = 0; array_index < array_count; ++array_index) {
            float* const data = arrays[array_index];

            if (smooth_z) {
                #pragma omp for schedule(static)
                for (int line = 0; line < nx * ny; ++line) {
                    float* const values = data + line * nz;
                    std::copy_n(values, nz, thread_row.data());
                    Correlate1D(thread_row.data(), nz, kernel_z.data(), nk_z, values);
                }
            }

            if (smooth_y) {
                #pragma omp for collapse(2) schedule(static)
                for (int ix = 0; ix < nx; ++ix) {
                    for (int iz = 0; iz < nz; iz += kLaneBlock) {
                        const int lanes = std::min(kLaneBlock, nz - iz);
                        FilterPackedAxisBlockInPlace(
                            data + ix * plane, ny, nz, iz, lanes,
                            kernel_y.data(), nk_y, thread_packed.data());
                    }
                }
            }

            if (smooth_x) {
                #pragma omp for schedule(static)
                for (int lane = 0; lane < plane; lane += kLaneBlock) {
                    const int lanes = std::min(kLaneBlock, plane - lane);
                    FilterPackedAxisBlockInPlace(
                        data, nx, plane, lane, lanes, kernel_x.data(), nk_x,
                        thread_packed.data());
                }
            }
        }
    }
}
