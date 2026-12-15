#pragma once
#include <cmath>
#include <stdexcept>
#include <omp.h>
#include <time.h>


namespace Gauss
{
    void ReverseKernel(float* kernel, const int radius);
    
    /**
     * @brief Calculate a 1D correlation
     * 
     * @param input Input array
     * @param ni Number of elements in input array
     * @param weights 1D sequence of numbers
     * @param nw Number of weights
     * @param output Output array with the correlation result.
     * It is assumed that this array is already created and has the same size as input array
     * 
     * @note It is assumed that the input array is extended beyond the boundaries in
     * "reflect" mode which behaves as follows: (d c b a | a b c d | d c b a),
     * where "a b c d" is input array
     */
    void Correlate1D(const float* input, const int ni, const float* weights, const int nw, float* output,
                     const bool replicate_edges = false);


    // /**
    //  * @brief Computes a 1D Gaussian convolution kernel
    //  * 
    //  * @param sigma Standard deviation for Gaussian kernel
    //  * @param radius Radius of Gaussian kernel
    //  * @param kernel Array of size (2*radius + 1) which will be filled with kernel values
    //  * It is assumed that this array is already created and has the size of (2*radius + 1) elements
    //  * @param order An order of 0 corresponds to convolution with a Gaussian kernel.
    //  * A positive order corresponds to convolution with that derivative of a Gaussian. Default is 0.
    //  * Only values of order = 0, 1, 2 are implemented now
    //  */
    // void GaussianKernel1D(float sigma, int radius, float* kernel, int order = 0);


    /**
     * @brief Computes a 1D Gaussian convolution kernel
     * 
     * @param sigma Standard deviation for Gaussian kernel
     * @param radius Radius of Gaussian kernel
     * @param kernel Array of size (2*radius + 1) which will be filled with kernel values
     * It is assumed that this array is already created and has the size of (2*radius + 1) elements
     * @param reverse Option to fill kernel in reverse order (reverse order - from right to left) 
     * @param order An order of 0 corresponds to convolution with a Gaussian kernel.
     * A positive order corresponds to convolution with that derivative of a Gaussian. Default is 0.
     * Only values of order = 0, 1, 2 are implemented now
     */
    void GaussianKernel1D(const float sigma, const int radius, float* kernel, const bool reverse = true, const int order = 0);
    

    /**
     * @brief Apply Gaussian smoothing to 1D array
     * 
     * @param input Input array
     * @param ni Number of elements in input array
     * @param sigma Standard deviation for Gaussian kernel
     * @param output Output array with the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * @param order An order of 0 corresponds to convolution with a Gaussian kernel.
     * A positive order corresponds to convolution with that derivative of a Gaussian. Default is 0.
     * Only values of order = 0, 1, 2 are implemented now
     * @param truncate Truncate the filter at this many standard deviations. Default is 4.0
     */
    void GaussianFilter1D(const float* input, const int ni, const float sigma, float* output, const int order = 0, const float truncate = 4.0f);
    

    /**
     * @brief Apply Gaussian smoothing to 1D array
     * 
     * @param input Input array
     * @param ni Number of elements in input array
     * @param reversed_kernel Array with Gaussian kernel in reversed order. Reversed is because of implementation
     * @param nk Number of elements in kernel array
     * @param output array with the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * 
     * @note This function will be faster if you need to compute Gaussian smoothing many times with the same kernel
     */
    void GaussianFilter1D(const float* input, const int ni, const float* reversed_kernel, const int nk, float* output);

    
    /**
     * @brief Apply Gaussian smoothing to 2D array
     * 
     * @param input Input array
     * @param nx Number of elements in x direction (slow index)
     * @param ny Number of elements in y direction (fast index)
     * @param sigma_x Standard deviation for Gaussian kernel for x axis
     * @param sigma_y Standard deviation for Gaussian kernel for x axis
     * @param output array with the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * @param order_x An order of 0 corresponds to convolution with a Gaussian kernel along x axis.
     * A positive order corresponds to convolution with that derivative of a Gaussian. Default is 0.
     * Only values of order = 0, 1, 2 are implemented now
     * @param order_y Same as @b order_x but for y axis.
     * @param truncate Truncate the filter at this many standard deviations. Default is 4.0
     */
    void GaussianFilter2D(
        const float* input, const int nx, const int ny,
        const bool smooth_x, const bool smooth_y,
        const float sigma_x, const float sigma_y,
        float* output,
        const int order_x = 0, const int order_y = 0, const float truncate = 4.0f
    );

    /**
     * @brief Filter several equally-sized 2D arrays in place while reusing
     *        Gaussian kernels, the OpenMP team and per-thread buffers.
     */
    void GaussianFilter2DInPlaceBatch(
        float** arrays, const int array_count,
        const int nx, const int ny,
        const bool smooth_x, const bool smooth_y,
        const float sigma_x, const float sigma_y,
        const int order_x = 0, const int order_y = 0,
        const float truncate = 4.0f
    );


    /**
     * @brief Apply Gaussian smoothing to 2D array
     * 
     * @param input Input array
     * @param nx Number of elements in x direction (slow index)
     * @param ny Number of elements in y direction (fast index)
     * @param sigma_x Standard deviation for Gaussian kernel for x axis
     * @param sigma_y Standard deviation for Gaussian kernel for x axis
     * @param output array with the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * @param output_dx2 array with the d2/dx2 derivative of the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * @param output_dxy array with the d2/dxy derivative of the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * @param output_dy2 array with the d2/dy2 derivative of the smoothed data.
     * It is assumed that this array is already created and has the same size as input array
     * @param truncate Truncate the filter at this many standard deviations. Default is 4.0
     */
    void GaussianFilter2DAndSecondDerivatives(
        float* input, int nx, int ny,
        float sigma_x, float sigma_y,
        float* output, float* output_dx2, float* output_dxy, float* output_dy2,
        float truncate = 4.0f
    );


        /**
     * @brief Apply Gaussian smoothing to 3D array
     * 
     * @param input Input array (size nx * ny * nz)
     * @param nx Number of elements in x direction (slowest index)
     * @param ny Number of elements in y direction (middle index)
     * @param nz Number of elements in z direction (fastest index)
     * @param smooth_x Perform (or not) smoothing along x-axis
     * @param smooth_y Perform (or not) smoothing along y-axis
     * @param smooth_z Perform (or not) smoothing along z-axis
     * @param sigma_x Standard deviation for Gaussian kernel along x axis
     * @param sigma_y Standard deviation for Gaussian kernel along y axis
     * @param sigma_z Standard deviation for Gaussian kernel along z axis
     * @param output Output array with smoothed data (same size as input)
     * @param order_x Derivative order along x (0,1,2)
     * @param order_y Derivative order along y (0,1,2)
     * @param order_z Derivative order along z (0,1,2)
     * @param truncate Truncate filter at this many standard deviations (default 4.0)
     * @param radius_x/y/z Explicit axis radii; -1 keeps the ordinary truncate rule.
     * Explicit radii are not capped by the grid size.
     * @param replicate_edges true: repeat nearest edge values; false: reflect (default).
     */
    void GaussianFilter3D(
        const float* input, const int nx, const int ny, const int nz,
        const bool smooth_x, const bool smooth_y, const bool smooth_z,
        const float sigma_x, const float sigma_y, const float sigma_z,
        float* output,
        const int order_x = 0, const int order_y = 0, const int order_z = 0,
        const float truncate = 4.0f,
        const int radius_x = -1, const int radius_y = -1, const int radius_z = -1,
        const bool replicate_edges = false
    );

    /**
     * @brief Smooth several equally-sized 3D arrays with one shared set of
     *        Gaussian kernels and one OpenMP region.
     *
     * Arrays are filtered in place. Kernels, the OpenMP team and small
     * per-thread line buffers are reused by all entries.
     */
    void GaussianFilter3DInPlaceBatch(
        float** arrays, const int array_count,
        const int nx, const int ny, const int nz,
        const bool smooth_x, const bool smooth_y, const bool smooth_z,
        const float sigma_x, const float sigma_y, const float sigma_z,
        const int order_x = 0, const int order_y = 0, const int order_z = 0,
        const float truncate = 4.0f
    );
};  // namespace Gauss
