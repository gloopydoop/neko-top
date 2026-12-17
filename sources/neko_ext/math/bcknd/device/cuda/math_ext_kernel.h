/**
 * @file math_ext_kernel.h
 * @copyright
 * Copyright (c) 2024-2025, The Neko-TOP Authors
 * All rights reserved.
 * 
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 * 
 *   * Redistributions of source code must retain the above copyright
 *     notice, this list of conditions and the following disclaimer.
 * 
 *   * Redistributions in binary form must reproduce the above
 *     copyright notice, this list of conditions and the following
 *     disclaimer in the documentation and/or other materials provided
 *     with the distribution.
 * 
 *   * Neither the name of the authors nor the names of its
 *     contributors may be used to endorse or promote products derived
 *     from this software without specific prior written permission.
 * 
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 * "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 * LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 * FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 * COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 * INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 * BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 * CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 * ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */


#ifndef __NEKO_CUDA_MATH_EXT_KERNELS__
#define __NEKO_CUDA_MATH_EXT_KERNELS__

/**
 * Device kernel for cadd_mask
 */
template <typename T>
__global__ void cadd_mask_kernel(
    T* __restrict__ a, const T c, const int size, int* __restrict__ mask,
    const int mask_size) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < mask_size; i += str) {
        a[mask[i]] = a[mask[i]] + c;
    }
}

/**
 * Device kernel for invcol1_mask
 */
template <typename T>
__global__ void invcol1_mask_kernel(
    T* __restrict__ a, const int size, int* __restrict__ mask,
    const int mask_size) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < mask_size; i += str) {
        a[mask[i]] = 1.0 / a[mask[i]];
    }
}

/**
 * Device kernel for col2_mask
 */
template <typename T>
__global__ void col2_mask_kernel(
    T* __restrict__ a, T* __restrict__ b, const int size,
    int* __restrict__ mask, const int mask_size) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < mask_size; i += str) {
        a[mask[i]] = a[mask[i]] * b[mask[i]];
    }
}

/**
 * Device kernel for col3_mask
 */
template <typename T>
__global__ void col3_mask_kernel(
    T* __restrict__ a, T* __restrict__ b, T* __restrict__ c, const int size,
    int* __restrict__ mask, const int mask_size) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < mask_size; i += str) {
        a[mask[i]] = b[mask[i]] * c[mask[i]];
    }
}

/**
 * Device kernel for sub3_mask
 */
template <typename T>
__global__ void sub3_mask_kernel(
    T* __restrict__ a, T* __restrict__ b, T* __restrict__ c, const int size,
    int* __restrict__ mask, const int mask_size) {

    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    const int str = blockDim.x * gridDim.x;

    for (int i = idx; i < mask_size; i += str) {
        a[mask[i]] = b[mask[i]] - c[mask[i]];
    }
}

/** Local rank-local contractions for a device vector family. */
template <typename T, typename T_acc>
__global__ void rom_glsc3_many_kernel(const T* a, const T** b, const T* c,
                                      T_acc* partial, const int j,
                                      const int n) {
    const int idx = blockIdx.x * blockDim.y + threadIdx.y;
    const int stride = blockDim.y * gridDim.x;
    const int mode = threadIdx.x;
    __shared__ T_acc sums[1024];
    T_acc sum = T_acc(0);
    if (mode < j) {
        for (int i = idx; i < n; i += stride)
            sum += static_cast<T_acc>(a[i] * b[mode][i] * c[i]);
    }
    sums[threadIdx.y * blockDim.x + mode] = sum;
    __syncthreads();
    for (int offset = blockDim.y >> 1; offset > 0; offset >>= 1) {
        if (threadIdx.y < offset)
            sums[threadIdx.y * blockDim.x + mode] +=
                sums[(threadIdx.y + offset) * blockDim.x + mode];
        __syncthreads();
    }
    if (threadIdx.y == 0 && mode < j)
        partial[blockIdx.x * j + mode] = sums[mode];
}

template <typename T_acc>
__global__ void rom_glsc3_many_reduce_kernel(T_acc* partial,
                                             const int blocks,
                                             const int j) {
    __shared__ T_acc sums[1024];
    const int mode = blockIdx.x;
    T_acc sum = T_acc(0);
    for (int i = threadIdx.x; i < blocks; i += blockDim.x)
        sum += partial[i * j + mode];
    sums[threadIdx.x] = sum;
    __syncthreads();
    for (int offset = blockDim.x >> 1; offset > 0; offset >>= 1) {
        if (threadIdx.x < offset) sums[threadIdx.x] += sums[threadIdx.x + offset];
        __syncthreads();
    }
    if (threadIdx.x == 0) partial[mode] = sums[0];
}

#endif // __NEKO_CUDA_MATH_EXT_KERNELS__
