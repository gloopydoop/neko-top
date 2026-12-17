/**
 * @file math_ext.hip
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

// System includes
#include <stdio.h>
#include <stdlib.h>
#include <algorithm>
#include <vector>

// Device includes
#include <hip/hip_runtime.h>

// Neko includes
#include <neko/device/device_config.h>
#include <neko/device/hip/check.h>
#include <neko/math/bcknd/device/device_mpi_op.h>
#include <neko/math/bcknd/device/device_mpi_reduce.h>

// Local includes
#include "math_ext_kernel.h"

namespace {
real_xp* rom_local_redbuf = nullptr;
size_t rom_local_redbuf_capacity = 0;

void rom_local_redbuf_reserve(size_t count) {
    if (count <= rom_local_redbuf_capacity) return;
    if (rom_local_redbuf != nullptr) HIP_CHECK(hipFree(rom_local_redbuf));
    HIP_CHECK(hipMalloc(reinterpret_cast<void**>(&rom_local_redbuf),
                        count * sizeof(real_xp)));
    rom_local_redbuf_capacity = count;
}
}

extern "C" {

/** Fortran wrapper for cadd_mask
 * Add a scalar to vector \f$ a_i = a_i + s, for i \in mask \f$
 */
void hip_cadd_mask(void* a, real* c, int* size, int* mask, int* mask_size) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*mask_size) + 1024 - 1) / 1024, 1, 1);

    if(*mask_size == 0) return;
    hipLaunchKernelGGL(cadd_mask_kernel<real>, nblcks, nthrds, 0,
         (hipStream_t)glb_cmd_queue, (real*)a, *c, *size, mask, *mask_size);
    HIP_CHECK(hipGetLastError());
}

/** Fortran wrapper for invcol1_mask
 * Invert elements of vector \f$ a_i = 1.0 / a_i, for i \in mask \f$
 */
void hip_invcol1_mask(void* a, int* size, int* mask, int* mask_size) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*mask_size) + 1024 - 1) / 1024, 1, 1);

    if(*mask_size == 0) return;
    hipLaunchKernelGGL(invcol1_mask_kernel<real>, nblcks, nthrds, 0,
         (hipStream_t)glb_cmd_queue, (real*)a, *size, mask, *mask_size);
    HIP_CHECK(hipGetLastError());
}

/** Fortran wrapper for col2_mask
 * Invert elements of vector \f$ a_i = b_i * c_i, for i \in mask \f$
 */
void hip_col2_mask(void* a, void* b, int* size, int* mask, int* mask_size) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*mask_size) + 1024 - 1) / 1024, 1, 1);

    if(*mask_size == 0) return;
    hipLaunchKernelGGL(col2_mask_kernel<real>, nblcks, nthrds, 0,
         (hipStream_t)glb_cmd_queue,
         (real*)a, (real*)b, *size, mask, *mask_size);
    HIP_CHECK(hipGetLastError());
}

/** Fortran wrapper for col3_mask
 * Invert elements of vector \f$ a_i = b_i * c_i, for i \in mask \f$
 */
void hip_col3_mask(
    void* a, void* b, void* c, int* size, int* mask, int* mask_size) {

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*mask_size) + 1024 - 1) / 1024, 1, 1);

    if(*mask_size == 0) return;
    hipLaunchKernelGGL(col3_mask_kernel<real>, nblcks, nthrds, 0,
         (hipStream_t)glb_cmd_queue,
         (real*)a, (real*)b, (real*)c, *size, mask, *mask_size);
    HIP_CHECK(hipGetLastError());
}

/** Fortran wrapper for sub3_mask
 * Invert elements of vector \f$ a_i = b_i * c_i, for i \in mask \f$
 */
void hip_sub3_mask(
    void* a, void* b, void* c, int* size, int* mask, int* mask_size) {

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*mask_size) + 1024 - 1) / 1024, 1, 1);

    if(*mask_size == 0) return;
    hipLaunchKernelGGL(sub3_mask_kernel<real>, nblcks, nthrds, 0,
         (hipStream_t)glb_cmd_queue,
         (real*)a, (real*)b, (real*)c, *size, mask, *mask_size);
    HIP_CHECK(hipGetLastError());
}

/** Batched local weighted contractions; MPI reduction is owned by ROM assembly. */
void hip_rom_glsc3_many_local(real* h, void* a, void* b, void* c,
                              int* j, int* n) {
    if (*j < 1 || *n < 0) return;
    if (*n == 0) {
        std::fill(h, h + *j, real(0));
        return;
    }
    int pow2 = 1;
    while (pow2 < *j) pow2 <<= 1;
    if (pow2 > 1024) return;
    const int nt = 1024 / pow2;
    const int nb = (*n + nt - 1) / nt;
    const size_t count = size_t(*j) * size_t(nb);
    std::vector<real_xp> results(*j);
    rom_local_redbuf_reserve(count);
    const dim3 threads(pow2, nt, 1);
    const dim3 blocks(nb, 1, 1);
    hipLaunchKernelGGL(HIP_KERNEL_NAME(rom_glsc3_many_kernel<real, real_xp>),
                       blocks, threads, 0, (hipStream_t)glb_cmd_queue,
                       (const real*)a, (const real**)b, (const real*)c,
                       rom_local_redbuf, *j, *n);
    HIP_CHECK(hipGetLastError());
    hipLaunchKernelGGL(HIP_KERNEL_NAME(rom_glsc3_many_reduce_kernel<real_xp>),
                       dim3(*j, 1, 1), dim3(1024, 1, 1), 0,
                       (hipStream_t)glb_cmd_queue, rom_local_redbuf, nb, *j);
    HIP_CHECK(hipGetLastError());
    HIP_CHECK(hipMemcpyAsync(results.data(), rom_local_redbuf,
                             size_t(*j) * sizeof(real_xp),
                             hipMemcpyDeviceToHost, (hipStream_t)glb_cmd_queue));
    HIP_CHECK(hipStreamSynchronize((hipStream_t)glb_cmd_queue));
    for (int i = 0; i < *j; ++i) h[i] = static_cast<real>(results[i]);
}
}
