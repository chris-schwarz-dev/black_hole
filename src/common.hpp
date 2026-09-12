#pragma once

// Single point of control for the float/double precision experiment noted
// in DESIGN.md section 8 (RTX 3050 Ti has weak FP64 throughput). Everything
// in metric/integrator/render code is written against this alias so the
// switch is one line once we've profiled and have real numbers to react to.
namespace bh {
using Real = double;
} // namespace bh

// math/metric headers are shared between plain host .cpp translation units
// (compiled by g++) and .cu translation units (compiled by nvcc). Using our
// own macro instead of raw __host__ __device__ means the host-only files
// don't need to include any CUDA headers at all.
#if defined(__CUDACC__)
#define BH_HOST_DEVICE __host__ __device__
#else
#define BH_HOST_DEVICE
#endif
