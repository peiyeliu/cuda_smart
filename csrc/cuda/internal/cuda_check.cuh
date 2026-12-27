// Checked CUDA calls: a failing call raises cuda_smarts::Error, which the C interface turns into a status code and a
// message (cs_last_error). A launch is checked with cudaGetLastError(): it adds no synchronisation.
#pragma once

#include "common/status.hpp"

#include <cuda_runtime.h>

#include <string>

namespace cuda_smarts {
namespace cuda {

/// Builds the message of a failed CUDA call.
inline std::string cuda_error_message(cudaError_t err, const char* what, const char* file,
                                      int line) {
  return std::string("CUDA error in ") + what + " (" + file + ":" + std::to_string(line) +
         "): " + cudaGetErrorString(err);
}

/// Throws Error when `call` does not return cudaSuccess.
#define CUDA_CHECK(call)                                                                           \
  do {                                                                                             \
    const cudaError_t cuda_check_err_ = (call);                                                    \
    if (cuda_check_err_ != cudaSuccess)                                                            \
      throw ::cuda_smarts::Error(                                                                  \
          ::cuda_smarts::kStatusError,                                                             \
          ::cuda_smarts::cuda::cuda_error_message(cuda_check_err_, #call, __FILE__, __LINE__));    \
  } while (0)

/// Checks the last asynchronous error, after a kernel launch.
#define CUDA_CHECK_LAST() CUDA_CHECK(cudaGetLastError())

} // namespace cuda
} // namespace cuda_smarts
