// Status codes of the C interfaces and the exception that carries them inside the C++ code.
#pragma once

#include <stdexcept>
#include <string>

namespace cuda_smarts {

/// Return codes of the `cs_*` functions that return a status.
enum Status : int {
  kStatusOk = 0,
  kStatusError = -1,    ///< any failure; the message is in `cs_last_error()`
  kStatusTooLarge = -2, ///< the launch needs more dynamic shared memory than the device allows
};

/// Error with a status code; the C interface catches it and returns the code.
class Error : public std::runtime_error {
public:
  Error(Status status, const std::string& what) : std::runtime_error(what), status_(status) {}
  Status status() const noexcept { return status_; }

private:
  Status status_;
};

} // namespace cuda_smarts
