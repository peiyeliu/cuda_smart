// Device memory with RAII: the buffer pool and DeviceBuffer<T>.
//
// Pooled form (chunks, match buffers, scratch): power-of-two size classes, one shared pool, never cudaFree after
// warm-up (cudaFree synchronises the device); a released buffer goes back to the pool. The pool is deliberately
// leaked at process exit, because the CUDA runtime may already be gone by then.
// Owning form (catalog arrays): cudaMalloc / cudaFree.
#pragma once

#include "common/status.hpp"
#include "cuda/internal/cuda_check.cuh"

#include <cuda_runtime.h>

#include <cstddef>
#include <cstdint>
#include <map>
#include <mutex>
#include <utility>

namespace cuda_smarts {
namespace cuda {

/// Size classes of the pool: powers of two from 64 KiB.
inline std::size_t pool_class(std::size_t bytes) {
  std::size_t c = std::size_t(1) << 16;
  while (c < bytes)
    c <<= 1;
  return c;
}

/// The process-wide buffer pool (thread-safe).
class BufferPool {
public:
  static BufferPool& instance() {
    static BufferPool* pool = new BufferPool(); // never destroyed (see the file comment)
    return *pool;
  }
  /// Returns a buffer of the size class of `bytes`, or nullptr when cudaMalloc fails.
  void* acquire(std::size_t bytes) {
    const std::size_t c = pool_class(bytes);
    {
      std::lock_guard<std::mutex> lock(mu_);
      auto it = free_.find(c);
      if (it != free_.end()) {
        void* p = it->second;
        free_.erase(it);
        return p;
      }
    }
    void* p = nullptr;
    if (cudaMalloc(&p, c) != cudaSuccess) {
      cudaGetLastError(); // a failed allocation must not make the next launch check fail
      return nullptr;
    }
    return p;
  }
  /// Gives a buffer obtained for `bytes` back to the pool.
  void release(void* p, std::size_t bytes) {
    if (!p)
      return;
    std::lock_guard<std::mutex> lock(mu_);
    free_.emplace(pool_class(bytes), p);
  }

private:
  BufferPool() = default;
  std::multimap<std::size_t, void*> free_;
  std::mutex mu_;
};

/// Device array of `count` elements of T. Move-only; the destructor never throws.
template <typename T> class DeviceBuffer {
public:
  DeviceBuffer() = default;
  DeviceBuffer(const DeviceBuffer&) = delete;
  DeviceBuffer& operator=(const DeviceBuffer&) = delete;
  DeviceBuffer(DeviceBuffer&& o) noexcept { swap(o); }
  DeviceBuffer& operator=(DeviceBuffer&& o) noexcept {
    if (this != &o) {
      reset();
      swap(o);
    }
    return *this;
  }
  ~DeviceBuffer() { reset(); }

  /// Pooled buffer of `count` elements (uninitialised). Throws Error when the allocation fails.
  static DeviceBuffer pooled(std::size_t count) { return make(count, true); }
  /// Owning buffer of `count` elements (uninitialised). Throws Error when the allocation fails.
  static DeviceBuffer owned(std::size_t count) { return make(count, false); }
  /// Pooled buffer filled from `host` (a null `host` or empty array leaves it uninitialised).
  static DeviceBuffer pooled_from_host(const T* host, std::size_t count) {
    return from_host(host, count, true);
  }
  /// Owning buffer filled from `host`.
  static DeviceBuffer owned_from_host(const T* host, std::size_t count) {
    return from_host(host, count, false);
  }
  /// Takes over a pooled allocation made by BufferPool::acquire for `bytes` bytes.
  static DeviceBuffer adopt_pooled(void* p, std::size_t bytes) {
    DeviceBuffer b;
    b.ptr_ = static_cast<T*>(p);
    b.bytes_ = bytes;
    b.pooled_ = true;
    return b;
  }

  T* get() const { return ptr_; }
  std::size_t bytes() const { return bytes_; }
  explicit operator bool() const { return ptr_ != nullptr; }

  /// Frees (owning) or returns to the pool (pooled); safe to call twice.
  void reset() noexcept {
    if (ptr_) {
      if (pooled_)
        BufferPool::instance().release(ptr_, bytes_);
      else
        cudaFree(ptr_);
    }
    ptr_ = nullptr;
    bytes_ = 0;
  }

private:
  static DeviceBuffer make(std::size_t count, bool pooled) {
    // An empty array still gets 4 bytes, so that its pointer is valid.
    const std::size_t bytes = count > 0 ? count * sizeof(T) : 4;
    DeviceBuffer b;
    void* p = nullptr;
    if (pooled) {
      p = BufferPool::instance().acquire(bytes);
    } else if (cudaMalloc(&p, bytes) != cudaSuccess) {
      cudaGetLastError();
      p = nullptr;
    }
    if (!p)
      throw Error(kStatusError, "cudaMalloc failed for " + std::to_string(bytes) + " bytes");
    b.ptr_ = static_cast<T*>(p);
    b.bytes_ = bytes;
    b.pooled_ = pooled;
    return b;
  }
  static DeviceBuffer from_host(const T* host, std::size_t count, bool pooled) {
    DeviceBuffer b = make(count, pooled);
    if (host && count)
      CUDA_CHECK(cudaMemcpy(b.ptr_, host, count * sizeof(T), cudaMemcpyHostToDevice));
    return b;
  }
  void swap(DeviceBuffer& o) noexcept {
    std::swap(ptr_, o.ptr_);
    std::swap(bytes_, o.bytes_);
    std::swap(pooled_, o.pooled_);
  }

  T* ptr_ = nullptr;
  std::size_t bytes_ = 0;
  bool pooled_ = false;
};

/// A CUDA event that is destroyed with the object.
class DeviceEvent {
public:
  DeviceEvent() { CUDA_CHECK(cudaEventCreate(&ev_)); }
  DeviceEvent(const DeviceEvent&) = delete;
  DeviceEvent& operator=(const DeviceEvent&) = delete;
  ~DeviceEvent() { cudaEventDestroy(ev_); }
  cudaEvent_t get() const { return ev_; }
  void record() const { CUDA_CHECK(cudaEventRecord(ev_)); }
  void synchronize() const { CUDA_CHECK(cudaEventSynchronize(ev_)); }
  /// Milliseconds between two recorded events.
  static float elapsed_ms(const DeviceEvent& a, const DeviceEvent& b) {
    float ms = 0;
    CUDA_CHECK(cudaEventElapsedTime(&ms, a.ev_, b.ev_));
    return ms;
  }

private:
  cudaEvent_t ev_ = nullptr;
};

} // namespace cuda
} // namespace cuda_smarts
