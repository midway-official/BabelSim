#pragma once

namespace babelsim::detail {

// 可选的进程级清理。后端在取得资源所有权时登记，应用销毁最后一个 Case 后、
// 退出 MPI 前调用。无进程级资源的后端只需提供 makeComputeBackend。
inline void (*backend_finalizer)() = nullptr;

inline void finalizeBackendSession() {
    if (backend_finalizer) {
        backend_finalizer();
        backend_finalizer = nullptr;
    }
}

} // namespace babelsim::detail
