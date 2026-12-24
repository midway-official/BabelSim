#pragma once

#include "internal/compute_backend.h"

namespace babelsim::detail {

// One run owns the backend and reusable work fields. Operator signatures are
// declared only in the public frontend, never repeated on this context.
class FvmExecution {
    const Mesh& m_mesh;
    std::unique_ptr<ComputeBackend> m_backend;

public:
    FvmExecution(const Mesh&, std::unique_ptr<ComputeBackend>);
    ComputeBackend& backend() const { return *m_backend; }
    const Mesh& mesh() const { return m_mesh; }
    PerformanceCounters performance() const { return m_backend->performance(); }

    VectorField gradient_workspace;
    ScalarField face_coefficient_workspace;
    ScalarField face_flux_workspace;
};

FvmExecution& execution();

} // namespace babelsim::detail
