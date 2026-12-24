#include "babelsim/equ.h"
#include "babelsim/geometry.h"
#include "runtime/runtime.h"
#include "babelsim/solver.h"
#include "parallel/parallel.h"
#include "parallel/mpi_support.h"
#include "internal/field_access.h"
#include "internal/backend_session.h"
#include "test_util.h"
#include <iostream>

using namespace babelsim;

void fluxContext(const Mesh& mesh) {
    const auto options = testEquationControl("flux").spatial;
    VectorField u(mesh, FieldLocation::Cell, "U", Vec3{1,0,0});
    u.boundary("plus_x") = BoundaryCondition<Vec3>::inletOutlet(Vec3{-2,0,0});
    ScalarField context(mesh, FieldLocation::Face, "phi", -1.0);
    u.setBoundaryFlux(context);
    const auto phi = math::flux(u, options);
    const auto trace = math::interpolate(u, options);
    ScalarField output(mesh, FieldLocation::Face, "output", 123.0);
    math::evaluate(math::FaceFlux{u, options}, output);
    for (Index f = 0; f < mesh.faceCount(); ++f) {
        if (!mesh.boundaryFace(f) || mesh.patchName(mesh.boundaryPatch(f)) != "plus_x") continue;
        require(near(detail::fieldData(phi)[f], dot(Vec3{-2,0,0}, mesh.faceAreaVector(f))),
                "flux lost the input's inflow context");
        require(near(detail::fieldData(trace)[f], Vec3{-2,0,0}), "flux changed inflow to outflow");
        require(near(detail::fieldData(output)[f], detail::fieldData(phi)[f]),
                "flux depends on output buffer contents");
    }
    // No prior context: owner velocity determines direction, also for corrected
    // interpolation's gradient. Poisoning the output must not choose a branch.
    VectorField initial(mesh, FieldLocation::Cell, "initial", Vec3{-1,0,0});
    initial.boundary("plus_x") = BoundaryCondition<Vec3>::inletOutlet(Vec3{-2,0,0});
    math::evaluate(math::FaceFlux{initial, options}, output);
    for (Index f = 0; f < mesh.faceCount(); ++f)
        if (mesh.boundaryFace(f) && mesh.patchName(mesh.boundaryPatch(f)) == "plus_x")
            require(near(detail::fieldData(output)[f], dot(Vec3{-2,0,0}, mesh.faceAreaVector(f))),
                    "first flux did not initialize direction from owner velocity");
}

void frozenDiffusion(const Mesh& mesh) {
    const auto V = geometry::cellVolumes(mesh);
    for (auto method : {DiffusionMethod::Orthogonal, DiffusionMethod::Corrected,
                        DiffusionMethod::LimitedCorrected}) {
        for (bool variable : {false, true}) {
            ScalarField p(mesh, FieldLocation::Cell, "p");
            for (Index patch = 0; patch < mesh.patchCount(); ++patch)
                p.setBoundary(patch, fixedValue(0.0));
            p.evaluate([](Vec3 x) { return 1 + x.x*x.y; });
            ScalarField k(mesh, FieldLocation::Cell, "k");
            k.useCalculatedBoundary();
            k.evaluate([](Vec3 x) { return 1 + 0.1*x.x; });
            auto control = testEquationControl("diffusion");
            control.spatial.diffusion = method;
            control.linear.relative_tolerance = 1e-12;
            auto a = equ::createEquation(p, control);
            if (variable) equ::laplacian(a, k, -1);
            else equ::laplacian(a, 1., -1);
            // Copy, scale and add must preserve frozen flux contributions too.
            auto combined = a.copy();
            equ::scale(combined, 0.4); equ::add(combined, a, 0.6);
            k.fill(20.0);
            require(equ::solve(combined).converged(), "diffusion solve failed");
            const auto check = [&] {
                const auto matrixFlux = equ::apply(combined, p) - combined.rhs();
                const auto recovered = V * math::div(equ::faceFlux(combined, p));
                require(math::normL2(recovered - matrixFlux) < 1e-10,
                        "recovered flux no longer belongs to the assembled matrix");
            };
            check();
            p.evaluate([](Vec3 x) { return 0.1 + 0.2*x.y*x.y; });
            check(); // Not only at a converged solution or the assembly iterate.
        }
    }
}

// Pressure solves reuse one LHS. Compare the cached face correction with a
// freshly assembled matrix on a skew mesh, for both supplied and local gradients.
void repeatedDiffusion(const Mesh& mesh) {
    for (auto method : {DiffusionMethod::Orthogonal, DiffusionMethod::Corrected,
                        DiffusionMethod::LimitedCorrected}) {
        auto control = testEquationControl("repeatedPressure");
        control.spatial.diffusion = method;
        control.linear.relative_tolerance = 1e-12;
        ScalarField p(mesh, FieldLocation::Cell, "p");
        p.boundary("minus_x") = fixedValue(0.25);
        p.boundary("plus_x") = fixedGradient(-0.125);
        p.evaluate([](Vec3 x) { return std::sin(1.7*x.x + x.y); });
        ScalarField gamma(mesh, FieldLocation::Face, "mobility");
        gamma.evaluate([](Vec3 x) { return 1.0 + 0.1*x.y; });
        ScalarField forcing(mesh, FieldLocation::Cell, "forcing");
        equ::ScalarDiffusion repeated(p, control);
        repeated.assemble(gamma);
        for (int pass = 0; pass < 3; ++pass) {
            if (pass == 2) {
                // Reassembly replaces both the fixed source and the frozen flux.
                p.boundary("minus_x") = fixedValue(0.75);
                gamma.fill(0.5);
                repeated.assemble(gamma);
                bool rejected = false;
                try {
                    (void)repeated.faceFlux();
                } catch (const std::logic_error&) {
                    rejected = true;
                }
                require(rejected, "reassembly left a stale pressure flux");
            }
            forcing.fill(pass ? -0.1 : 0.2);
            const auto gradient = math::grad(p, control.spatial);
            auto fresh = equ::createEquation(p, control);
            equ::laplacian(fresh, gamma, -1.0);
            equ::source(fresh, forcing);
            require(repeated.solve(forcing, control.linear, pass ? nullptr : &gradient).converged(),
                    "skew pressure correction did not converge");
            require(diagnostics::relativeResidual(fresh, p) < 1e-9,
                    "reused diffusion source differs from fresh assembly");
            const auto expected = equ::faceFlux(fresh, p);
            require(math::normL2(repeated.faceFlux() - expected) < 1e-10,
                    "cached non-orthogonal correction changed the recovered flux");
        }
    }
}

void courantContract(const Mesh& mesh) {
    const auto control = testEquationControl("courant");
    VectorField velocity(mesh, FieldLocation::Cell, "uniformU", Vec3{2, 0, 0});
    velocity.useCalculatedBoundary();
    const auto phi = math::flux(velocity, control.spatial);
    // Sheared unit-volume cells: only the two x-normal faces carry flux.
    const auto co = diagnostics::courantNumber(phi, 0.25);
    require(near(co.maximum, 0.5) && near(co.mean, 0.5),
            "Courant number must include boundaries and reduce owned cells once");
    const auto scaled = diagnostics::courantNumber(-3.0 * phi, 0.5);
    require(near(scaled.maximum, 3.0) && near(scaled.mean, 3.0),
            "Courant number must use absolute volumetric flux and physical dt");
}

void nonlinearPressureFlux(const Mesh& mesh) {
    ScalarField p(mesh, FieldLocation::Cell, "p"), dp(mesh, FieldLocation::Cell, "dp");
    for (Index patch = 0; patch < mesh.patchCount(); ++patch) {
        p.setBoundary(patch, fixedValue(0.0));
        dp.setBoundary(patch, fixedValue(0.0));
    }
    p.evaluate([](Vec3 x) { return std::sin(1.7*x.x + 0.3*x.y); });
    dp.evaluate([](Vec3 x) { return std::cos(0.4*x.x - 2.1*x.y); });
    const auto area = geometry::faceAreas(mesh);
    const auto sum = p + dp;
    for (auto method : {DiffusionMethod::Corrected, DiffusionMethod::LimitedCorrected}) {
        auto options = testEquationControl("pressure").spatial;
        options.diffusion = method;
        const auto flux = [&](const ScalarField& x) {
            return area * math::normalGradient(x, math::grad(x, options), options);
        };
        const double mismatch = math::normL2(flux(sum) - flux(p) - flux(dp));
        if (method == DiffusionMethod::Corrected)
            require(mismatch < 1e-10, "unlimited pressure flux must be additive");
        else
            require(mismatch > 1e-5,
                    "fixture must expose why separately limited p and dp fluxes cannot be added");
    }
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    try {
        std::vector<Vec3> vertices;
        for (int k=0;k<=1;++k) for (int j=0;j<=3;++j) for (int i=0;i<=4;++i)
            vertices.push_back({i+0.7*j, double(j), double(k)});
        const auto global = makeHexFromVertices({4,3,1}, vertices);
        const auto mesh = decompose(global, ParallelContext::world(), 3);
        auto runtime = RunTime::forMesh(mesh);
        fluxContext(mesh);
        frozenDiffusion(mesh);
        repeatedDiffusion(mesh);
        courantContract(mesh);
        nonlinearPressureFlux(mesh);
        if (primaryProcess()) std::cout << "physics_contract_test: inflow, frozen diffusion flux, Courant and nonlinear pressure flux passed\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n'; MPI_Abort(MPI_COMM_WORLD, 1);
    }
    detail::finalizeBackendSession();
    MPI_Finalize();
}
