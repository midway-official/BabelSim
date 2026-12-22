#include "description.h"

namespace babelsim::physics::transport {
namespace {
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.solver("transport", "Scalar transport: storage*dC/dt + div(phi*C) - div(D*grad(C)) = S.",
                  {TimeMethod::Euler, TimeMethod::BDF2});
    result.addScalarField("C", "1", "Transported concentration.");
    result.addVectorField("U", "m/s", "Prescribed velocity.");
    result.addFaceScalarField("phi", "m^3/s",
        "Oriented volume flux supplied by the flow solver.", FieldRole::Output);
    result.physicsNumber("storage", "1", "Constant scalar capacity.")
        .positive().example(1.0);
    result.physicsNumber("diffusivity", "m^2/s", "Scalar diffusivity.")
        .min(0).example(0.1);
    result.physicsNumber("source", "1/s",
        "Volumetric scalar source; integration is performed by equ::source.").example(1.0);
    result.addEquation("transport", "C", {"convection", "diffusion"},
                       "Prescribed velocity; no flow coupling.");
    result.boundary_types.push_back("inletOutlet");
    result.limitations = {
        "The prescribed U has fixed cell values and may use time-dependent patch values. phi is a volume flux; storage is a constant capacity.",
        "The generic tutorial uses U=0 to give the analytic source accumulation C=S*t/storage. Configure velocity and inflow/outflow boundaries together when adding convection."};
    return result;
}
} // namespace

const ModuleDescription& description() {
    static const ModuleDescription spec = makeDescription();
    return spec;
}

} // namespace babelsim::physics::transport
