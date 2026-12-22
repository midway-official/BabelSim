#include "description.h"

namespace babelsim::physics::heat {
namespace {
ModuleDescription makeDescription() {
    ModuleDescription result;
    result.solver("heat", "Transient heat conduction: rho*cp*dT/dt - div(k*grad(T)) = Q.",
                  {TimeMethod::Euler, TimeMethod::BDF2});
    result.addScalarField("T", "K", "Temperature.");
    result.physicsNumber("density", "kg/m^3", "Constant material density.")
        .positive().example(1.0);
    result.physicsNumber("heatCapacity", "J/(kg*K)", "Specific heat capacity.")
        .positive().example(1.0);
    result.physicsNumber("conductivity", "W/(m*K)", "Thermal conductivity.")
        .min(0).example(0.1);
    result.physicsNumber("source", "W/m^3", "Volumetric heat source integrated over each cell.")
        .defaultValue(0.0).example(1.0);
    result.addEquation("temperature", "T", {"diffusion"},
                       "Nonconservative capacity derivative rho*cp*dT/dt with constant capacity.");
    result.limitations = {
        "Capacity is constant. This module does not implement d(rho*cp*T)/dt for time-varying coefficients."};
    return result;
}
} // namespace

const ModuleDescription& description() {
    static const ModuleDescription spec = makeDescription();
    return spec;
}

} // namespace babelsim::physics::heat
