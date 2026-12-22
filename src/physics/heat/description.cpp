#include "description.h"

namespace babelsim::physics::heat {

const ConfigurationDescription<Config>& description() {
    static const ConfigurationDescription<Config> spec = [] {
        ConfigurationDescription<Config> result;
        result.name = "heat";
        result.explanation = "Transient heat conduction: rho*cp*dT/dt - div(k*grad(T)) = Q.";
        result.addScalarField("T", "K", "Temperature.");
        result.physics("density", &Config::density)
            .unit("kg/m^3").positive().example(1).description("Constant material density.");
        result.physics("heatCapacity", &Config::heatCapacity)
            .unit("J/(kg*K)").positive().example(1).description("Specific heat capacity.");
        result.physics("conductivity", &Config::conductivity)
            .unit("W/(m*K)").min(0).example(0.1).description("Thermal conductivity.");
        result.physics("source", &Config::source)
            .unit("W/m^3").defaultValue(0).example(1)
            .description("Volumetric heat source integrated over each cell.");
        result.addEquation("temperature", "T", {"diffusion"},
            "Nonconservative capacity derivative rho*cp*dT/dt with constant capacity.");
        result.time_methods = {TimeMethod::Euler, TimeMethod::BDF2};
        result.boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
        result.limitations = {"Capacity is constant. This module does not implement d(rho*cp*T)/dt for time-varying coefficients."};
        result.supports_case_template = true;
        return result;
    }();
    return spec;
}

} // namespace babelsim::physics::heat
