#include "description.h"

namespace babelsim::physics::transient_simple {

const ConfigurationDescription<physics::simple::Config>& description() {
    static const ConfigurationDescription<physics::simple::Config> spec = [] {
        auto result = simple::description();
        result.name = "transientSimple";
        result.explanation = "Transient incompressible SIMPLE coupling.";
        result.time_methods = {TimeMethod::Euler, TimeMethod::BDF2};
        return result;
    }();
    return spec;
}

} // namespace babelsim::physics::transient_simple
