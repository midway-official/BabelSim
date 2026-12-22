#pragma once

#include "babelsim/model_description.h"

namespace babelsim::physics::scalar_decay {

struct Config {
    double diffusivity;
    double decay_rate;
    double source;
};

const ConfigurationDescription<Config>& description();

} // namespace babelsim::physics::scalar_decay
