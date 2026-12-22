#pragma once

#include "babelsim/model_description.h"

namespace babelsim::physics::transport {

struct Config {
    double storage;
    double diffusivity;
    double source;
};

const ConfigurationDescription<Config>& description();

} // namespace babelsim::physics::transport
