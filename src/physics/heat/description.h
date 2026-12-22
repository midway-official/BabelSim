#pragma once

#include "babelsim/model_description.h"

namespace babelsim::physics::heat {

struct Config {
    double density;
    double heatCapacity;
    double conductivity;
    double source;
};

const ConfigurationDescription<Config>& description();

} // namespace babelsim::physics::heat
