#pragma once

#include "babelsim/model_description.h"
#include "config.h"

namespace babelsim::rans {

const ConfigurationDescription<SAConfig>& spalartAllmarasDescription();
const ConfigurationDescription<KOmegaConfig>& kOmegaDescription();
const ConfigurationDescription<KEpsilonConfig>& kEpsilonDescription();

} // namespace babelsim::rans
