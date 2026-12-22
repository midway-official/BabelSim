#pragma once

#include "babelsim/model_description.h"

namespace babelsim::rans {

const ModuleDescription& spalartAllmarasDescription();
const ModuleDescription& kOmegaDescription();
const ModuleDescription& kEpsilonDescription();

} // namespace babelsim::rans
