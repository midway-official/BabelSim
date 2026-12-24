#pragma once

#include "babelsim/config.h"
#include "babelsim/equation_control.h"

namespace babelsim::io {
EquationControl readEquationOptions(const Methods&, const Parameters&, const std::string&,
                                    const std::vector<std::string>& terms);
} // namespace babelsim::io
