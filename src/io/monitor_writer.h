#pragma once

#include "babelsim/monitor.h"

namespace babelsim::monitor::detail {
void writeRecord(const std::string&, std::initializer_list<Metric>);
void writeIteration(const std::string&, int index, std::initializer_list<Metric>);
} // namespace babelsim::monitor::detail
