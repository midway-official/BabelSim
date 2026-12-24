#include "babelsim/monitor.h"
#include "babelsim/solver.h"
#include "runtime/runtime.h"
#include "io/monitor_writer.h"
#include <stdexcept>

namespace babelsim::monitor {
Reporter::Reporter(const char* name, int interval) : name_(name ? name : ""), interval_(interval) {
    if (!name || interval <= 0)
        throw std::invalid_argument("invalid reporter configuration");
}
void Reporter::record(std::initializer_list<Metric> metrics) const {
    if (!primaryProcess())
        return;
    detail::writeRecord(name_, metrics);
}
void Reporter::iteration(int index, int limit, bool urgent,
                         std::initializer_list<Metric> metrics) const {
    RunTime::current().recordIteration();
    if (!primaryProcess() || !(index == 1 || index % interval_ == 0 || urgent || index == limit))
        return;
    detail::writeIteration(name_, index, metrics);
}
} // namespace babelsim::monitor
