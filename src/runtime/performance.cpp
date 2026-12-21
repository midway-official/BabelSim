#include "case_state.h"
#include "internal/performance_fields.h"

namespace babelsim {
namespace {
PerformanceCounters maximumPerformance(const PerformanceCounters& local,
                                       const ParallelContext& parallel) {
    std::array<double, detail::performance_counters.size() + detail::performance_timers.size() + 2>
        values{}, maxima{};
    std::size_t index = 0;
    for (auto field : detail::performance_counters)
        values[index++] = static_cast<double>(local.*field.member);
    for (auto field : detail::performance_timers)
        values[index++] = local.*field.member;
    values[index++] = static_cast<double>(local.reported_iteration_intervals);
    values[index] = local.iteration_compute_seconds;
    parallel.maximum(values.data(), maxima.data(), static_cast<int>(values.size()));
    PerformanceCounters result;
    index = 0;
    for (auto field : detail::performance_counters)
        result.*field.member = static_cast<std::uint64_t>(maxima[index++]);
    for (auto field : detail::performance_timers)
        result.*field.member = maxima[index++];
    result.reported_iteration_intervals = static_cast<std::uint64_t>(maxima[index++]);
    result.iteration_compute_seconds = maxima[index];
    result.equation_systems = local.equation_systems;
    return result;
}
} // namespace

PerformanceCounters Case::performance() const {
    const auto& state = *m_implementation;
    return maximumPerformance(state.run_time.performance(), state.parallel);
}
PerformanceCounters Case::localPerformance() const {
    return m_implementation->run_time.performance();
}
} // namespace babelsim
