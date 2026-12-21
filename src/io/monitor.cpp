#include "monitor_writer.h"

#include <iostream>
#include <type_traits>

namespace babelsim::monitor::detail {
namespace {
void printMetrics(std::initializer_list<Metric> metrics) {
    for (const auto& metric : metrics) {
        std::cout << ' ' << metric.name << '=';
        std::visit(
            [](auto value) {
                if constexpr (std::is_same_v<decltype(value), bool>)
                    std::cout << (value ? "true" : "false");
                else
                    std::cout << value;
            },
            metric.value);
    }
    std::cout << '\n';
}
} // namespace
void writeRecord(const std::string& name, std::initializer_list<Metric> metrics) {
    std::cout << name;
    printMetrics(metrics);
}
void writeIteration(const std::string& name, int index, std::initializer_list<Metric> metrics) {
    std::cout << name << ' ' << index;
    printMetrics(metrics);
}
} // namespace babelsim::monitor::detail
