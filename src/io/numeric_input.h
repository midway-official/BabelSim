#pragma once

#include <charconv>
#include <cmath>
#include <string_view>
#include <type_traits>

namespace babelsim::detail {

// Whitespace-separated mesh and field data. Views never outlive the line
// buffer. from_chars does not skip whitespace or accept a leading '+'.
class NumericInput {
public:
    explicit NumericInput(std::string_view text = {}) : remaining_(text) {}

    bool empty() {
        while (!remaining_.empty() && space(remaining_.front()))
            remaining_.remove_prefix(1);
        return remaining_.empty();
    }

    std::string_view word() {
        empty();
        std::size_t n = 0;
        while (n < remaining_.size() && !space(remaining_[n])) ++n;
        const auto token = remaining_.substr(0, n);
        remaining_.remove_prefix(n);
        return token;
    }

    template<class T>
    bool number(T& value) {
        if (empty()) return false;
        const char* first = remaining_.data();
        const char* last = first + remaining_.size();
        if (*first == '+' && (++first == last || *first == '-')) return false;
        const auto result = std::from_chars(first, last, value);
        if (result.ec != std::errc{} || (result.ptr != last && !space(*result.ptr)))
            return false;
        if constexpr (std::is_floating_point_v<T>)
            if (!std::isfinite(value)) return false;
        remaining_.remove_prefix(result.ptr - remaining_.data());
        return true;
    }

private:
    static bool space(char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }
    std::string_view remaining_;
};

} // namespace babelsim::detail
