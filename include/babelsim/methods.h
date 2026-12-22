#pragma once

#include <string>
#include <optional>
#include <map>
#include <stdexcept>

namespace babelsim {

enum class InterpolationMethod {
    Linear,
    Corrected,
};

enum class GradientMethod {
    GreenGauss,
    LeastSquares,
};

enum class ConvectionMethod {
    Upwind,
    LinearUpwind,
    Central,
};

enum class DiffusionMethod {
    Orthogonal,
    Corrected,
    LimitedCorrected,
};

enum class TimeMethod {
    Steady,
    Euler,
    BDF2,
};

inline const char* timeMethodName(TimeMethod method) {
    switch (method) {
    case TimeMethod::Steady: return "steady";
    case TimeMethod::Euler: return "euler";
    case TimeMethod::BDF2: return "bdf2";
    }
    throw std::invalid_argument("invalid time method");
}

// Unset options inherit from the next less specific scope. Only resolve
// defaults at the base of a profile, never when constructing an overlay.
struct OperatorOptions {
    std::optional<InterpolationMethod> interpolation;
    std::optional<GradientMethod> gradient;
    std::optional<ConvectionMethod> convection;
    std::optional<DiffusionMethod> diffusion;
    std::optional<InterpolationMethod> coefficientInterpolation;
    std::optional<GradientMethod> coefficientGradient;

    void requireComplete(const std::string& context) const {
        if (!interpolation || !gradient || !convection || !diffusion)
            throw std::invalid_argument("incomplete numerical options for " + context);
    }
    static OperatorOptions defaults() {
        return {InterpolationMethod::Linear, GradientMethod::GreenGauss,
                ConvectionMethod::Upwind, DiffusionMethod::Orthogonal, {}, {}};
    }
    OperatorOptions resolved() const {
        auto result = defaults();
        result.overlay(*this);
        return result;
    }


    // Options for an explicitly evaluated diffusion coefficient interpolation.
    OperatorOptions coefficientOptions() const {
        auto result = *this;
        if (coefficientInterpolation) result.interpolation = coefficientInterpolation;
        if (coefficientGradient) result.gradient = coefficientGradient;
        return result;
    }

    void overlay(const OperatorOptions& other) {
        if (other.interpolation) interpolation = other.interpolation;
        if (other.gradient) gradient = other.gradient;
        if (other.convection) convection = other.convection;
        if (other.diffusion) diffusion = other.diffusion;
        if (other.coefficientInterpolation) coefficientInterpolation = other.coefficientInterpolation;
        if (other.coefficientGradient) coefficientGradient = other.coefficientGradient;
    }
};

struct Methods {
    TimeMethod time = TimeMethod::Steady;
    bool strict = false;

    struct NamedOptions {
        OperatorOptions options;
        std::string source;
        mutable bool used = false;
        std::map<std::string, std::size_t> lines;
    };
    std::map<std::string, NamedOptions> named;

    OperatorOptions profile(const std::string& key) const {
        const auto found = named.find(key);
        if (found == named.end())
            throw std::invalid_argument("missing numerical configuration " + key);
        found->second.used = true;
        return found->second.options.resolved();
    }
    OperatorOptions equationOptions(const std::string& name) const {
        return profile("equation." + name);
    }
    OperatorOptions operationOptions(const std::string& name) const {
        return profile("operation." + name);
    }
    OperatorOptions equationTermOptions(const std::string& equation, const std::string& term) const {
        const auto key = "equation." + equation + ".term." + term;
        const auto found = named.find(key);
        if (found == named.end()) return {};
        found->second.used = true;
        return found->second.options;
    }
    void requireAllUsed() const {
        for (const auto& entry : named)
            if (!entry.second.used)
                throw std::runtime_error(entry.second.source + ": unused numerical configuration " + entry.first);
    }
};

}  // babelsim 命名空间
