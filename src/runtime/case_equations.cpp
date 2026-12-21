#include "case_state.h"
#include "io/equation_control_reader.h"

#include <type_traits>

namespace babelsim {
EquationDescription Case::equationDescription(const std::string& name, const std::string& field) const {
    for (const auto& entry : m_implementation->modules)
        for (const auto& equation : entry.second.equations)
            if (equation.name == name) return equation;
    EquationDescription result;
    result.name = name;
    result.unknown = field;
    result.terms = {"convection", "diffusion"};
    return result;
}

void Case::bindEquationIdentity(const std::string& name, const void* field, bool vector,
                                const std::vector<std::string>& terms) const {
    auto& state = *m_implementation;
    state.requireInitialization();
    auto& bindings = state.equation_bindings;
    const auto found = bindings.find(name);
    if (found != bindings.end()) {
        if (found->second.field != field || found->second.vector != vector)
            throw std::invalid_argument("equation name bound to a different unknown: " + name);
        for (const auto& term : terms)
            if (!Implementation::listed(found->second.terms, term))
                found->second.terms.push_back(term);
    } else
        bindings.emplace(name, Implementation::EquationBinding{field, vector, terms});
}
template <class T, class Terms>
EquationControl Case::bindEquationControl(const std::string& name, const Field<T>& field,
                                          const Terms& terms,
                                          const std::string& expectedUnknown) const {
    m_implementation->requireInitialization();
    if (&field.mesh() != &mesh() || field.location() != FieldLocation::Cell)
        throw std::invalid_argument("equation " + name +
                                    " requires a cell field on this Case mesh");
    if (!expectedUnknown.empty() && field.name() != expectedUnknown)
        throw std::invalid_argument("equation " + name + " requires Case cell unknown " +
                                    expectedUnknown);
    auto result = io::readEquationOptions(read.methods(), read.solution(), name,
                                          std::vector<std::string>(terms.begin(), terms.end()));
    bindEquationIdentity(name, &field, std::is_same_v<T, Vec3>, terms);
    if (m_implementation->checking)
        m_implementation->report.equations[name] = {field.name(), result};
    return result;
}
EquationControl readEquationControl(const Case& problem, const std::string& name,
                                    const ScalarField& field,
                                    std::initializer_list<std::string> terms) {
    return problem.bindEquationControl(name, field, terms);
}
EquationControl readEquationControl(const Case& problem, const std::string& name,
                                    const VectorField& field,
                                    std::initializer_list<std::string> terms) {
    return problem.bindEquationControl(name, field, terms);
}
EquationControl readEquationControl(const Case& problem, const EquationDescription& description,
                                    const ScalarField& field) {
    return problem.bindEquationControl(description.name, field, description.terms,
                                       description.unknown);
}
EquationControl readEquationControl(const Case& problem, const EquationDescription& description,
                                    const VectorField& field) {
    return problem.bindEquationControl(description.name, field, description.terms,
                                       description.unknown);
}
} // namespace babelsim
