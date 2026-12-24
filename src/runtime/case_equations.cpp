#include "case_state.h"
#include "io/equation_control_reader.h"

namespace babelsim {
template <class T>
EquationControl Case::bindEquationControl(const std::string& name, const Field<T>& field,
                                          std::initializer_list<std::string> terms) const {
    auto& state = *m_implementation;
    state.requireInitialization();
    const auto* record = state.find(field.name());
    const auto* owned = record ? std::get_if<std::shared_ptr<Field<T>>>(&record->value) : nullptr;
    if (!owned || owned->get() != &field || field.location() != FieldLocation::Cell)
        throw std::invalid_argument("equation " + name + " requires a Case-owned cell field: " +
                                    field.name() + " (use auto& for named fields)");
    const auto prior = state.equation_bindings.find(name);
    if (prior != state.equation_bindings.end() && prior->second != &field)
        throw std::invalid_argument("equation name bound to a different unknown: " + name);
    auto control = io::readEquationOptions(read.methods(), read.solution(), name, terms);
    state.equation_bindings.emplace(name, &field);
    if (state.checking)
        state.report.equations[name] = {field.name(), control};
    return control;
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
} // namespace babelsim
