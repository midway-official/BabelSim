#include "case_state.h"
#include "io/module_description_support.h"

#include <utility>

namespace babelsim {

void Case::Read::resolvedDefault(const std::string& name,const std::string& value) const {
    auto& state=*owner_.m_implementation;
    state.requireInitialization();
    if (state.show_config) state.report.resolved[name]=value;
}
void Case::prepareSolver(const ModuleDescription& description) {
    auto& state = *m_implementation;
    state.requireInitialization();
    auto parameters = detail::module_description::prepareModuleConfiguration(*this, description);
    state.prepared_parameters = std::move(parameters);
    state.prepared_solver = &description;
}

ModuleParameters Case::Read::parameters(const ModuleDescription& description) const {
    auto& state = *owner_.m_implementation;
    state.requireInitialization();
    ModuleParameters result;
    if (state.prepared_solver == &description) {
        state.prepared_solver = nullptr;
        result = std::move(state.prepared_parameters);
    } else {
        result = readModuleParameters(owner_, description);
        detail::module_description::validateModuleCompatibility(owner_, description);
    }
    state.modules.emplace(description.name, description);
    if (state.show_config) state.report.modules[description.name] = {description, result};
    return result;
}

} // namespace babelsim
