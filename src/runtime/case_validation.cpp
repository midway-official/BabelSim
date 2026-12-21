#include "case_state.h"
#include "internal/mesh_access.h"

#include <type_traits>

namespace babelsim {
namespace {
const char* boundaryTypeName(BoundaryType type) {
    switch (type) {
    case BoundaryType::FixedValue:
        return "fixedValue";
    case BoundaryType::FixedGradient:
        return "fixedGradient";
    case BoundaryType::ZeroGradient:
        return "zeroGradient";
    case BoundaryType::InletOutlet:
        return "inletOutlet";
    case BoundaryType::Symmetry:
        return "symmetry";
    }
    throw std::invalid_argument("invalid field boundary type");
}

} // namespace

void Case::Implementation::validateEquationBindings(const ModuleDescription& module,
                                                    const std::string& unknown_name,
                                                    const void* unknown) const {
    for (const auto& equation : module.equations) {
        if (equation.unknown != unknown_name)
            continue;
        const auto found = equation_bindings.find(equation.name);
        if (found == equation_bindings.end())
            throw std::logic_error("module " + module.name +
                                   ": equation is not bound: " + equation.name);
        if (found->second.field != unknown)
            throw std::invalid_argument("module " + module.name +
                                        ": equation unknown differs: " + equation.name);
        for (const auto& term : equation.terms) {
            if (!listed(found->second.terms, term))
                throw std::invalid_argument("module " + module.name +
                                            ": equation term is not bound: " + equation.name + "." +
                                            term);
        }
    }
}

void Case::Implementation::validateModules() {
    for (const auto& item : modules) {
        const auto& module = item.second;
        for (const auto& described : module.fields) {
            const auto* record = find(described.name);
            if (!record)
                throw std::logic_error("module " + module.name +
                                       ": required field is not declared: " + described.name);
            std::visit(
                [&](const auto& field) {
                    using F = std::decay_t<decltype(*field)>;
                    constexpr auto type =
                        std::is_same_v<F, ScalarField>   ? DescribedFieldType::Scalar
                        : std::is_same_v<F, VectorField> ? DescribedFieldType::Vector
                                                         : DescribedFieldType::Tensor;
                    const bool cell = field->location() == FieldLocation::Cell;
                    if (type != described.type ||
                        cell != (described.location == DescribedFieldLocation::Cell))
                        throw std::invalid_argument(
                            "module " + module.name +
                            ": field type/location differs: " + described.name);
                    field->validateStorage();
                    const auto& boundaries=described.boundary_types.empty()?module.boundary_types:described.boundary_types;
                    if (cell && !field->calculatedBoundary() &&
                        described.initialization != FieldInitialization::HomogeneousCorrection)
                        for (Index patch = 0; patch < mesh.patchCount(); ++patch)
                            if (!boundaries.empty() &&
                                !listed(boundaries,
                                        boundaryTypeName(field->boundary(patch).type)))
                                throw std::invalid_argument("module " + module.name +
                                                            ": unsupported boundary for " +
                                                            described.name);
                    const bool loaded = record->source == FieldSource::File;
                    if ((described.initialization == FieldInitialization::File && !loaded) ||
                        (described.initialization != FieldInitialization::File &&
                         described.initialization != FieldInitialization::Provided && loaded))
                        throw std::invalid_argument(
                            "module " + module.name +
                            ": field initialization source differs: " + described.name);
                    if (described.initialization == FieldInitialization::HomogeneousCorrection &&
                        record->correction_source != described.source_field)
                        throw std::invalid_argument("module " + module.name +
                                                    ": use create.homogeneousCorrection for " +
                                                    described.name);
                    validateEquationBindings(module, described.name, field.get());
                },
                record->value);
        }
    }
}

bool Case::checking() const { return m_implementation->checking; }

void Case::finalizeInitialization() {
    auto& state = *m_implementation;
    if (state.started)
        return;
    state.validateModules();
    state.validateOutputFields();
    state.restoreState();
    read.physics().requireAllUsed();
    read.solution().requireAllUsed();
    read.methods().requireAllUsed();
    if (state.checking) {
        auto& report = state.report;
        report.faces = mesh().globalFaceCount();
        if (state.parallel.rank == 0) {
            for (const auto& record : state.fields) {
                std::visit([&](const auto& field) {
                    using F = std::decay_t<decltype(*field)>;
                    auto type = std::is_same_v<F, ScalarField> ? "scalar" :
                               std::is_same_v<F, VectorField> ? "vector" : "tensor";
                    report.fields.push_back({record.name, type, record.location()});
                    if (record.output) report.output.push_back(record.name);
                    if (record.source==Implementation::FieldSource::File) {
                        for (Index patch=0;patch<mesh().patchCount();++patch)
                            if(mesh().patchKind(patch)!=PatchKind::Processor)
                                report.boundaries[record.name+"."+mesh().patchName(patch)]=boundaryTypeName(field->boundary(patch).type);
                    }
                }, record.value);
            }
            io::writeCaseReport(*this, report, state.paths, state.show_config);
        }
        throw InitializationChecked{};
    }
    state.started = true;
}

} // namespace babelsim
