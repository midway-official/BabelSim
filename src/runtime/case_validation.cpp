#include "case_state.h"
#include "internal/field_access.h"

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

bool Case::checking() const { return m_implementation->checking; }

void Case::finalizeInitialization() {
    auto& state = *m_implementation;
    if (state.started)
        return;
    for (const auto& record : state.fields) {
        std::visit([&](const auto& field) {
            field->validateStorage();
            if (field->needsBoundaryFlux() && !detail::FieldAccess::hasBoundaryFlux(*field))
                throw std::invalid_argument(record.name +
                    ": inletOutlet requires a boundary flux context before initialization ends");
        }, record.value);
    }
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
                    report.sources[record.name] = record.source == Implementation::FieldSource::File
                        ? (definition().fields_directory / (record.name + ".field")).string()
                        : record.correction_source.empty() ? "created" : "correction of " + record.correction_source;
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
