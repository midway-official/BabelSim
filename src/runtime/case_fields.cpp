#include "case_state.h"
#include "babelsim/field_io.h"

namespace babelsim {

Case::Implementation::FieldRecord* Case::Implementation::find(const std::string& name) {
    for (auto& record : fields)
        if (record.name == name)
            return &record;
    return nullptr;
}

template <class T>
Field<T>& Case::Implementation::field(const std::string& name, FieldLocation location,
                                      FieldSource source, T initial) {
    io::requireName(name);
    const bool from_file = source == FieldSource::File;
    if (auto* record = find(name)) {
        auto* value = std::get_if<std::shared_ptr<Field<T>>>(&record->value);
        if (!value || record->location() != location)
            throw std::invalid_argument("field name reused with another type/location: " + name);
        if (!from_file)
            throw std::logic_error(
                "field " + name +
                " already exists; use problem.fields to access it without reinitializing");
        if (record->source != FieldSource::File)
            throw std::logic_error(
                "field " + name +
                " was created in code; use problem.fields to access it without loading a file");
        return **value;
    }
    requireInitialization();
    std::shared_ptr<Field<T>> value;
    if (location == FieldLocation::Cell)
        value = std::make_shared<LocatedField<T,FieldLocation::Cell>>(mesh, name, initial);
    else
        value = std::make_shared<LocatedField<T,FieldLocation::Face>>(mesh, name, initial);
    if (from_file)
        readFieldFile(definition.fields_directory / (name + ".field"), *value);
    if (restart.frame && (definition.restart.checkpoint ||
        (definition.restart.fields.empty()?from_file:listed(definition.restart.fields,name))))
        restart.frame->restore(*value);
    value->setBoundaryTime(run_time.time());
    const bool selected =
        ((from_file && output.write_fields.empty()) || listed(output.write_fields, name)) &&
        !listed(output.exclude_fields, name);
    auto& result = *value;
    fields.push_back({name, std::move(value), source, selected, {}});
    return result;
}

template <class T>
Field<T>& Case::Implementation::existing(const std::string& name, FieldLocation location) {
    io::requireName(name);
    auto* record = find(name);
    if (record && record->location() == location) {
        if (auto* value = std::get_if<std::shared_ptr<Field<T>>>(&record->value))
            return **value;
    }
    throw std::logic_error("field " + name +
                           " has not been declared; use problem.load or problem.create first");
}

ScalarField& Case::Load::scalarField(const std::string& name) {
    return owner_.m_implementation->field<double>(name, FieldLocation::Cell);
}
VectorField& Case::Load::vectorField(const std::string& name) {
    return owner_.m_implementation->field<Vec3>(name, FieldLocation::Cell);
}
TensorField& Case::Load::tensorField(const std::string& name) {
    return owner_.m_implementation->field<Tensor3>(name, FieldLocation::Cell);
}
ScalarField& Case::Create::scalarField(const std::string& name, double initial) {
    return owner_.m_implementation->field<double>(name, FieldLocation::Cell,
                                                  Implementation::FieldSource::Program, initial);
}
VectorField& Case::Create::vectorField(const std::string& name, Vec3 initial) {
    return owner_.m_implementation->field<Vec3>(name, FieldLocation::Cell,
                                                Implementation::FieldSource::Program, initial);
}
TensorField& Case::Create::tensorField(const std::string& name, Tensor3 initial) {
    return owner_.m_implementation->field<Tensor3>(name, FieldLocation::Cell,
                                                   Implementation::FieldSource::Program, initial);
}
ScalarField& Case::Create::faceScalarField(const std::string& name, double initial) {
    return owner_.m_implementation->field<double>(name, FieldLocation::Face,
                                                  Implementation::FieldSource::Program, initial);
}
VectorField& Case::Create::faceVectorField(const std::string& name, Vec3 initial) {
    return owner_.m_implementation->field<Vec3>(name, FieldLocation::Face,
                                                Implementation::FieldSource::Program, initial);
}
TensorField& Case::Create::faceTensorField(const std::string& name, Tensor3 initial) {
    return owner_.m_implementation->field<Tensor3>(name, FieldLocation::Face,
                                                   Implementation::FieldSource::Program, initial);
}
ScalarField& Case::Fields::scalarField(const std::string& name) {
    return owner_.m_implementation->existing<double>(name, FieldLocation::Cell);
}
VectorField& Case::Fields::vectorField(const std::string& name) {
    return owner_.m_implementation->existing<Vec3>(name, FieldLocation::Cell);
}
TensorField& Case::Fields::tensorField(const std::string& name) {
    return owner_.m_implementation->existing<Tensor3>(name, FieldLocation::Cell);
}
ScalarField& Case::Fields::faceScalarField(const std::string& name) {
    return owner_.m_implementation->existing<double>(name, FieldLocation::Face);
}
VectorField& Case::Fields::faceVectorField(const std::string& name) {
    return owner_.m_implementation->existing<Vec3>(name, FieldLocation::Face);
}
TensorField& Case::Fields::faceTensorField(const std::string& name) {
    return owner_.m_implementation->existing<Tensor3>(name, FieldLocation::Face);
}

ScalarField& Case::Create::homogeneousCorrection(const ScalarField& original,
                                                 const std::string& name) {
    if (&original.mesh() != &owner_.mesh() || original.location() != FieldLocation::Cell)
        throw std::invalid_argument(
            "homogeneous correction requires a cell field on this Case mesh");
    original.validateStorage();
    auto& correction = scalarField(name);
    setHomogeneousCorrectionBoundaries(correction, original);
    owner_.m_implementation->find(name)->correction_source = original.name();
    return correction;
}

void Case::selectOutput(const std::string& name, const void* field, bool enabled) {
    auto* record = m_implementation->find(name);
    if (!record ||
        !std::visit([&](const auto& f) { return f.get() == field; }, record->value))
        throw std::invalid_argument("output selection requires a Case-owned field");
    const auto& control = m_implementation->output;
    record->output = !Implementation::listed(control.exclude_fields,name) &&
        (control.write_fields.empty() ? enabled : Implementation::listed(control.write_fields,name));
}

void Case::Implementation::validateOutputFields() {
    for (const auto& name:output.write_fields) {
        const auto* f=find(name);
        if (!f) throw std::invalid_argument("unknown output field: "+name);
        if ((listed(output.cell_fields,name) && f->location()!=FieldLocation::Cell) ||
            (listed(output.face_fields,name) && f->location()!=FieldLocation::Face))
            throw std::invalid_argument("wrong output location for "+name);
    }
    for (const auto& name:output.exclude_fields)
        if (!find(name)) throw std::invalid_argument("unknown excluded field: "+name);
    for (const auto& name:output.boundary_fields)
        if (!find(name) || listed(output.exclude_fields,name))
            throw std::invalid_argument("unknown or excluded boundary field: "+name);
    io::validateObservations(mesh, output, allFields());
    for (const auto& monitor:output.monitors)
        if (monitor.type=="residual" && !metrics.count(monitor.field))
            throw std::invalid_argument("no residual registered for "+monitor.field);
    if (output.checkpoint_interval && run_time.methods().time==TimeMethod::Steady)
        throw std::invalid_argument("checkpointInterval requires a transient solver");
}

io::OutputFields Case::Implementation::allFields() const {
    io::OutputFields result;
    for (const auto& f:fields) std::visit([&](const auto& ptr){result.add(*ptr);},f.value);
    return result;
}

io::OutputFields Case::Implementation::selectedFields() {
    io::OutputFields selected;
    for (const auto& record : fields)
        if (record.output)
            std::visit([&](const auto& field) { selected.add(*field); }, record.value);
    return selected;
}

} // namespace babelsim
