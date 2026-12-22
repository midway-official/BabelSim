#pragma once

#include "babelsim/config.h"
#include "babelsim/methods.h"

#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace babelsim {
class Case;

enum class ParameterDictionary { Physics, Solution };
enum class ParameterType { Number, Integer, Boolean, Word, Vector, Tensor, Array, Table };
using ParameterValue = std::variant<double, int, bool, std::string, Vec3, Tensor3, std::vector<double>, NumericTable>;

// Parsed values have a stable value type. Reading them does not parse files,
// consume additional configuration, or change fields and time state.
class ParameterValues {
public:
    bool contains(const std::string& name) const;
    double number(const std::string& name) const;
    int integer(const std::string& name) const;
    bool boolean(const std::string& name) const;
    const std::string& word(const std::string& name) const;
    const Vec3& vector(const std::string& key) const { return std::get<Vec3>(value(key)); }
    const Tensor3& tensor(const std::string& key) const { return std::get<Tensor3>(value(key)); }
    const std::vector<double>& array(const std::string& key) const { return std::get<std::vector<double>>(value(key)); }
    const NumericTable& table(const std::string& key) const { return std::get<NumericTable>(value(key)); }
    const ParameterValue& value(const std::string& name) const;
    void insert(const std::string& name, ParameterValue value);
private:
    std::map<std::string, ParameterValue> values_;
};

struct ParameterDescription {
    ParameterDescription& inUnit(std::string value) { unit = std::move(value); return *this; }
    ParameterDescription& help(std::string value) { explanation = std::move(value); return *this; }
    ParameterDescription& defaultValue(ParameterValue value) {
        required = false;
        default_value = std::move(value);
        return *this;
    }
    ParameterDescription& optional() { required = false; return *this; }
    ParameterDescription& example(ParameterValue value) {
        template_value = std::move(value);
        return *this;
    }
    ParameterDescription& min(double value) { minimum = value; return *this; }
    ParameterDescription& max(double value) { maximum = value; return *this; }
    ParameterDescription& positive() { minimum = 0; exclusive_minimum = true; return *this; }
    ParameterDescription& oneOf(std::vector<std::string> value) {
        choices = std::move(value);
        return *this;
    }
    ParameterDescription& defaultFrom(ParameterValue (*factory)(const ParameterValues&),
                                      std::string formula) {
        required = false;
        default_factory = factory;
        default_explanation = std::move(formula);
        return *this;
    }

    std::string name;
    ParameterDictionary dictionary = ParameterDictionary::Physics;
    ParameterType type = ParameterType::Number;
    std::string unit = "1";
    std::string explanation;
    bool required = true;
    std::optional<ParameterValue> default_value;
    // Required parameters may have a tutorial value without making it a default.
    std::optional<ParameterValue> template_value;
    std::optional<double> minimum;
    std::optional<double> maximum;
    bool exclusive_minimum = false;
    bool exclusive_maximum = false;
    std::vector<std::string> choices;
    // Evaluate an optional default from previously declared values in the SAME
    // dictionary. This preserves model defaults that depend on other constants.
    ParameterValue (*default_factory)(const ParameterValues&) = nullptr;
    std::string default_explanation;
};

enum class DescribedFieldType { Scalar, Vector, Tensor };
enum class DescribedFieldLocation { Cell, Face };
enum class FieldRole { Input, Output, Work };
enum class FieldInitialization { File, Provided, Constant, Computed, CorrectionField };
struct FieldDescription {
    std::string name;
    DescribedFieldType type = DescribedFieldType::Scalar;
    DescribedFieldLocation location = DescribedFieldLocation::Cell;
    FieldRole role = FieldRole::Input;
    std::string unit = "1";
    std::string explanation;
    // Values use the existing .field literal syntax without parentheses.
    std::string template_value = "0";
    FieldInitialization initialization = FieldInitialization::File;
    // CorrectionField names the physical field whose boundaries it uses.
    std::string source_field{};
    // An empty list inherits module defaults. A nonempty list narrows the
    // allowed patch conditions for this particular field.
    std::vector<std::string> boundary_types{};

    FieldDescription& correctionOf(std::string field) {
        role = FieldRole::Work;
        initialization = FieldInitialization::CorrectionField;
        source_field = std::move(field);
        return *this;
    }
};

struct EquationDescription {
    std::string name;
    std::string unknown;
    std::vector<std::string> terms;
    std::string explanation;
    std::vector<std::string> numerical_options{
        "interpolation", "gradient", "convection", "diffusion"};
};

enum class ParameterRelation { LessEqual, GreaterEqual, Equal };
struct ParameterConstraint {
    ParameterDictionary dictionary = ParameterDictionary::Solution;
    std::string left;
    ParameterRelation relation = ParameterRelation::GreaterEqual;
    std::string right;
    std::string explanation;
};

struct ModuleDescription {
    std::string name;
    std::string explanation;
    std::vector<FieldDescription> fields;
    std::vector<ParameterDescription> parameters;
    std::vector<EquationDescription> equations;
    std::vector<TimeMethod> time_methods;
    std::vector<std::string> boundary_types;
    std::vector<std::string> compatible_solvers;
    std::vector<ParameterConstraint> parameter_constraints;
    std::vector<std::string> limitations;
    // The generic tutorial writer is opt-in: it creates a unit cube with the
    // input fields, complete numerical profiles, and the declared defaults.
    bool supports_case_template = false;
    FieldDescription& addScalarField(std::string fieldName, std::string unit,
        std::string fieldExplanation, FieldRole role = FieldRole::Input) {
        return addField(std::move(fieldName), DescribedFieldType::Scalar,
            DescribedFieldLocation::Cell, std::move(unit), std::move(fieldExplanation), role);
    }
    FieldDescription& addVectorField(std::string fieldName, std::string unit,
        std::string fieldExplanation, FieldRole role = FieldRole::Input) {
        return addField(std::move(fieldName), DescribedFieldType::Vector,
            DescribedFieldLocation::Cell, std::move(unit), std::move(fieldExplanation), role);
    }
    FieldDescription& addTensorField(std::string fieldName, std::string unit,
        std::string fieldExplanation, FieldRole role = FieldRole::Input) {
        return addField(std::move(fieldName), DescribedFieldType::Tensor,
            DescribedFieldLocation::Cell, std::move(unit), std::move(fieldExplanation), role);
    }
    FieldDescription& addFaceScalarField(std::string fieldName, std::string unit,
        std::string fieldExplanation, FieldRole role = FieldRole::Input) {
        return addField(std::move(fieldName), DescribedFieldType::Scalar,
            DescribedFieldLocation::Face, std::move(unit), std::move(fieldExplanation), role);
    }
    FieldDescription& addFaceVectorField(std::string fieldName, std::string unit,
        std::string fieldExplanation, FieldRole role = FieldRole::Input) {
        return addField(std::move(fieldName), DescribedFieldType::Vector,
            DescribedFieldLocation::Face, std::move(unit), std::move(fieldExplanation), role);
    }
    EquationDescription& addEquation(std::string equationName, std::string unknown,
        std::vector<std::string> terms, std::string equationExplanation) {
        equations.push_back({std::move(equationName), std::move(unknown),
            std::move(terms), std::move(equationExplanation)});
        return equations.back();
    }
    const EquationDescription& equation(const std::string& name) const;
    void solver(std::string solverName, std::string help, std::vector<TimeMethod> methods) {
        name = std::move(solverName);
        explanation = std::move(help);
        time_methods = std::move(methods);
        boundary_types = {"fixedValue", "fixedGradient", "zeroGradient", "symmetry"};
        supports_case_template = true;
    }

    ParameterDescription& addParameter(ParameterDictionary dictionary, std::string parameterName,
        ParameterType type, std::string parameterUnit, std::string parameterHelp) {
        ParameterDescription parameter;
        parameter.dictionary = dictionary;
        parameter.name = std::move(parameterName);
        parameter.type = type;
        parameter.unit = std::move(parameterUnit);
        parameter.explanation = std::move(parameterHelp);
        parameters.push_back(std::move(parameter));
        return parameters.back();
    }
    ParameterDescription& physicsNumber(std::string parameterName, std::string parameterUnit,
                                        std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Number,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& physicsInteger(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Integer,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& physicsBoolean(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Boolean,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& physicsWord(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Word,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& physicsVector(std::string parameterName, std::string parameterUnit,
                                        std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Vector,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& physicsTensor(std::string parameterName, std::string parameterUnit,
                                        std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Tensor,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& physicsArray(std::string parameterName, std::string parameterUnit,
                                       std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Array,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& physicsTable(std::string parameterName, std::string parameterUnit,
                                       std::string parameterHelp) {
        return addParameter(ParameterDictionary::Physics, std::move(parameterName), ParameterType::Table,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& solutionNumber(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Number,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& solutionInteger(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Integer,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& solutionBoolean(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Boolean,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& solutionWord(std::string parameterName, std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Word,
                            "1", std::move(parameterHelp));
    }
    ParameterDescription& solutionVector(std::string parameterName, std::string parameterUnit,
                                         std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Vector,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& solutionTensor(std::string parameterName, std::string parameterUnit,
                                         std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Tensor,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& solutionArray(std::string parameterName, std::string parameterUnit,
                                        std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Array,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
    ParameterDescription& solutionTable(std::string parameterName, std::string parameterUnit,
                                        std::string parameterHelp) {
        return addParameter(ParameterDictionary::Solution, std::move(parameterName), ParameterType::Table,
                            std::move(parameterUnit), std::move(parameterHelp));
    }
private:
    FieldDescription& addField(std::string fieldName, DescribedFieldType type,
        DescribedFieldLocation location, std::string unit, std::string fieldExplanation,
        FieldRole role) {
        FieldDescription field;
        field.name = std::move(fieldName);
        field.type = type;
        field.location = location;
        field.role = role;
        field.unit = std::move(unit);
        field.explanation = std::move(fieldExplanation);
        if (type == DescribedFieldType::Vector) field.template_value = "0 0 0";
        if (type == DescribedFieldType::Tensor) field.template_value = "0 0 0 0 0 0 0 0 0";
        field.initialization = role == FieldRole::Input
            ? FieldInitialization::File : FieldInitialization::Computed;
        fields.push_back(std::move(field));
        return fields.back();
    }
};

struct ModuleParameters {
    ParameterValues physics;
    ParameterValues solution;
};

// Optional metadata-only registration for composable models without a top-level
// solver function. The description must outlive this registration.
class ModuleRegistration {
public:
    explicit ModuleRegistration(const ModuleDescription&) noexcept;
    ~ModuleRegistration() noexcept;
    ModuleRegistration(const ModuleRegistration&) = delete;
    ModuleRegistration& operator=(const ModuleRegistration&) = delete;
private:
    const ModuleDescription* description_;
    mutable const ModuleRegistration* next_;
    static const ModuleRegistration*& first() noexcept;
    friend std::vector<const ModuleDescription*> registeredModuleDescriptions();
};
std::vector<const ModuleDescription*> registeredModuleDescriptions();

void validateModuleDescription(const ModuleDescription&);
ModuleParameters readModuleParameters(const Case&, const ModuleDescription&);
// Frontend checks only: parameter values, time/solver compatibility, input
// headers, and declared profiles. It never loads/creates fields or marks
// numerical profiles used. Case::finalizeInitialization() checks actual bindings.
void validateModuleConfiguration(const Case&, const ModuleDescription&);
std::string moduleMarkdown(const ModuleDescription&);
std::string moduleJson(const ModuleDescription&);
enum class ModuleOutputFormat { Markdown, Json };
struct ModuleListing { std::string name; bool solver; bool described; };
// Explicit CLI output remains owned by IO. Pure string generators above are
// suitable for embedded applications, files, and GUI consumers.
void writeModuleDescription(const ModuleDescription&, ModuleOutputFormat);
void writeModuleList(const std::vector<ModuleListing>&);
void writeCaseTemplate(const ModuleDescription&, const std::filesystem::path& directory);

} // namespace babelsim
