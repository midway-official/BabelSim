#include "babelsim/case.h"

#include "babelsim/config.h"

#include <stdexcept>
#include <string>
#include <set>
#include <utility>
#include <vector>

namespace babelsim {
namespace {

[[noreturn]] void invalid(const std::filesystem::path& path, const ConfigLine& line,
                          const std::string& message) {
    throw std::runtime_error("invalid " + path.string() + ":" + std::to_string(line.number) + ": " +
                             message);
}

void setPath(const std::filesystem::path& path, const ConfigLine& line,
             std::filesystem::path& target, const std::filesystem::path& root) {
    if (line.tokens.size() != 2 || !target.empty()) {
        invalid(path, line, "expected one unique value for " + line.tokens.front());
    }
    target = root / line.tokens[1];
}

std::filesystem::path uniqueFile(const std::filesystem::path& directory,
                                 const std::string& extension,
                                 const std::filesystem::path& fallback,
                                 const char* description) {
    if (!std::filesystem::is_directory(directory))
        return fallback;
    std::vector<std::filesystem::path> matches;
    for (const auto& entry : std::filesystem::directory_iterator(directory))
        if (entry.is_regular_file() && entry.path().extension() == extension)
            matches.push_back(entry.path());
    if (matches.size() == 1)
        return matches.front();
    if (matches.empty())
        return fallback;
    throw std::runtime_error("case has multiple " + std::string(description) +
                             " files; set the path explicitly in case.bs");
}

} // 匿名命名空间

CaseDefinition readCase(const std::filesystem::path& case_directory) {
    CaseDefinition result;
    result.root = std::filesystem::absolute(case_directory);
    const auto path = result.root / "case.bs";
    if (!std::filesystem::is_directory(result.root)) {
        throw std::runtime_error("BabelSim case directory does not exist: " + result.root.string());
    }

    std::set<std::string> restartKeys;
    bool has_ghost_layers = false;
    for (const ConfigLine& line : readConfigLines(path)) {
        const std::string& key = line.tokens.front();
        if (key.rfind("restart.",0)==0) {
            if (!restartKeys.insert(key).second || line.tokens.size()<2) invalid(path,line,"duplicate or missing "+key);
            if (key=="restart.fields") {
                result.restart.fields.assign(line.tokens.begin()+1,line.tokens.end());
                if (std::set<std::string>(result.restart.fields.begin(),result.restart.fields.end()).size()!=result.restart.fields.size())
                    invalid(path,line,"duplicate restart field");
            } else if (line.tokens.size()!=2) invalid(path,line,"expected one value for "+key);
            else if (key=="restart.run") result.restart.run=line.tokens[1];
            else if (key=="restart.time") result.restart.time=line.tokens[1];
            else if (key=="restart.mode" && (line.tokens[1]=="checkpoint" || line.tokens[1]=="snapshot"))
                result.restart.checkpoint=line.tokens[1]=="checkpoint";
            else invalid(path,line,"invalid "+key);
        } else if (key == "solver") {
            if (line.tokens.size() != 2 || !result.solver.empty()) {
                invalid(path, line, "expected one unique solver name");
            }
            result.solver = line.tokens[1];
        } else if (key == "ghostLayers") {
            if (line.tokens.size() != 2 || has_ghost_layers)
                invalid(path, line, "expected one unique ghostLayers integer >= 3");
            std::size_t consumed = 0;
            try {
                result.ghost_layers = std::stoi(line.tokens[1], &consumed);
            } catch (const std::exception&) {
                invalid(path, line, "invalid ghostLayers integer");
            }
            if (consumed != line.tokens[1].size() || result.ghost_layers < 3)
                invalid(path, line, "ghostLayers must be an integer >= 3");
            has_ghost_layers = true;
        } else if (key == "mesh") {
            setPath(path, line, result.mesh_file, result.root);
        } else if (key == "fields") {
            setPath(path, line, result.fields_directory, result.root);
        } else if (key == "physics") {
            setPath(path, line, result.physics_file, result.root);
        } else if (key == "methods") {
            setPath(path, line, result.methods_file, result.root);
        } else if (key == "solution") {
            setPath(path, line, result.solution_file, result.root);
        } else if (key == "control") {
            setPath(path, line, result.control_file, result.root);
        } else if (key == "output") {
            setPath(path, line, result.output_file, result.root);
        } else {
            invalid(path, line, "unknown entry " + key);
        }
    }
    if (!restartKeys.empty() && result.restart.run.empty()) throw std::invalid_argument("restart requires run");
    if (result.restart.checkpoint && !result.restart.fields.empty())
        throw std::invalid_argument("checkpoint restores all fields, omit restart.fields");
    if (result.solver.empty())
        throw std::runtime_error("case.bs must define solver");

    // Standard case layout keeps common paths implicit. Explicit paths in
    // case.bs always win, while a unique file in the conventional directory
    // lets examples use solver-only case files without guessing filenames.
    if (result.mesh_file.empty())
        result.mesh_file = uniqueFile(result.root / "mesh", ".mesh",
                                      result.root / "mesh" / (result.solver + ".mesh"),
                                      "mesh");
    if (result.fields_directory.empty())
        result.fields_directory = result.root / "fields" / "initial";
    if (result.physics_file.empty()) {
        result.physics_file = uniqueFile(result.root / "physics", ".bs",
                                         result.root / "physics/model.bs", "physics");
    }
    if (result.methods_file.empty())
        result.methods_file = result.root / "numerics" / "methods.bs";
    if (result.solution_file.empty())
        result.solution_file = result.root / "numerics" / "solution.bs";
    if (result.control_file.empty())
        result.control_file = result.root / "control.bs";
    if (result.output_file.empty())
        result.output_file = result.root / "output.bs";
    return result;
}

OutputControl readOutputControl(const CaseDefinition& definition) {
    OutputControl result;
    std::map<std::string,MonitorControl> monitors;
    std::set<std::string> options;
    for (const ConfigLine& line : readConfigLines(definition.output_file)) {
        const std::string& key = line.tokens.front();
        if (line.tokens.size() < 2)
            invalid(definition.output_file, line, "expected a value for " + key);
        if (!options.insert(key).second) invalid(definition.output_file,line,"duplicate "+key);
        auto integer = [&]() {
            std::size_t n=0;
            int value=0;
            if (line.tokens.size()==2)
                try { value=std::stoi(line.tokens[1],&n); } catch(const std::exception&) {}
            if (n!=line.tokens[1].size() || value<=0) invalid(definition.output_file,line,key+" needs a positive integer");
            return value;
        };
        if (key=="writeFields" || key=="excludeFields" || key=="cellFields" || key=="faceFields" || key=="boundaryFields" || key=="patches") {
            auto& names=key=="writeFields"?result.write_fields:key=="excludeFields"?result.exclude_fields:key=="cellFields"?result.cell_fields:key=="faceFields"?result.face_fields:
                        key=="patches"?result.patches:result.boundary_fields;
            names.assign(line.tokens.begin()+1,line.tokens.end());
            if (std::set<std::string>(names.begin(),names.end()).size()!=names.size())
                invalid(definition.output_file,line,"duplicate name in "+key);
        } else if (key=="checkpointInterval") result.checkpoint_interval=integer();
        else if (key.rfind("monitor.",0)==0) {
            const auto dot=key.find('.',8);
            if (dot==std::string::npos || dot==8) invalid(definition.output_file,line,"expected monitor <name> { ... }");
            auto name=key.substr(8,dot-8);
            auto& m=monitors[name];
            m.name=name;
            const auto option=key.substr(dot+1);
            if (!m.options.insert(option).second) invalid(definition.output_file,line,"duplicate monitor option "+key);
            if (option=="type" && line.tokens.size()==2) m.type=line.tokens[1];
            else if (option=="field" && line.tokens.size()==2) m.field=line.tokens[1];
            else if (option=="interval") m.interval=integer();
            else if ((option=="patch" && line.tokens.size()==2) || option=="patches") {
                if (!m.patches.empty()) invalid(definition.output_file,line,"duplicate patch selection");
                m.patches.assign(line.tokens.begin()+1,line.tokens.end());
            } else if (option=="position" && line.tokens.size()==6 && line.tokens[1]=="(" && line.tokens[5]==")") {
                Vec3 pos;
                for (int i=0;i<3;++i) {
                    size_t n=0;
                    const auto& token=line.tokens[i+2];
                    try { pos[i]=std::stod(token,&n); } catch(const std::exception&) {}
                    if (n!=token.size() || !std::isfinite(pos[i])) invalid(definition.output_file,line,"invalid probe coordinate");
                }
                m.position=pos;
            } else invalid(definition.output_file,line,"invalid monitor entry "+key);
        } else if (key == "directory" || key == "run") {
            if (line.tokens.size()!=2 || line.tokens[1].empty())
                invalid(definition.output_file,line,key+" expects one value");
            if (key=="run") result.run=line.tokens[1];
            else result.directory=line.tokens[1];
        } else if (key=="writeInterval") result.write_interval=integer();
        else {
            invalid(definition.output_file, line, "unknown entry " + key);
        }
    }
    if (!result.write_fields.empty() && (!result.cell_fields.empty() || !result.face_fields.empty()))
        throw std::invalid_argument("choose writeFields or separate cellFields and faceFields");
    for (const auto& entry:monitors) result.monitors.push_back(entry.second);
    for (const auto& names:{result.cell_fields,result.face_fields})
        result.write_fields.insert(result.write_fields.end(),names.begin(),names.end());
    if (result.boundary_fields.empty()!=result.patches.empty())
        throw std::invalid_argument("boundaryFields and patches must be specified together");
    if (result.directory.is_absolute()) {
        throw std::runtime_error("output directory must be relative to the case directory");
    }
    return result;
}

} // babelsim 命名空间
