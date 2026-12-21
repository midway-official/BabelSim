#pragma once

#include "babelsim/result.h"

#include <array>
#include <map>
#include <filesystem>
#include <string>
#include <vector>

namespace babelsim {

ResultData readParallelResults(
    const std::filesystem::path& time_directory,
    Index global_cell_count);

}  // babelsim 命名空间

namespace babelsim {
class Case;
namespace io {
// A frame owns the parsed values. Its mesh is borrowed from the Case.
// Reading a field creates an independent local field, including ghost values.
// restore() changes values only, preserving physical boundary constraints.
class Frame {
public:
    Frame(const Mesh&,const std::filesystem::path&);
    double time() const { return time_; }
    const ResultData& data() const { return data_; }
    const std::filesystem::path& directory() const { return directory_; }
    bool contains(const std::string&) const;
    ScalarField scalarField(const std::string&) const;
    VectorField vectorField(const std::string&) const;
    TensorField tensorField(const std::string&) const;
    ScalarField faceScalarField(const std::string&) const;
    VectorField faceVectorField(const std::string&) const;
    TensorField faceTensorField(const std::string&) const;
    template<class T> void restore(Field<T>&) const;
private:
    const Mesh* mesh_;
    std::filesystem::path directory_;
    ResultData data_;
    double time_;
};

class Results {
public:
    Results(const Mesh&,std::filesystem::path directory);
    std::vector<double> times() const;
    Frame latest() const;
    Frame at(double time) const;
private:
    const Mesh* mesh_;
    std::map<double,std::filesystem::path> frames_;
};
Results openResults(const Case&,const std::string& run={});
}
}
