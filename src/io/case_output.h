#pragma once

#include "babelsim/case.h"
#include "parallel/parallel.h"
#include <set>

namespace babelsim::io {

struct OutputPaths {
    std::filesystem::path series;
    std::filesystem::path final;
};

struct OutputFields {
    std::vector<const ScalarField*> scalars;
    std::vector<const VectorField*> vectors;
    std::vector<const TensorField*> tensors;

    void add(const ScalarField& f) {
        scalars.push_back(&f);
    }
    void add(const VectorField& f) {
        vectors.push_back(&f);
    }
    void add(const TensorField& f) {
        tensors.push_back(&f);
    }
};

void validateObservations(const Mesh&,const OutputControl&,const OutputFields&);
void writeBoundaries(const std::filesystem::path&,const Mesh&,const ParallelContext&,const OutputControl&,const OutputFields&);
void writeObservations(const std::filesystem::path&,const Mesh&,const ParallelContext&,const OutputControl&,const OutputFields&,
                       const std::map<std::string,double>& metrics,double time,int step,std::set<std::string>& initialized);
void requireName(const std::string& name);
OutputPaths outputPaths(const CaseDefinition&, const OutputControl&, const std::string& run_name);
std::string timeName(double time);
void writeResult(const std::filesystem::path&, const Mesh&, const ParallelContext&, double time,
                 const OutputFields&);

} // namespace babelsim::io
