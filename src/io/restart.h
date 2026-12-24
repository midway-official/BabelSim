#pragma once
#include "case_output.h"
#include "babelsim/result_reader.h"
namespace babelsim::io {
struct Restart {
    std::optional<Frame> frame;
    int step=0;
    double dt=0,previous_dt=0,origin=0,default_dt=0;
    bool variable=false;
    std::string method;
    Restart()=default;
    Restart(const CaseDefinition&,const OutputControl&,const Mesh&);
};
void writeCheckpoint(const std::filesystem::path&,const Mesh&,const ParallelContext&,const std::string& solver,
    const Restart&, double time,const OutputFields& current,const OutputFields& previous,const OutputFields& older);
}
