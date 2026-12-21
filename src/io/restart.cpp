#include "restart.h"
#include "parallel_writer.h"
#include <fstream>
#include <iomanip>
namespace babelsim::io {
Restart::Restart(const CaseDefinition& def,const OutputControl& output,const Mesh& mesh) {
    const auto& restart=def.restart;
    if (restart.run.empty()) return;
    auto base=outputPaths(def,output,restart.run).series;
    if (restart.checkpoint) base/="checkpoints";
    Results series(mesh,base);
    if (restart.time=="latest") frame.emplace(series.latest());
    else {
        size_t n=0;
        const auto value=std::stod(restart.time,&n);
        if (n!=restart.time.size()) throw std::invalid_argument("restart.time must be latest or a physical time");
        frame.emplace(series.at(value));
    }
    if (!restart.checkpoint) return;
    Parameters p(frame->directory()/"state.bs");
    if (p.integer("version")!=1 || p.word("solver")!=def.solver || p.number("time")!=frame->time())
        throw std::invalid_argument("incompatible checkpoint version, solver or time");
    method=p.word("method");
    step=p.integer("step");
    dt=p.positive("dt");
    previous_dt=p.nonnegative("previousDt");
    default_dt=p.positive("defaultDt");
    origin=p.number("origin");
    variable=p.boolean("variable");
    if (step<=0 || (step>1 && !(previous_dt>0)) || step==std::numeric_limits<int>::max() ||
        (step==1 && previous_dt!=0) || origin>=frame->time())
        throw std::invalid_argument("invalid checkpoint time history");
    const auto tolerance=64*std::numeric_limits<double>::epsilon()*
        std::max({std::abs(origin),std::abs(frame->time()),default_dt,dt,previous_dt});
    if (frame->time()-dt-previous_dt<origin-tolerance ||
        (step<=2 && std::abs(frame->time()-dt-previous_dt-origin)>tolerance) ||
        (!variable && std::abs(frame->time()-origin-step*default_dt)>tolerance))
        throw std::invalid_argument("inconsistent checkpoint step, start time or time increments");
    p.requireAllUsed();
}
void writeCheckpoint(const std::filesystem::path& dir,const Mesh& mesh,const ParallelContext& parallel,
                     const std::string& solver,const Restart& state,double time,const OutputFields& current,
                     const OutputFields& previous,const OutputFields& older) {
    // Publish only once every rank has closed all three levels and the manifest.
    auto staging=dir.parent_path()/("pending-"+dir.filename().string());
    int conflict=0;
    if (!parallel.rank) {
        std::error_code ec;
        conflict=std::filesystem::exists(dir,ec) || ec || std::filesystem::exists(staging,ec) || ec;
    }
    if (parallel.maximum(conflict))
        throw std::runtime_error("checkpoint already exists; use a fresh run name: "+dir.string());
    writeResult(staging,mesh,parallel,time,current);
    writeResult(staging/"previous",mesh,parallel,time-state.dt,previous);
    writeResult(staging/"older",mesh,parallel,time-state.dt-state.previous_dt,older);
    int failed=0;
    if (!parallel.rank) {
        std::ofstream out(staging/"state.bs");
        out<<std::setprecision(17)<<"version 1\nsolver "<<solver<<"\nmethod "<<state.method
           <<"\ntime "<<time<<"\nstep "<<state.step<<"\ndt "<<state.dt<<"\npreviousDt "<<state.previous_dt
           <<"\ndefaultDt "<<state.default_dt<<"\norigin "<<state.origin<<"\nvariable "<<state.variable<<'\n';
        out.close();
        std::error_code ec;
        if (out) std::filesystem::rename(staging,dir,ec);
        failed=!out || bool(ec);
    }
    if (parallel.maximum(failed)) throw std::runtime_error("failed publishing checkpoint "+dir.string());
}
} // namespace babelsim::io
