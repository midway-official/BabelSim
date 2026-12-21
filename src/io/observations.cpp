#include "case_output.h"
#include "parallel_writer.h"
#include "internal/field_access.h"
#include "internal/mesh_access.h"

#include <fstream>
#include <iomanip>
#include <sstream>

namespace babelsim::io {
namespace {
using Value = std::vector<double>;
Value components(double v) { return {v}; }
Value components(Vec3 v) { return {v.x,v.y,v.z}; }
Value components(Tensor3 v) {
    Value a;
    for (auto r:v.rows) a.insert(a.end(),{r.x,r.y,r.z});
    return a;
}
template<class T>
T faceValue(const Field<T>& field,Index face) {
    return field.location()==FieldLocation::Face ? detail::fieldData(field)[face]
                                               : detail::FieldAccess::trace(field,face);
}
template<class F>
void visit(const OutputFields& fields,const std::string& name,F fn) {
    for (auto f:fields.scalars) if (f->name()==name) return fn(*f);
    for (auto f:fields.vectors) if (f->name()==name) return fn(*f);
    for (auto f:fields.tensors) if (f->name()==name) return fn(*f);
    throw std::invalid_argument("unknown observation field: "+name);
}
Index patchIndex(const Mesh& mesh,const std::string& name) {
    requireName(name);
    for (Index i=0;i<mesh.patchCount();++i)
        if (mesh.patchName(i)==name && mesh.patchKind(i)!=PatchKind::Processor) return i;
    throw std::invalid_argument("unknown physical patch: "+name);
}
template<class T>
Value probe(const Field<T>& field, Vec3 point, const ParallelContext& parallel) {
    const auto& mesh=field.mesh();
    double best=-std::numeric_limits<double>::infinity(), global;
    Index index=invalid_index;
    for (Index cell:detail::meshData(mesh).owned_cells) {
        const double score=-squaredNorm(mesh.cellCentre(cell)-point);
        if (score>best || (score==best && index!=invalid_index &&
             detail::globalCellId(mesh,cell)<detail::globalCellId(mesh,index))) {
            best=score;
            index=cell;
        }
    }
    parallel.maximum(&best,&global,1);
    if (!std::isfinite(global)) throw std::invalid_argument("invalid probe distance");
    // Use global cell number as a deterministic tie-breaker, including across partitions.
    const int id=parallel.maximum(best==global ? -detail::globalCellId(mesh,index) : -mesh.globalCellCount());
    const auto local=components(best==global && id==-detail::globalCellId(mesh,index) ?
                                detail::fieldData(field)[index] : T{});
    Value result(local.size());
    parallel.sum(local.data(),result.data(),result.size());
    return result;
}
template<class T>
Value reducePatch(const Field<T>& field,const MonitorControl& m, const std::string& name,
                  const ParallelContext& parallel) {
    const auto& mesh=field.mesh();
    const bool force=m.type=="pressureForce" || m.type=="pressureMoment";
    const bool mean=m.type=="surfaceAverage" || m.type=="pressureDifference";
    const auto patch=patchIndex(mesh,name);
    const auto count=force ? 3u : components(T{}).size();
    Value local(count+1),result(count+1);
    for (Index f:mesh.patchFaces(patch)) {
        if (detail::faceOwnerRank(mesh,f)!=parallel.rank) continue;
        auto v=components(faceValue(field,f));
        const double area=mesh.faceArea(f);
        if (force) {
            // Pressure force exerted by the fluid on this boundary, outward normal.
            Vec3 traction=v[0]*mesh.faceNormal(f);
            if (m.type=="pressureMoment") traction=cross(mesh.faceCentre(f)-*m.position,traction);
            v=components(traction);
        }
        const double weight=m.type=="fluxSum" ? 1 : area;
        for (size_t i=0;i<count;++i) local[i]+=weight*v[i];
        local.back()+=area;
    }
    parallel.sum(local.data(),result.data(),result.size());
    if (!(result.back()>0)) throw std::runtime_error("empty monitor patch "+name);
    if (mean) for (size_t i=0;i<count;++i) result[i]/=result.back();
    result.pop_back();
    return result;
}
} // namespace

void validateObservations(const Mesh& mesh, const OutputControl& output, const OutputFields& fields) {
    for (const auto& patch:output.patches) patchIndex(mesh,patch);
    for (const auto& m:output.monitors) {
        requireName(m.name);
        for (const auto& patch:m.patches) patchIndex(mesh,patch);
        const bool probe=m.type=="probe";
        const bool residual=m.type=="residual";
        const bool difference=m.type=="pressureDifference";
        const bool force=m.type=="pressureForce" || m.type=="pressureMoment";
        if (!probe && !residual && !difference && !force && m.type!="fluxSum" &&
            m.type!="surfaceAverage" && m.type!="surfaceIntegral")
            throw std::invalid_argument("unknown monitor type for "+m.name+": "+m.type);
        if (m.patches.size()!=((probe || residual) ? 0u : difference ? 2u : 1u) ||
            bool(m.position)!=(probe || m.type=="pressureMoment"))
            throw std::invalid_argument("invalid patch count or position for monitor "+m.name);
        visit(fields,m.field,[&](const auto& field){
            const bool scalar=std::is_same_v<std::decay_t<decltype(field)>,ScalarField>;
            const bool face=field.location()==FieldLocation::Face;
            if ((m.type=="fluxSum" && (!face || !scalar)) || ((force || difference) && !scalar)
                || ((probe || residual) && face))
                throw std::invalid_argument("incompatible field for monitor "+m.name);
        });
    }
}
void writeBoundaries(const std::filesystem::path& dir,const Mesh& mesh,const ParallelContext& parallel,
                     const OutputControl& control,const OutputFields& fields) {
    std::ostringstream rank;
    rank<<"rank-"<<std::setfill('0')<<std::setw(4)<<parallel.rank;
    for (const auto& name:control.patches) {
        const Index patch=patchIndex(mesh,name);
        auto path=dir/rank.str()/"boundary"/name;
        std::error_code ec;
        std::filesystem::create_directories(path,ec);
        if (parallel.maximum(ec ? 1 : 0)) throw std::runtime_error("cannot create "+path.string());
        for (const auto& key:control.boundary_fields) visit(fields,key,[&](const auto& field){
            std::ofstream out(path/(key+".csv"));
            out<<"global_id,x,y,z,area";
            using T=std::decay_t<decltype(*detail::fieldData(field))>;
            for (size_t i=0;i<components(T{}).size();++i) out<<",value"<<i;
            out<<'\n'<<std::setprecision(17);
            for (Index f:mesh.patchFaces(patch)) {
                if (detail::faceOwnerRank(mesh,f)!=parallel.rank) continue;
                auto c=mesh.faceCentre(f);
                out<<detail::globalFaceId(mesh,f)<<','<<c.x<<','<<c.y<<','<<c.z<<','<<mesh.faceArea(f);
                for (double v:components(faceValue(field,f))) out<<','<<v;
                out<<'\n';
            }
            out.close();
            if (parallel.maximum(!out)) throw std::runtime_error("failed writing boundary field "+key);
        });
    }
}

void writeObservations(const std::filesystem::path& root,const Mesh&,const ParallelContext& parallel,
                       const OutputControl& control,const OutputFields& fields,const std::map<std::string,double>& metrics,
                       double time,int step,std::set<std::string>& initialized) {
    const auto path=root/"monitors";
    for (const auto& m:control.monitors) {
        if (step%m.interval) continue;
        Value values;
        if (m.type=="residual") values={metrics.at(m.field)};
        else visit(fields,m.field,[&](const auto& field) {
            if (m.type=="probe") values=probe(field,*m.position,parallel);
            else {
                values=reducePatch(field,m,m.patches[0],parallel);
                if (m.type=="pressureDifference") values[0]-=reducePatch(field,m,m.patches[1],parallel)[0];
            }
        });
        int error=0;
        if (!parallel.rank) {
            const bool first=initialized.insert(m.name).second;
            std::error_code ec;
            if (first) std::filesystem::create_directories(path,ec);
            std::ofstream out(path/(m.name+".csv"), first ? std::ios::trunc : std::ios::app);
            if (first) {
                out<<"time,step";
                for (size_t i=0;i<values.size();++i) out<<",value"<<i;
                out<<'\n';
            }
            out<<std::setprecision(17)<<time<<','<<step;
            for (double v:values) out<<','<<v;
            out<<'\n';
            out.close();
            error=bool(ec)||!out;
        }
        if (parallel.maximum(error)) throw std::runtime_error("cannot write monitor "+m.name);
    }
}
} // namespace babelsim::io
