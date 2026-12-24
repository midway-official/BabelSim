#include "babelsim/result_reader.h"
#include "case_output.h"
#include "internal/field_access.h"
#include "internal/mesh_access.h"

#include <algorithm>
#include <tuple>

namespace babelsim::io {
namespace {
bool parseTime(const std::string& name,double& value) {
    std::size_t n=0;
    try { value=std::stod(name,&n); } catch (const std::exception&) { return false; }
    return n==name.size() && std::isfinite(value);
}
bool sameCell(std::vector<Vec3> a,const Mesh& mesh,Index i) {
    std::vector<Vec3> b;
    for (Index v:mesh.cellVertices(i)) b.push_back(mesh.vertex(v));
    if (a.size()!=b.size()) return false;
    auto less=[](Vec3 x,Vec3 y){return std::tie(x.x,x.y,x.z)<std::tie(y.x,y.y,y.z);};
    std::sort(a.begin(),a.end(),less);
    std::sort(b.begin(),b.end(),less);
    for (size_t j=0;j<a.size();++j) if (squaredNorm(a[j]-b[j])!=0) return false;
    return true;
}
bool matches(Vec3 a,Vec3 b) {return norm(a-b)<=1e-12*(1+norm(b));}
}
Frame::Frame(const Mesh& mesh,const std::filesystem::path& path)
    : mesh_(&mesh),directory_(path),data_(readParallelResults(path,mesh.globalCellCount())) {
    if (!parseTime(data_.time_name,time_)) throw std::runtime_error("invalid result time in "+path.string());
    if (data_.cell_geometry.empty()) throw std::runtime_error("missing cell geometry in "+path.string());
    for (Index i=0;i<mesh.cellCount();++i) {
        const auto id=detail::globalCellId(mesh,i);
        if (!sameCell(data_.cell_geometry.at(id),mesh,i) ||
            (!data_.cell_centres.empty() && !matches(data_.cell_centres.at(id),mesh.cellCentre(i))))
            throw std::runtime_error("result mesh provenance mismatch at cell "+std::to_string(id));
    }
    if (!data_.face_centres.empty()) {
        if (mesh.globalFaceCount()!=data_.global_face_count)
            throw std::runtime_error("result face count mismatch");
        for (Index f=0;f<mesh.faceCount();++f)
            if (!matches(data_.face_centres.at(detail::globalFaceId(mesh,f)),mesh.faceCentre(f)))
                throw std::runtime_error("result mesh provenance mismatch at face "+std::to_string(detail::globalFaceId(mesh,f)));
    }
}
bool Frame::contains(const std::string& key) const {
    return std::any_of(data_.fields.begin(),data_.fields.end(),[&](const auto& f){return f.info.name==key;});
}
template<class T>
void Frame::restore(Field<T>& field) const {
    if (&field.mesh()!=mesh_) throw std::invalid_argument("result belongs to another mesh");
    const auto it=std::find_if(data_.fields.begin(),data_.fields.end(),[&](const auto& f){return f.info.name==field.name();});
    if (it==data_.fields.end()) throw std::invalid_argument("missing result field "+field.name());
    const int count=std::is_same_v<T,double>?1:std::is_same_v<T,Vec3>?3:9;
    if (it->components!=count || it->info.location!=field.location())
        throw std::invalid_argument("result type or location mismatch for "+field.name());
    field.validateStorage();
    auto* dest=detail::fieldData(field);
    for (Index i=0;i<static_cast<Index>(field.size());++i) {
        const auto id=field.location()==FieldLocation::Cell?detail::globalCellId(*mesh_,i):detail::globalFaceId(*mesh_,i);
        const auto* p=it->values.data()+static_cast<size_t>(id)*count;
        if constexpr (std::is_same_v<T,double>) dest[i]=p[0];
        else if constexpr (std::is_same_v<T,Vec3>) dest[i]=Vec3{p[0],p[1],p[2]};
        else for (int j=0;j<9;++j) dest[i][j/3][j%3]=p[j];
    }
    detail::markHaloValid(field);
}
Results::Results(const Mesh& mesh,std::filesystem::path directory):mesh_(&mesh) {
    for (const auto& e:std::filesystem::directory_iterator(directory)) {
        double t;
        if (!e.is_directory() || !parseTime(e.path().filename().string(),t)) continue;
        if (!frames_.emplace(t,e.path()).second) throw std::runtime_error("duplicate result time in "+directory.string());
    }
    if (frames_.empty()) throw std::runtime_error("no result times in "+directory.string());
}
std::vector<double> Results::times() const {
    std::vector<double> result;
    for (const auto& item:frames_) result.push_back(item.first);
    return result;
}
Frame Results::at(double time) const {
    if (!std::isfinite(time) || !frames_.count(time)) throw std::out_of_range("result time not found");
    Frame frame(*mesh_,frames_.at(time));
    if (frame.time()!=time) throw std::runtime_error("result time does not match its directory");
    return frame;
}
Frame Results::latest() const { return at(frames_.rbegin()->first); }
Results openResults(const Case& problem,const std::string& run) {
    return Results(problem.mesh(),outputPaths(problem.definition(),problem.read.outputControl(),run).series);
}
ScalarField Frame::scalarField(const std::string& name) const {
    ScalarField field(*mesh_,FieldLocation::Cell,name);
    restore(field);
    return field;
}
VectorField Frame::vectorField(const std::string& name) const {
    VectorField field(*mesh_,FieldLocation::Cell,name);
    restore(field);
    return field;
}
TensorField Frame::tensorField(const std::string& name) const {
    TensorField field(*mesh_,FieldLocation::Cell,name);
    restore(field);
    return field;
}
ScalarField Frame::faceScalarField(const std::string& name) const {
    ScalarField field(*mesh_,FieldLocation::Face,name);
    restore(field);
    return field;
}
VectorField Frame::faceVectorField(const std::string& name) const {
    VectorField field(*mesh_,FieldLocation::Face,name);
    restore(field);
    return field;
}
TensorField Frame::faceTensorField(const std::string& name) const {
    TensorField field(*mesh_,FieldLocation::Face,name);
    restore(field);
    return field;
}
} // namespace babelsim::io
