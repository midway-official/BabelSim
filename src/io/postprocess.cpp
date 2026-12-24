#include "internal/mesh_access.h"
#include "babelsim/postprocess.h"
#include "io/case_output.h"
#include "babelsim/case.h"
#include "babelsim/mesh_io.h"
#include "babelsim/result_reader.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace babelsim {
namespace {

struct Arguments {
    std::filesystem::path case_directory;
    std::string time_name;
    std::string run;
    std::vector<std::string> formats;
};

Arguments parseArguments(int argc, char* argv[]) {
    Arguments result;
    for (int index = 1; index < argc;) {
        const std::string option = argv[index++];
        if (option == "-case" || option == "-time" || option == "-run") {
            if (index == argc)
                throw std::invalid_argument("missing value for " + option);
            if (option == "-run")
                result.run = argv[index];
            else if (option == "-case")
                result.case_directory = argv[index];
            else
                result.time_name = argv[index];
            ++index;
        } else if (option == "-format") {
            while (index < argc && argv[index][0] != '-')
                result.formats.emplace_back(argv[index++]);
        } else {
            throw std::invalid_argument("unknown option " + option);
        }
    }
    if (result.case_directory.empty() || result.formats.empty()) {
        throw std::invalid_argument("usage: babelsim-post -case <case-directory> [-run <name>] [-time "
                                    "<number|latest|all>] -format <vtk|tecplot> [...]");
    }
    return result;
}

bool numericalTime(const std::string& name, double& time) {
    try {
        std::size_t consumed = 0;
        time = std::stod(name, &consumed);
        return consumed == name.size() && std::isfinite(time);
    } catch (const std::exception&) {
        return false;
    }
}

std::string xml(const std::string& text) {
    std::string result;
    for (char c : text) {
        if (c == '&')
            result += "&amp;";
        else if (c == '<')
            result += "&lt;";
        else if (c == '>')
            result += "&gt;";
        else if (c == '"')
            result += "&quot;";
        else
            result += c;
    }
    return result;
}

void writePvd(const std::filesystem::path& path, const std::vector<std::string>& times,const std::string& suffix="") {
    std::ofstream output(path);
    if (!output)
        throw std::runtime_error("cannot create PVD index: " + path.string());
    output << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" "
              "byte_order=\"LittleEndian\">\n<Collection>\n";
    for (const std::string& name : times) {
        double time;
        if (!numericalTime(name, time))
            throw std::runtime_error("PVD needs physical times");
        output << "  <DataSet timestep=\"" << std::setprecision(17) << time
               << "\" group=\"\" part=\"0\" file=\"" << xml(name) << suffix << ".vtu\"/>\n";
    }
    output << "</Collection>\n</VTKFile>\n";
    output.close();
    if (!output)
        throw std::runtime_error("cannot flush PVD index");
}

std::string componentName(const ResultField& field, int component) {
    if (field.components == 1)
        return field.info.name;
    static constexpr const char* vector_suffix[] = {"x", "y", "z"};
    static constexpr const char* tensor_suffix[] = {"xx", "xy", "xz", "yx", "yy",
                                                    "yz", "zx", "zy", "zz"};
    return field.info.name + "_" +
           (field.components == 3 ? vector_suffix[component] : tensor_suffix[component]);
}


void writeVtk(const std::filesystem::path& path, const Mesh& mesh, const ResultData& data, FieldLocation location) {
    const bool faces=location==FieldLocation::Face;
    std::ofstream output(path);
    if (!output)
        throw std::runtime_error("cannot create VTU output: " + path.string());
    output << "<?xml version=\"1.0\"?>\n"
              "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
              "<UnstructuredGrid><Piece NumberOfPoints=\""
           << mesh.vertexCount() << "\" NumberOfCells=\"" << (faces?mesh.faceCount():mesh.cellCount())
           << "\">\n"
              "<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n"
           << std::setprecision(17);
    for (const Vec3& point : detail::meshData(mesh).vertices)
        output << point.x << ' ' << point.y << ' ' << point.z << '\n';
    output << "</DataArray></Points>\n<Cells>\n"
              "<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    if (faces) {
        // VTK_POLYGON stores the original oriented vertices of each mesh face.
        for (Index f=0;f<mesh.faceCount();++f) {
            for (Index v:mesh.facePoints(f)) output << v << ' ';
            output<<'\n';
        }
        output<<"</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
        std::size_t offset=0;
        for (Index f=0;f<mesh.faceCount();++f) {
            offset+=mesh.facePoints(f).size();
            output<<offset<<'\n';
        }
        output<<"</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for (Index f=0;f<mesh.faceCount();++f) output<<"7\n";
    } else {
    std::vector<Index> connectivity;
    std::vector<Index> offsets;
    for (Index cell = 0; cell < mesh.cellCount(); ++cell) {
        std::vector<Index> vertices;
        for (Index face : mesh.cellFaces(cell)) {
            for (Index vertex : mesh.facePoints(face)) {
                if (std::find(vertices.begin(), vertices.end(), vertex) == vertices.end()) {
                    vertices.push_back(vertex);
                }
            }
        }
        connectivity.insert(connectivity.end(), vertices.begin(), vertices.end());
        offsets.push_back(static_cast<Index>(connectivity.size()));
    }
    for (Index vertex : connectivity)
        output << vertex << ' ';
    output << '\n';
    output << "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    for (Index offset : offsets)
        output << offset << '\n';
    output << "</DataArray>\n<DataArray type=\"Int64\" Name=\"faces\" format=\"ascii\">\n";
    std::vector<Index> face_offsets;
    for (Index cell = 0; cell < mesh.cellCount(); ++cell) {
        // VTK_POLYHEDRON stores one leading entry with the number of faces,
        // followed by (vertex-count, vertex-ids...) for every face.
        const Index face_count = static_cast<Index>(mesh.cellFaces(cell).size());
        Index count = 1;
        for (Index face : mesh.cellFaces(cell)) {
            ++count;
            count += static_cast<Index>(mesh.facePoints(face).size());
        }
        output << face_count;
        for (Index face : mesh.cellFaces(cell)) {
            output << ' ' << mesh.facePoints(face).size();
            for (Index vertex : mesh.facePoints(face))
                output << ' ' << vertex;
        }
        output << '\n';
        face_offsets.push_back(
            static_cast<Index>(face_offsets.empty() ? count : face_offsets.back() + count));
    }
    output << "</DataArray>\n<DataArray type=\"Int64\" Name=\"faceoffsets\" format=\"ascii\">\n";
    for (Index offset : face_offsets)
        output << offset << '\n';
    output << "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
    for (Index cell = 0; cell < mesh.cellCount(); ++cell)
        output << "42\n";
    }
    output << "</DataArray></Cells>\n<CellData>\n";
    for (const ResultField& field : data.fields) {
        if (field.info.location!=location) continue;
        output << "<DataArray type=\"Float64\" Name=\"" << xml(field.info.name)
               << "\" NumberOfComponents=\"" << field.components << "\" format=\"ascii\">\n";
        for (double value : field.values)
            output << value << '\n';
        output << "</DataArray>\n";
    }
    output << "</CellData>\n</Piece></UnstructuredGrid>\n</VTKFile>\n";
    output.close();
    if (!output)
        throw std::runtime_error("cannot flush VTU output");
}

void writeTecplot(const std::filesystem::path& path, const Mesh& mesh, const ResultData& data,FieldLocation location) {
    std::ofstream output(path);
    if (!output)
        throw std::runtime_error("cannot create Tecplot output: " + path.string());
    output << "TITLE = \"BabelSim " << data.time_name << "\"\nVARIABLES = \"X\" \"Y\" \"Z\"";
    int variables = 3;
    for (const ResultField& field : data.fields) {
        if (field.info.location!=location) continue;
        for (int component = 0; component < field.components; ++component) {
            output << " \"" << componentName(field, component) << "\"";
            ++variables;
        }
    }
    if (location==FieldLocation::Face) {
        output<<"\nZONE I="<<mesh.faceCount()<<", DATAPACKING=POINT\n"<<std::setprecision(17);
        for (Index f=0;f<mesh.faceCount();++f) {
            const auto centre=mesh.faceCentre(f);
            output<<centre.x<<' '<<centre.y<<' '<<centre.z;
            for (const auto& field:data.fields) if(field.info.location==location)
                for(int i=0;i<field.components;++i)
                    output<<' '<<field.values[static_cast<std::size_t>(f)*field.components+i];
            output<<'\n';
        }
        output.close();
        if(!output) throw std::runtime_error("cannot flush Tecplot face data");
        return;
    }
    output << "\nZONE N=" << mesh.vertexCount() << ", E=" << mesh.cellCount()
           << ", DATAPACKING=BLOCK, ZONETYPE=FEBRICK, VARLOCATION=([4-" << variables
           << "]=CELLCENTERED)\n"
           << std::setprecision(17);
    for (int coordinate = 0; coordinate < 3; ++coordinate) {
        for (const Vec3& point : detail::meshData(mesh).vertices)
            output << point[coordinate] << '\n';
    }
    for (const ResultField& field : data.fields) {
        if (field.info.location!=location) continue;
        for (int component = 0; component < field.components; ++component) {
            for (Index cell = 0; cell < mesh.cellCount(); ++cell) {
                output
                    << field.values[static_cast<std::size_t>(cell) * field.components + component]
                    << '\n';
            }
        }
    }
    for (Index cell = 0; cell < mesh.cellCount(); ++cell) {
        for (Index vertex : mesh.cellVertices(cell))
            output << vertex + 1 << ' ';
        output << '\n';
    }
    output.close();
    if (!output)
        throw std::runtime_error("cannot flush Tecplot output");
}

int run(Arguments arguments) {
    for (const std::string& format : arguments.formats) {
        if (format != "vtk" && format != "tecplot")
            throw std::invalid_argument("unknown output format " + format);
    }
    const CaseDefinition definition = readCase(arguments.case_directory);
    const OutputControl output = readOutputControl(definition);
    const auto run = arguments.run.empty() ? output.run : arguments.run;
    const auto root = io::outputPaths(definition, output, run).series;
    const bool all = arguments.time_name == "all";
    const bool latest = arguments.time_name.empty() || arguments.time_name == "latest";
    double value = 0;
    if (!all && !latest && !numericalTime(arguments.time_name, value))
        throw std::invalid_argument("-time requires a number, latest or all");
    const Mesh mesh = readMeshFile(definition.mesh_file);
    const io::Results series(mesh, root);
    auto selected = series.times();
    if (!all) selected = {latest ? selected.back() : value};
    const auto post_directory = definition.root / "post" / run;
    std::filesystem::create_directories(post_directory);
    std::map<std::string,std::vector<std::string>> vtkTimes;
    for (double t : selected) {
        const auto frame=series.at(t);
        const auto& results=frame.data();
        const auto name=frame.directory().filename().string();
        for (auto location:{FieldLocation::Cell,FieldLocation::Face}) {
            if (std::none_of(results.fields.begin(),results.fields.end(),
                [location](const auto& field){return field.info.location==location;})) continue;
            const std::string suffix=location==FieldLocation::Face?".faces":"";
            for (const auto& format:arguments.formats) {
                if(format=="vtk") {
                    writeVtk(post_directory/(name+suffix+".vtu"),mesh,results,location);
                    vtkTimes[suffix].push_back(name);
                } else {
                    writeTecplot(post_directory/(name+suffix+".dat"),mesh,results,location);
                }
            }
        }
    }
    if (all) for (const auto& [suffix,times]:vtkTimes)
        writePvd(post_directory/("series"+suffix+".pvd"),times,suffix);
    std::cout << "BabelSim postprocessed " << selected.size() << " time set(s) into " << post_directory
              << '\n';
    return 0;
}

} // 匿名命名空间
} // babelsim 命名空间

int babelsim::runPostprocess(int argc, char* argv[]) {
    try {
        return babelsim::run(babelsim::parseArguments(argc, argv));
    } catch (const std::exception& error) {
        std::cerr << "babelsim-post: " << error.what() << '\n';
        return 1;
    }
}
