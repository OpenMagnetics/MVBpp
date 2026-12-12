// mvbpp_mesh_export <mas.json> <out-base> [--format bdf|msh2|inp|vtk] [--unit m|mm] [--parts-only]
//                   [--recipe <recipe.json>] [--step] [--report <report.json>]
//
// Meshes a MAS file's magnetic (mvb::mesh::meshMagnetic, ABT #1588) and writes it in one format:
// <out-base>.<format> ("bdf" is Nastran bulk data, written as .nas). --parts-only leaves the air
// out (mvb::mesh::partsOnly: the parts by name, their terminals and skins). --step also writes
// <out-base>.step, the geometry exactly as it was meshed (millimetres). The recipe defaults to
// {} (every knob at its documented default); the effective one is written as
// <out-base>.recipe.json. A BDF takes its reference temperature from the MAS operating points'
// ambient, and comes with <out-base>.materials.json, its MAS material companion.
// --report writes what the run found as values (ABT #2646): meshed or refused with the refusal's reason
// (mvb::RefusalReason), the enamel gate's verdict and every finding with its kind. A script reads that file, never
// the words on stderr.
#include "mvb/Finding.h"
#include "mvb/FindingJson.h"
#include "mvb/Refusal.h"
#include "mvb/mesh/Mesher.h"

#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>

using namespace mvb::mesh;

namespace {

std::string slurp(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot read " + path);
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
}

void spit(const std::string& path, const std::string& bytes) {
    std::ofstream f(path, std::ios::binary);
    if (!(f << bytes)) throw std::runtime_error("cannot write " + path);
    std::cout << "wrote " << path << "\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: mvbpp_mesh_export <mas.json> <out-base> [--format bdf|msh2|inp|vtk] [--unit m|mm] "
                     "[--parts-only] [--recipe <recipe.json>] [--step] [--report <report.json>]\n";
        return 2;
    }
    mvb::FindingLog log;      // every finding and gate verdict of this run
    std::string reportPath;   // --report
    // Writes the report where one was asked for; false when it could not be written.
    const auto report = [&](bool meshed, std::size_t nodes, std::size_t elements, const std::optional<std::string>& refusalMessage,
                            const std::optional<mvb::RefusalReason>& refusalReason) {
        if (reportPath.empty()) return true;
        nlohmann::json j;
        j["input"] = std::string(argv[1]);
        j["meshed"] = meshed;
        j["nodes"] = nodes;
        j["elements"] = elements;
        j["refusal"] = nullptr;
        if (refusalMessage) j["refusal"] = mvb::refusalToJson(refusalReason, *refusalMessage);
        mvb::addToReport(j, log);
        std::ofstream f(reportPath, std::ios::binary);
        f << j.dump(1) << "\n";
        f.flush();
        if (!f.good()) std::cerr << "FAILED cannot write the report " << reportPath << "\n";
        return f.good();
    };
    try {
        const std::string base = argv[2];
        std::string format = "bdf", unit = "mm";
        bool parts = false, step = false;
        nlohmann::json recipe = nlohmann::json::object();
        for (int i = 3; i < argc; ++i) {
            const std::string a = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(a + " needs a value");
                return argv[++i];
            };
            if (a == "--format") format = value();
            else if (a == "--unit") unit = value();
            else if (a == "--parts-only") parts = true;
            else if (a == "--step") step = true;
            else if (a == "--recipe") recipe = nlohmann::json::parse(slurp(value()));
            else if (a == "--report") reportPath = value();
            else throw std::runtime_error("unknown argument " + a);
        }
        const auto mas = nlohmann::json::parse(slurp(argv[1]));
        const auto r = meshMagnetic(mas.at("magnetic"), recipe, step);
        const Mesh mesh = parts ? partsOnly(r.mesh) : r.mesh;
        std::size_t elements = 0;
        for (const auto& b : mesh.blocks) elements += b.ids.size();
        std::cout << mesh.nodeIds.size() << " nodes, " << elements << " elements; regions:";
        for (const auto& reg : mesh.regions) std::cout << " " << reg.name;
        std::cout << "\n";
        nlohmann::json options = nlohmann::json::object();
        if (format == "bdf") options["ambientTemperature"] = ambientTemperature(mas);
        const std::string ext = format == "bdf" ? "nas" : format == "msh2" ? "msh" : format;
        spit(base + "." + ext, exportMesh(mesh, format, unit, options));
        if (format == "bdf") spit(base + ".materials.json", exportMaterials(mesh).dump(2) + "\n");
        spit(base + ".recipe.json", r.sidecars.at(".recipe.json"));
        if (step) spit(base + ".step", r.sidecars.at(".step"));
        return report(true, mesh.nodeIds.size(), elements, std::nullopt, std::nullopt) ? 0 : 1;
    } catch (const mvb::Refusal& refusal) {
        std::cerr << "FAILED " << refusal.what() << "\n";
        report(false, 0, 0, refusal.what(), refusal.reason());
        return 1;
    } catch (const std::exception& e) {
        std::cerr << "FAILED " << e.what() << "\n";
        report(false, 0, 0, e.what(), std::nullopt);
        return 1;
    }
}
