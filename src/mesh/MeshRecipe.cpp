#include "mvb/mesh/MeshRecipe.h"
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <ctime>

namespace mvb::mesh {

const std::vector<RecipeKnob>& mesh_recipe_knobs() {
    static const std::vector<RecipeKnob> K = {
        // ---- what is drawn -------------------------------------------------------------------
        {"wire", "dimension", "ALFFEM_WIRE_DIM", "string", "-", "conducting",
         "conducting = bare copper cross-section (winding-loss FEM); outer = insulated envelope"},
        {"wire", "segments", "ALFFEM_MESH_SEGMENTS", "number", "-", "12",
         "MVB++ curve faceting of wires and core (0 = exact round surfaces)"},
        // ---- region sizes --------------------------------------------------------------------
        {"conductor", "target_m", "ALFFEM_COND_TARGET", "number", "m", "auto",
         "element size on and inside the conductors; auto = chord bound from the real turn clearances; corpus rule max(delta/2, dmin/4)"},
        {"conductor", "halo", "ALFFEM_COND_HALO", "number", "x target", "8",
         "reach of the conductor-size refinement into the air, in multiples of conductor.target_m; grows to the air ceiling by 2x that radius"},
        {"conductor", "ridge_sag_share", "ALFFEM_RIDGE_SAG_SHARE", "number", "x facet dip", "0.5",
         "faceted round wire, ridge arcs on the convex side of a bend: the mesh edge is kept short enough that its chord sags "
         "at most this share of the facet's own dip (sag = dip leaves the wedge under the ridge edge flat: ABT #2572); 0 = no bound"},
        {"core", "target_m", "ALFFEM_CORE_TARGET", "number", "m", "3e-4",
         "element size in the core (the core is a few % of the tets; it only gets fine where it touches the halo)"},
        {"air", "target_m", "ALFFEM_AIR_TARGET", "number", "m", "1e-3", "element size ceiling in the far air"},
        {"air", "box_margin", "ALFFEM_AIR_MARGIN", "number", "x bbox", "1.5",
         "air box = assembly bounding box scaled about its centre (E4: 2.0 moved P_ac by -0.85 %)"},
        {"gap", "divisions", "ALFFEM_GAP_DIV_3D", "number", "-", "off",
         "opt-in isotropic refinement across each core gap: elements per gap length"},
        {"gap", "radius_m", "ALFFEM_GAP_R_3D", "number", "m", "column radius", "lateral reach of the gap refinement"},
        // ---- rectangular wire: mapped hex skin blocks (built inside mesh3d) -------------------
        {"skin_mapped", "enabled", "ALFFEM_SKIN_MAPPED", "flag", "-", "off",
         "rectangular/foil wire: graded hex blocks toward all four faces instead of tets"},
        {"skin_mapped", "delta_m", "ALFFEM_SKIN_DELTA", "number", "m", "required when enabled", "skin depth the blocks are graded to"},
        {"skin_mapped", "cells", "ALFFEM_SKIN_CELLS", "number", "cells/delta", "2", "cells per skin depth at the surface (E5: 1 = +0.9 % P_ac, -16 % time)"},
        {"skin_mapped", "growth", "ALFFEM_SKIN_GROWTH", "number", "-", "1.3", "geometric growth of the block layers toward the wire centre"},
        {"skin_mapped", "h_along_m", "ALFFEM_SKIN_HLONG", "number", "m", "1e-3", "block length along the wire"},
        // ---- mesher --------------------------------------------------------------------------
        {"mesher", "algo3d", "ALFFEM_ALGO3D", "number", "gmsh id", "auto (Delaunay 1 -> HXT 10 chain)",
         "gmsh Mesh.Algorithm3D override: 1 Delaunay, 10 HXT (parallel; heap crashes on some surfaces), 4 Frontal"},
        {"mesher", "threads", "ALFFEM_GMSH_THREADS", "number", "-", "1 (gmsh default)",
         "gmsh threads for surface + HXT volume meshing (ETD34 base: 12 threads 175 s vs 337 s; mesh differs, re-validate before default)"},
        {"mesher", "retries", "ALFFEM_MESH_RETRIES", "number", "-", "3", "extra attempts of the algorithm/size ladder after a failed 3D pass"},
        {"mesher", "insert_volume_floor", "ALFFEM_MESH_INSERT_VFLOOR", "number", "x lmax^3", "1e-6",
         "Delaunay refinement refuses a point whose new tets would fall below this volume times their longest edge "
         "cubed (a point coplanar with a cavity face up to rounding: 12_boost min gamma 1e-28); 0 inserts every point"},
        {"mesher", "quality_floor", "ALFFEM_MESH_QMIN", "number", "-", "1e-6", "a mesh holding a tet below this quality (gamma: 3 x inscribed / circumscribed radius) is refused; 0 accepts every mesh"},
        {"mesher", "short_straight_curves", "ALFFEM_SHORT_STRAIGHT_CURVES", "number", "0|1", "1",
         "1: a straight curve gmsh does not hold as a Line and that is shorter than the finest size of the mesh takes no middle node "
         "(two_switch_forward: 25,320 such curves, three tets of volume 0 on one of them: ABT #2572); 0: gmsh's own middle node on each"},
        {"mesher", "optimize_netgen", "ALFFEM_MESH_NETGEN", "number", "0|1", "0",
         "run the Netgen optimiser before gmsh's own (serial, and it refines: 15_gan +65 % tets, +70-90 s, worst gamma 1e-6 -> 1e-3)"},
        {"mesher", "fragment_tolerance_m", "ALFFEM_FRAG_TOL", "number", "m", "0", "OCC fuzzy value for the solid fragment (0 = exact)"},
        {"mesher", "fragment_parallel", "ALFFEM_FRAG_PARALLEL", "number", "0|1", "0",
         "run the solid fragment on the recipe's threads (21_interleaved_flyback: 1120 s -> 180 s, but 7.6 GB -> 23.5 GB peak)"},
        {"mesher", "port_inset", "ALFFEM_PORT_INSET", "number", "x cap radius", "0.5 axis-aligned caps, 1.5 oblique",
         "how far a lead-end port face is pulled inside the air box, in cap radii"},
        // ---- knobs every corpus design plan sets but the table did not name (ABT #1588, 2026-10-03): a mesh made
        // with them recorded nothing in its recipe, so it could not be reproduced from it. Same env, same code
        // path: adding them changes no mesh, only what the recipe records.
        {"mesher", "algo3d_chain", "ALFFEM_ALGO3D_CHAIN", "string", "gmsh ids", "10,1 (HXT first, Delaunay fallback)",
         "comma-separated 3D algorithm chain, in order; the real-winding corpus asks Delaunay first (\"1,10\")"},
        {"conductor", "target_per_winding", "ALFFEM_COND_TARGET_WINDINGS", "string", "name=m;...", "off (one design-wide target)",
         "per-winding copper target, e.g. \"winding_Primary=1e-4;winding_Secondary=1.25e-4\"; a winding missing from the map throws"},
        {"geometry", "no_bobbin", "ALFFEM_NO_BOBBIN", "flag", "-", "off (the bobbin is meshed when the MAS has one)",
         "leave the bobbin out of the meshed geometry"},
        {"geometry", "weld_all", "MVB_WELD_ALL", "flag", "-", "off (weld only the junctions the overlap gate selects)",
         "MVB++ welds EVERY bridged junction, tangent ones included (meshability over build speed)"},
        // ---- alffem_skinlayer: MMG anisotropic layers on the conformal mesh (round wire) --------
        {"layers", "enabled", "ALFFEM_LAYERS_ENABLED", "flag", "-", "off", "run alffem_skinlayer after the conformal mesh (round/litz wire)"},
        {"layers", "delta_m", "ALFFEM_LAYERS_DELTA", "number", "m", "required when enabled",
         "layer depth = skin depth of the highest harmonic MKF keeps at a 10 % threshold (corpus rule)"},
        // Inputs have no default (the tool refuses a missing one; the design plan states them and why).
        // Everything else the tool derives and records under provenance.derived of its recipe.
        {"layers", "cells", "ALFFEM_LAYERS_CELLS", "number", "cells/delta", "required", "cells across one skin depth at the copper surface"},
        {"layers", "h_tan_m", "ALFFEM_LAYERS_HTAN", "number", "m", "required", "element size along the copper surface / wire"},
        {"layers", "deep_m", "ALFFEM_SKIN_DEEP", "number", "m", "required", "layer size cap through the conductor thickness (h_deep)"},
        {"layers", "mmg_hgrad", "ALFFEM_MMG_HGRAD", "number", "-", "required", "MMG gradation (max size ratio between neighbours); the layer count derives from it"},
        {"layers", "n_layers", "ALFFEM_SKIN_LAYERS", "number", "-", "derived: 1 + ceil(ln(h_deep/h_surface)/ln(hgrad))", "layers between the wall and deep_m; the growth derives from it"},
        {"layers", "mmg_memory_mb", "ALFFEM_MMG_MEM", "number", "MB", "derived: memory available to the process", "MMG memory cap"},
    };
    return K;
}

static std::string num_to_env(const nlohmann::json& v) {
    if (v.is_number_integer()) return std::to_string(v.get<long long>());
    char b[64]; std::snprintf(b, sizeof b, "%.12g", v.get<double>()); return b;
}

std::vector<std::string> apply_mesh_recipe(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("mesh recipe: cannot open " + path);
    nlohmann::json r; in >> r;
    if (!r.is_object()) throw std::runtime_error("mesh recipe: top level must be an object");
    const auto& K = mesh_recipe_knobs();
    // VALIDATE EVERYTHING FIRST, THEN SET (2026-10-03): the old single pass called setenv for every good key it met
    // before throwing on an unknown or mistyped one, so a bad recipe left part of itself in the environment of a
    // process that might catch the exception and go on meshing.
    struct Change { const RecipeKnob* k; bool unset; std::string value; std::string key; bool byNull = false; };
    std::vector<Change> changes; std::vector<std::string> overridden, unknown;
    for (auto it = r.begin(); it != r.end(); ++it) {
        const std::string sec = it.key();
        if (sec == "recipe_version" || sec == "provenance" || sec == "_doc" || sec == "name" || sec == "notes") continue;
        if (!it.value().is_object()) { unknown.push_back(sec); continue; }
        // a section no knob lives in is unknown even when it is empty (it used to pass: nothing in it to look up)
        if (std::none_of(K.begin(), K.end(), [&](const RecipeKnob& kk) { return sec == kk.section; })) { unknown.push_back(sec); continue; }
        for (auto jt = it.value().begin(); jt != it.value().end(); ++jt) {
            const std::string key = jt.key();
            if (key == "_doc" || key == "default") continue;
            const RecipeKnob* k = nullptr;
            for (const auto& kk : K) if (sec == kk.section && key == kk.key) { k = &kk; break; }
            if (!k) { unknown.push_back(sec + "." + key); continue; }
            const auto& v = jt.value();
            if (v.is_null()) { changes.push_back({k, true, {}, sec + "." + key, true}); continue; }
            if (std::string(k->kind) == "flag") {
                if (!v.is_boolean()) throw std::runtime_error("mesh recipe: " + sec + "." + key + " must be true/false");
                if (!v.get<bool>()) { changes.push_back({k, true, {}, sec + "." + key}); continue; }
                changes.push_back({k, false, "1", sec + "." + key});
            } else if (std::string(k->kind) == "number") {
                if (!v.is_number()) throw std::runtime_error("mesh recipe: " + sec + "." + key + " must be a number (" + k->unit + ")");
                changes.push_back({k, false, num_to_env(v), sec + "." + key});
            } else {
                if (!v.is_string()) throw std::runtime_error("mesh recipe: " + sec + "." + key + " must be a string");
                changes.push_back({k, false, v.get<std::string>(), sec + "." + key});
            }
        }
    }
    if (!unknown.empty()) {
        std::string m = "mesh recipe " + path + ": unknown key(s):";
        for (const auto& u : unknown) m += " " + u;
        throw std::runtime_error(m + " (see alffem_mesh3d --recipe-template for the accepted set)");
    }
    for (const auto& c : changes) {
        const char* was = std::getenv(c.k->env);
        if (c.unset) {
            if (was) { overridden.push_back(std::string(c.k->env) + (c.byNull ? " (unset by null)" : "")); unsetenv(c.k->env); }
            continue;
        }
        if (was && c.value != was) overridden.push_back(std::string(c.k->env) + "=" + was + " -> " + c.value);
        setenv(c.k->env, c.value.c_str(), 1);
    }
    return overridden;
}

nlohmann::json effective_mesh_recipe(const std::vector<std::string>& sections, const nlohmann::json& provenance) {
    nlohmann::json r; r["recipe_version"] = 1;
    for (const auto& k : mesh_recipe_knobs()) {
        if (!sections.empty()) { bool keep = false; for (const auto& s : sections) if (s == k.section) keep = true; if (!keep) continue; }
        nlohmann::json e;
        const char* v = std::getenv(k.env);
        if (std::string(k.kind) == "flag") e = (v != nullptr);
        else if (!v) e = nullptr;
        else if (std::string(k.kind) == "number") { char* end = nullptr; double d = std::strtod(v, &end); e = (end && *end == 0) ? nlohmann::json(d) : nlohmann::json(std::string(v)); }
        else e = std::string(v);
        r[k.section][k.key] = e;
        if (!v) r[k.section][std::string(k.key) + "_default"] = k.def;
        r[k.section]["_unit_" + std::string(k.key)] = k.unit;
    }
    r["provenance"] = provenance;
    std::time_t t = std::time(nullptr); char buf[32]; std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    r["provenance"]["written"] = buf;
    return r;
}

nlohmann::json mesh_recipe_template() {
    nlohmann::json r; r["recipe_version"] = 1;
    r["_doc"] = "AlfFEM mesh recipe: null = tool default; lengths in metres unless the unit says otherwise; unknown keys are refused";
    for (const auto& k : mesh_recipe_knobs()) {
        r[k.section][k.key] = nullptr;
        r[k.section]["_doc_" + std::string(k.key)] = std::string(k.doc) + " [" + k.unit + "; default " + k.def + "; env " + k.env + "]";
    }
    return r;
}

void write_mesh_recipe(const std::string& path, const nlohmann::json& recipe) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("mesh recipe: cannot write " + path);
    out << recipe.dump(2) << "\n";
}

} // namespace mvb::mesh
