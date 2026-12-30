// Model input has no implicit node numbering, element order or structured grid.
#pragma once
#include "matrix.h"
#if __has_include("json/json.hpp")
#include "json/json.hpp"
#else
#include <nlohmann/json.hpp>
#endif
#include <cmath>
#include <set>

namespace Resident
{
using Json = nlohmann::json;
using Dof  = std::pair<int64_t, std::string>;

inline Json read_json(const std::filesystem::path& path)
{
    std::ifstream file(path);
    require(bool(file), "Cannot open " + path.string());
    return Json::parse(file);
}

// Reject misspelled and unsupported inputs instead of ignoring them.
inline void check_names(const Json& object, const std::string& where, const std::set<std::string>& known)
{
    for (const auto& [name, value] : object.items())
        require(known.count(name), "Unknown input " + name + " in " + where);
}

inline std::set<std::string> material_names(const std::string& law)
{
    // kratos holds the source properties for reference runs with the C++ laws.
    std::set<std::string> names{"law", "kratos"};
    if (law == "diffusion") names.insert({"field", "conductivity", "reaction"});
    if (law == "operator") names.insert("matrix");
    if (law == "truss") names.insert("ea");
    if (law == "beam") names.insert({"ea", "ei"});
    if (names.size() > 2) return names;
    names.insert({"nu", "k0", "storage", "hydraulics"});
    if (law == "elastic") names.insert("young");
    else names.insert({"max_substeps", "pc"});
    if (law.rfind("hardening_soil", 0) == 0)
        names.insert({"young", "e50", "shift", "strength", "alpha", "aspect", "href", "eur_over_ei",
                      "g0_over_gur", "sin_critical", "rf", "pref", "pmin", "exponent", "gamma07",
                      "tensile_strength", "void_ratio", "critical_void_ratio"});
    if (law.find("cam_clay") != law.npos || law.rfind("soft_soil", 0) == 0)
        names.insert({"lambda", "kappa", "M"});
    if (law.find("cam_clay") != law.npos) names.insert("shear");
    if (law.rfind("soft_soil", 0) == 0) names.insert({"phi", "psi", "cohesion"});
    if (law == "soft_soil_creep") names.insert({"mu", "tau"});
    return names;
}

struct Model {
    System                   system;
    std::vector<Dof>         equations;
    std::vector<std::string> names;
    std::vector<int>         bars;
    bool has_cam = false, has_soft = false, has_hardening = false, output_points = false;
    bool output_fields = true;
    std::vector<int> selected;

    Model(const Json& input, Json shapes, bool gpu = false)
    {
        auto& s = system;
        auto& m = s.m;
        auto& a = s.ids;
        // days, depth and settlement_mm describe a case for the comparison scripts.
        check_names(input, "the model", {"dimension",    "linear_solver",  "linear_iterations",
                                         "axisymmetric", "vertical_axis",  "stages",
                                         "write_fields", "write_points",   "fields",
                                         "nodes",        "extra_dofs",     "capture",
                                         "shapes",       "blocks",         "materials",
                                         "fixed",        "pressure_scale", "days",
                                         "depth",        "settlement_mm"});
        m.dim             = input.at("dimension");
        const auto solver = input.value("linear_solver", std::string("direct"));
        require(solver == "direct" || solver == "bicgstab", "Expected direct or bicgstab");
        if (solver == "bicgstab") {
            m.max_iterations = input.value("linear_iterations", 1000);
            require(m.max_iterations > 0 && m.max_iterations <= 100000,
                    "Invalid Krylov iteration limit");
        }
        require(m.dim == 2 || m.dim == 3, "Expected working dimension 2 or 3");
        m.axis     = input.value("axisymmetric", false) ? 1 : 0;
        m.vertical = input.value("vertical_axis", m.dim - 1);
        require(m.vertical >= 1 && m.vertical < m.dim,
                "Use Y (1) or Z (2 in 3D) for the vertical axis");
        require(!m.axis || m.dim == 2, "Axisymmetry requires a radial/axial mesh");
        const auto& stages = input.at("stages");
        m.nstage           = checked(stages.size());
        require(stages.is_array() && m.nstage > 0, "No stages");
        output_fields = input.value("write_fields", true);

        output_points = input.value("write_points", false);
        std::map<int64_t, int>   nodes;
        std::map<Dof, int>       index;
        std::vector<Coordinate>  coords;
        std::vector<double>      xyz;
        std::vector<std::string> displacement{"DISPLACEMENT_X", "DISPLACEMENT_Y"};
        if (m.dim == 3) displacement.push_back("DISPLACEMENT_Z");
        const auto fields = input.value("fields", displacement);
        Indices    types;
        auto       add_dof = [&](int64_t id, const std::string& field) {
            require(!field.empty() && nodes.count(id), "Invalid field or missing node");
            require(index.emplace(Dof{id, field}, checked(index.size())).second,
                    "Duplicate nodal DOF");
            s.location.push_back(coords[nodes.at(id)]);
            equations.emplace_back(id, field);
            const auto it = std::find(displacement.begin(), displacement.end(), field);
            types.push_back(it == displacement.end() ? -1 : int(it - displacement.begin()));
        };
        for (const auto& row : input.at("nodes")) {
            require(row.is_array() && row.size() == size_t(m.dim + 1) && row[0].is_number_integer(), "Invalid node");
            const int64_t id = row[0];
            require(id > 0 && nodes.emplace(id, checked(nodes.size())).second,
                    "Duplicate or nonpositive node ID");
            Coordinate x{};
            for (int j = 0; j < m.dim; ++j)
                x[j] = row[j + 1];
            require(!m.axis || x[0] >= 0, "Negative radius");
            coords.push_back(x);
            xyz.insert(xyz.end(), x.begin(), x.end());
            for (const auto& field : fields)
                add_dof(id, field);
        }
        if (input.contains("extra_dofs"))
            for (const auto& dof : input.at("extra_dofs"))
                add_dof(dof.at(0), dof.at(1));
        auto equation = [&](const Json& item) {
            const Dof q{item.at(0), item.at(1)};
            require(index.count(q), "Unknown DOF " + std::to_string(q.first) + " " + q.second);
            return index.at(q);
        };
        const int n = checked(equations.size());
        require(n > 0, "No equations");
        m.coordinates = s.Input(xyz);
        m.flags       = s.Append(types);
        if (input.contains("capture"))
            for (const auto& item : input.at("capture"))
                selected.push_back(equation(item));
        m.capture  = s.Append(selected);
        m.ncapture = checked(selected.size());

        std::vector<Indices> rows(n), incident(n);
        const size_t         stage_size = size_t(n) * m.nstage;
        // Three per-stage scalar arrays must fit in the same indexed workspace.
        // Check before constructing large temporary arrays.
        checked(3 * stage_size);
        require((sizeof(int) + 3 * sizeof(double)) * stage_size + reserve <= budget,
                "Stage arrays exceed host memory budget");
        Indices                    constraints(stage_size, 4);
        std::map<std::string, int> rules, pressure_rules;
        if (input.contains("shapes")) shapes.update(input.at("shapes"));
        Indices elements, point_cell;
        size_t  geometry = 0, auxiliary = 0;
        for (const auto& block : input.at("blocks")) {
            const std::string type   = block.at("geometry");
            const bool        custom = type == "Custom";
            require(custom || shapes.contains(type), "Unknown geometry " + type);
            const Json& shape = custom ? block : shapes.at(type);
            const int   count = shape.at("nodes");
            require(count > 0 && (custom || int(shape.at("dimension")) == m.dim),
                    "Incorrect geometry dimension");
            const auto& material = input.at("materials").at(block.at("material").get<std::string>());
            const std::string                law = material.at("law");
            const std::map<std::string, int> kinds{{"elastic", ELASTIC},
                                                   {"diffusion", SCALAR},
                                                   {"operator", OPERATOR},
                                                   {"truss", BAR},
                                                   {"beam", BEAM},
                                                   {"cam_clay", ORIGINAL},
                                                   {"modified_cam_clay", MODIFIED},
                                                   {"soft_soil", SOFT},
                                                   {"soft_soil_creep", CREEP},
                                                   {"hardening_soil", HARDENING},
                                                   {"hardening_soil_small_strain", HARDENING}};
            require(kinds.count(law), "Unsupported material " + law);
            check_names(material, "material " + law, material_names(law));
            check_names(block, "a block", {"material",     "geometry",
                                           "connectivity", "start",
                                           "stop",         "fields",
                                           "local_dofs",   "pressure_interpolation",
                                           "vertical",     "vertical_gradient",
                                           "ocr",          "body",
                                           "water",        "storage_from",
                                           "measure",      "dimension",
                                           "nodes",        "local",
                                           "points",       "pressure"});
            const int kind  = kinds.at(law);
            const int local = shape.value("local", 0);
            const int from = block.value("start", 1) - 1, to = block.value("stop", m.nstage + 1) - 1;
            require(from >= 0 && from < to && to <= m.nstage, "Invalid element stages");
            auto dofs = displacement;
            if (kind == SCALAR) dofs = {material.at("field").get<std::string>()};
            if (kind == OPERATOR) dofs = block.value("fields", fields);
            if (kind == BEAM) dofs.push_back("BENDING_MOMENT");
            const int width = checked(dofs.size());
            const int nd    = checked(size_t(count) * width);
            require(nd > 0 || (kind == OPERATOR && block.contains("local_dofs")), "Empty element");
            require((kind > HARDENING && kind < ORIGINAL) || local == m.dim,
                    "Soil and elastic solids require full-dimensional geometry");
            require(kind != BEAM || (m.dim == 2 && count == 2), "Beam requires two 2D nodes");
            require(kind != BAR || count == 2, "Truss requires two nodes");
            const bool coupled        = material.contains("hydraulics");
            const auto pressure_basis = block.value("pressure_interpolation", std::string("equal"));
            const bool corners        = pressure_basis == "corners";
            require(pressure_basis == "equal" || (corners && coupled && shape.contains("pressure")),
                    "No matching pressure interpolation for " + type);
            require(!coupled || (kind <= HARDENING || kind >= ORIGINAL),
                    "Hydraulic coupling requires a solid");
            has_hardening |= kind == HARDENING;
            has_cam |= kind == ORIGINAL || kind == MODIFIED;
            has_soft |= kind == SOFT || kind == CREEP;
            int rule = 0, nq = 0, pressure_rule = 0, pressure_count = 0;
            if (kind <= SCALAR || kind >= ORIGINAL) {
                require(local >= 0 && local <= m.dim, "Invalid local dimension");
                const auto& points = shape.at("points");
                nq                 = checked(points.size());
                require(nq > 0 && points.is_array(), "Missing quadrature for " + type);
                if (!custom && rules.count(type)) rule = rules.at(type);
                else {
                    std::vector<double> values;
                    for (const auto& row : points) {
                        require(row.size() == 1 + size_t(count) * (1 + local),
                                "Inconsistent quadrature");
                        for (const auto& value : row)
                            values.push_back(value.get<double>());
                    }
                    rule        = s.Input(values);
                    rules[type] = rule;
                }
                if (coupled) pressure_count = count;
                if (corners) {
                    const auto& p        = shape.at("pressure");
                    pressure_count       = p.at("nodes");
                    const auto& points_p = p.at("points");
                    require(pressure_count > local && pressure_count < count &&
                                points_p.is_array() && checked(points_p.size()) == nq,
                            "Invalid corner pressure basis");
                    if (!custom && pressure_rules.count(type))
                        pressure_rule = pressure_rules.at(type);
                    else {
                        std::vector<double> values;
                        for (const auto& row : points_p) {
                            require(row.size() == size_t(pressure_count) * (1 + local),
                                    "Inconsistent pressure quadrature");
                            for (const auto& value : row)
                                values.push_back(value.get<double>());
                        }
                        pressure_rule        = s.Input(values);
                        pressure_rules[type] = pressure_rule;
                    }
                }
            }
            std::vector<double> card(MP);
            card[E_MOD]     = material.value("young", 0.);
            card[POISSON]   = material.value("nu", .2);
            card[K_ZERO]    = material.value("k0", .5);
            card[V_INIT]    = block.value("vertical", 0.);
            card[V_GRAD]    = block.value("vertical_gradient", 0.);
            card[OCR]       = block.value("ocr", 1.);
            card[BODY]      = block.value("body", 0.);
            card[WATER]     = block.value("water", 0.);
            card[BULK]      = material.value("storage", 0.);
            card[UNDRAINED] = block.value("storage_from", m.nstage + 1) - 1;
            card[MEASURE]   = block.value("measure", 1.);
            require(card[MEASURE] > 0 && card[BULK] >= 0 && card[OCR] >= 1,
                    "Invalid section properties");
            if (kind <= HARDENING)
                require(card[E_MOD] > 0 && card[POISSON] > -1 && card[POISSON] < .5,
                        "Invalid elasticity");
            if (kind == HARDENING) {
                card[E_FIFTY]  = material.at("e50");
                card[SHIFT]    = material.at("shift");
                card[STRENGTH] = material.at("strength");
                card[ALPHA]    = material.at("alpha");
                card[ASPECT]   = material.at("aspect");
                card[HREF]     = material.at("href");
                card[RATIO]    = material.value("eur_over_ei", 0.);
                card[G_ZERO]   = material.value("g0_over_gur", 0.);
                card[SIN_PHI]  = material.at("sin_critical");
                card[POWER]    = material.value("rf", .9);
                card[PREF]     = material.value("pref", 100.);
                card[PMIN]     = material.value("pmin", .01);
                require(card[ASPECT] > 0 && card[HREF] > 0 && card[E_FIFTY] > 0 && card[SHIFT] >= 0 &&
                            card[STRENGTH] > 0 && card[K_ZERO] > 0 && card[K_ZERO] < 1 &&
                            card[PREF] > 0 && card[PMIN] > 0 && card[POWER] > 0 && card[POWER] < 1 &&
                            (card[G_ZERO] > 0) == (law == "hardening_soil_small_strain"),
                        "Invalid calibrated HS properties");
                card[EXPONENT]   = material.at("exponent");
                card[GAMMA07]    = material.value("gamma07", 0.);
                card[TENSION]    = card[G_ZERO] > 0 || material.contains("tensile_strength");
                card[VOID_RATIO] = material.value("void_ratio", 0.);
                card[SPLITS]     = material.value("max_substeps", 4096);
                card[PC_INITIAL] = material.value("pc", 0.);
                require(card[SPLITS] >= 1 && card[SPLITS] <= 4096,
                        "Invalid Hardening Soil substep budget");
                require(
                    card[EXPONENT] >= 0 && card[EXPONENT] <= 1 && card[SIN_PHI] >= 0 && card[SIN_PHI] < 1 &&
                        (card[G_ZERO] == 0 || (card[G_ZERO] >= 1 && card[GAMMA07] > 0 && card[RATIO] > 0)) &&
                        card[VOID_RATIO] >= 0 && card[PC_INITIAL] >= 0 &&
                        material.value("tensile_strength", 0.) == 0 && !material.contains("critical_void_ratio"),
                    "Invalid or unsupported HS parameters");
            }
            if (kind >= ORIGINAL && kind <= CREEP) {
                card[LAMBDA]     = material.at("lambda");
                card[KAPPA]      = material.at("kappa");
                card[CAP_SLOPE]  = material.at("M");
                card[PC_INITIAL] = material.at("pc");
                // The defaults of the Kratos laws.
                card[SPLITS] =
                    material.value("max_substeps", kind == ORIGINAL || kind == MODIFIED ? 64 : 256);
                require(card[KAPPA] > 0 && card[LAMBDA] > card[KAPPA] && card[CAP_SLOPE] > 0 &&
                            card[V_INIT] > 0 && card[PC_INITIAL] > 0 && card[K_ZERO] > 0 && card[SPLITS] >= 1 &&
                            card[SPLITS] <= 65536 && card[POISSON] > -1 && card[POISSON] < .5,
                        "Invalid clay material");
                if (kind == ORIGINAL || kind == MODIFIED) {
                    require(material.contains("shear") != material.contains("nu"),
                            "Cam Clay requires shear or nu");
                    card[SHEAR] = material.value("shear", 0.);
                    require(!material.contains("shear") || card[SHEAR] > 0,
                            "Invalid shear modulus");
                } else {
                    const double phi = material.at("phi"), psi = material.value("psi", 0.);
                    const double cohesion = material.value("cohesion", 0.);
                    require(phi > 0 && phi < 90 && psi >= 0 && psi <= phi && cohesion >= 0,
                            "Invalid Soft Soil angles");
                    const double rad = std::acos(-1.) / 180.;
                    card[SIN_PHI]    = std::sin(phi * rad);
                    card[SIN_PSI]    = std::sin(psi * rad);
                    card[SHIFT]      = cohesion / std::tan(phi * rad);
                    require(card[CAP_SLOPE] > 6 * card[SIN_PHI] / (3 - card[SIN_PHI]),
                            "Soft Soil cap slope too small");
                    if (kind == CREEP) {
                        card[MU_STAR] = material.at("mu");
                        card[TAU]     = material.at("tau");
                        require(card[MU_STAR] > 0 && card[TAU] > 0, "Invalid creep parameters");
                    }
                }
            }
            if (coupled) {
                const auto& h = material.at("hydraulics");
                check_names(h, "hydraulics", {"mobility", "compressibility", "permeability_factor"});
                const auto conductivity = h.at("mobility").get<std::vector<double>>();
                require(checked(conductivity.size()) == m.dim,
                        "One hydraulic mobility per dimension required");
                for (int j = 0; j < m.dim; ++j) {
                    require(conductivity[j] >= 0, "Negative mobility");
                    card[FLOW_X + j] = conductivity[j];
                }
                card[COMPRESS]       = h.at("compressibility");
                card[K_CHANGE]       = h.value("permeability_factor", 0.);
                card[PRESSURE_SCALE] = input.value("pressure_scale", 1.);
                card[COUPLED]        = 1.;
                require(card[COMPRESS] > 0 && card[PRESSURE_SCALE] > 0 && card[K_CHANGE] >= 0 && card[BULK] == 0, "Use positive compressibility and scaling, with no mean storage in coupled solids");
                m.hydraulic = 1;
            }
            if (kind == SCALAR) {
                card[E_MOD]   = material.value("conductivity", 1.);
                card[POISSON] = material.value("reaction", 0.);
                require(card[E_MOD] >= 0 && card[POISSON] >= 0, "Invalid diffusion coefficient");
            }
            if (kind == BAR || kind == BEAM) {
                card[E_MOD]   = material.at("ea");
                card[POISSON] = kind == BEAM ? material.at("ei").get<double>() : 1.;
                require(card[E_MOD] > 0 && card[POISSON] > 0, "Invalid structural stiffness");
            }
            const int   prop  = s.Input(card);
            const auto& cells = block.at("connectivity");
            require(cells.is_array() && !cells.empty(), "No connectivity");
            for (const auto& row : cells) {
                require(row.is_array() && checked(row.size()) == count,
                        "Incorrect node count for " + type);
                Indices           eq, node_ids;
                std::set<int64_t> unique;
                for (const auto& id : row) {
                    const auto node = id.get<int64_t>();
                    require(id.is_number_integer() && nodes.count(node) && unique.insert(node).second,
                            "Invalid connectivity");
                    node_ids.push_back(nodes.at(node));
                    if (!block.contains("local_dofs"))
                        for (const auto& field : dofs)
                            eq.push_back(index.at({node, field}));
                }
                if (block.contains("local_dofs")) {
                    require(kind == OPERATOR, "local_dofs is only for supplied element matrices");
                    for (const auto& q : block.at("local_dofs")) {
                        const int j = q.at(0);
                        require(j >= 0 && j < count, "Local node index is out of bounds");
                        eq.push_back(index.at({row[j], q.at(1)}));
                    }
                }
                for (int j = 0; j < pressure_count; ++j) {
                    const auto p = index.at({row[j], "WATER_PRESSURE"});
                    eq.push_back(p);
                    a[m.flags + p] = -2;
                }
                const int nloc = checked(eq.size());
                require(nloc > 0 && std::set<int>(eq.begin(), eq.end()).size() == eq.size(),
                        "Empty or repeated local DOF");
                const int e = checked(elements.size() / ES);
                int       K = rule;
                if (kind == OPERATOR) {
                    const auto& matrix = material.at("matrix");
                    require(checked(matrix.size()) == nloc, "Element matrix row count");
                    std::vector<double> vals;
                    for (const auto& r : matrix) {
                        require(checked(r.size()) == nloc, "Element matrix column count");
                        for (const auto& val : r)
                            vals.push_back(val.get<double>());
                    }
                    K = s.Input(vals);
                }
                const int id = kind == BAR ? checked(bars.size()) : -1;
                if (kind == BAR) bars.push_back(e);
                const int map = s.Integers(size_t(nloc) * nloc);
                elements.insert(elements.end(),
                                {kind, nloc, nq, checked(point_cell.size()), local, s.Append(eq),
                                 prop, K, checked(geometry), map, from, to, checked(auxiliary),
                                 s.Append(node_ids), id, count, pressure_rule});
                point_cell.insert(point_cell.end(), nq, e);
                geometry += size_t(nq) * (2 + 4ull * (count + (corners ? pressure_count : 0)));
                auxiliary += nloc + 2;
                for (int i = 0; i < nloc; ++i) {
                    const int u = eq[i];
                    rows[u].insert(rows[u].end(), eq.begin(), eq.end());
                    incident[u].push_back(e);
                    incident[u].push_back(i);
                    for (int t = from; t < to; ++t)
                        constraints[t * n + u] = 0;
                }
            }
        }
        const int matrix_slots = s.Pattern(rows, gpu && m.max_iterations);
        m.cells                = checked(elements.size() / ES);
        require(m.cells > 0, "No elements");
        m.elements   = s.Append(elements);
        m.points     = checked(point_cell.size());
        m.point_cell = s.Append(point_cell);
        for (int e = 0; e < m.cells; ++e) {
            const int head = e * ES;
            const int w = elements[head + ND], eq = elements[head + DOF], map = elements[head + MAP];
            for (int i = 0; i < w; ++i) {
                const int   u   = a[eq + i];
                const auto& adj = rows[u];
                for (int j = 0; j < w; ++j) {
                    const auto at    = std::lower_bound(adj.begin(), adj.end(), a[eq + j]);
                    const int  entry = int(at - adj.begin());
                    a[map + i * w + j] = m.slices ? a[m.slices + u] + SLICE * entry : a[m.rows + u] + entry;
                }
            }
        }
        m.assembly = s.Integers(size_t(n) + 1);
        for (int i = 0; i < n; ++i) {
            const int off     = s.Append(incident[i]);
            a[m.assembly + i] = off;
        }
        a[m.assembly + n] = checked(a.size());
        Indices             stage;
        std::vector<double> params, load(stage_size), prescribed(stage_size), predictor(stage_size);
        int                 expected = 0;
        m.feedback                   = s.Integers(m.nstage);
        for (int t = 0; t < m.nstage; ++t) {
            const auto& definition = stages[t];
            names.push_back(definition.at("name"));
            check_names(definition, "stage " + names.back(),
                        {"name",
                         "fixed",
                         "prescribed",
                         "loads",
                         "outflow",
                         "predictor",
                         "surface_load",
                         "rebuild",
                         "reset_displacements",
                         "line_search",
                         "extrapolate",
                         "adaptive",
                         "sudden",
                         "steps",
                         "targets",
                         "vertical_load",
                         "balance_check",
                         "min_increment",
                         "absolute_tolerance",
                         "relative_tolerance",
                         "duration"});
            auto apply = [&](const Json& list, int action, std::vector<double>& target) {
                for (const auto& item : list) {
                    const int i = t * n + equation(item);
                    if (action == 1) {
                        if (constraints[i] != 4) constraints[i] = 1;
                    } else {
                        require(constraints[i] != 4, "Load or imposed motion on inactive DOF");
                        if (action == 2) constraints[i] = 2;
                        const bool flow = a[m.flags + i - t * n] == -2;
                        require(action != 3 || flow,
                                "Outflow requires a coupled WATER_PRESSURE equation");
                        require(action != 0 || !flow, "Use outflow for hydraulic boundary volumes");
                        target[i] += item.at(2).get<double>() *
                                     (action == 3 ? input.value("pressure_scale", 1.) : 1.);
                    }
                }
            };
            if (input.contains("fixed")) apply(input.at("fixed"), 1, prescribed);
            if (definition.contains("fixed")) apply(definition.at("fixed"), 1, prescribed);
            if (definition.contains("prescribed"))
                apply(definition.at("prescribed"), 2, prescribed);
            if (definition.contains("loads")) apply(definition.at("loads"), 0, load);
            if (definition.contains("outflow")) apply(definition.at("outflow"), 3, load);
            if (definition.contains("predictor")) apply(definition.at("predictor"), 4, predictor);
            // Each feedback term is a tributary weight times a clipped
            // pressure, corrected by the interpolated accepted displacement.
            const bool feedback = definition.contains("surface_load");
            if (feedback) {
                require(!definition.value("rebuild", true) &&
                            !definition.value("reset_displacements", false),
                        "Feedback requires incremental, continuous displacements");
                std::vector<Indices> gather(n);
                for (const auto& item : definition.at("surface_load")) {
                    const int row = index.at({item.at(0), displacement[m.vertical]});
                    const int j   = index.at({item.at(1), displacement[m.vertical]});
                    const int k   = index.at({item.at(2), displacement[m.vertical]});
                    const double w = item.at(3), weight = item.at(4), q = item.at(5), water = item.at(6);
                    require(w >= 0 && w <= 1 && water >= 0, "Invalid surface weight");
                    const int offset = s.Input({w, weight, q, water});
                    gather[row].insert(gather[row].end(), {j, k, offset});
                }
                const int ptr     = s.Integers(n + 1);
                a[m.feedback + t] = ptr;
                for (int i = 0; i < n; ++i) {
                    const int start = s.Append(gather[i]);
                    a[ptr + i]      = start;
                }
                a[ptr + n] = checked(a.size());
            }
            const int flags = (definition.value("rebuild", true) ? REBUILD : 0) |
                              (feedback ? FEEDBACK : 0) |
                              (definition.value("reset_displacements", false) ? ZERO_U : 0) |
                              (definition.value("line_search", true) ? SEARCH : 0) |
                              (definition.value("extrapolate", true) ? PREDICT : 0) |
                              (definition.value("adaptive", true) ? ADAPT : 0) |
                              (definition.value("sudden", false) ? SUDDEN : 0);
            std::vector<double> targets;
            const int           steps = definition.value("steps", 1);
            require(steps > 0 && steps <= 1000000, "Invalid step count");
            if (definition.contains("targets"))
                targets = definition.at("targets").get<std::vector<double>>();
            else
                for (int i = 1; i <= steps; ++i)
                    targets.push_back(double(i) / steps);
            require(!targets.empty() && targets.front() >= 0 && targets.back() == 1.,
                    "Stage must reach fraction 1");
            for (size_t i = 1; i < targets.size(); ++i)
                require(targets[i] > targets[i - 1], "Stage targets must increase");
            stage.insert(stage.end(), {flags, s.Input(targets), checked(targets.size()), steps});
            params.push_back(definition.value("vertical_load", 0.));
            params.push_back(definition.value("balance_check", false) ? 1. : 0.);
            const double min_step = definition.value("min_increment", 1. / 131072);
            const double absolute = definition.value("absolute_tolerance", -1.);
            const double relative = definition.value("relative_tolerance", -1.);
            require(min_step > 0 && min_step <= 1, "Invalid minimum increment");
            require((absolute == -1 && relative == -1) ||
                        (absolute >= 0 && relative >= 0 && relative < 1 && absolute + relative > 0),
                    "Specify a valid pair of absolute and relative tolerances");
            const double duration = definition.value("duration", 0.);
            require(duration >= 0 && (!m.hydraulic || duration > 0) &&
                        (!has_soft || definition.contains("duration")),
                    "Specify clay stage duration");
            params.insert(params.end(),
                          {min_step, absolute, relative, duration, input.value("pressure_scale", 1.)});
            expected = checked(size_t(expected) + targets.size());
        }
        m.stages      = s.Append(stage);
        m.stage_data  = s.Input(params);
        m.constraints = s.Append(constraints);
        m.loads       = s.Input(load);
        m.prescribed  = s.Input(prescribed);
        m.predictor   = s.Input(predictor);
        m.capacity    = checked(4ull * expected + 128);
        m.supports    = checked(bars.size());

        m.previous_load  = s.Reserve(n);
        m.load_increment = s.Reserve(n);
        m.radius         = s.Reserve(m.axis ? m.points : 0);
        m.geometry       = s.Reserve(geometry);
        m.increments     = s.Reserve(auxiliary);
        m.history_width  = has_hardening ? 17 : 9;
        m.history        = s.Reserve(2ull * m.history_width * m.points);
        m.tangent        = s.Reserve((m.axis ? 16ull : m.dim == 2 ? 9ull : 36ull) * m.points);
        m.change         = s.Reserve(6ull * m.points);
        m.pressure       = s.Reserve(2ull * m.cells);
        m.volume         = s.Reserve(2ull * m.cells);
        m.invalid        = s.Integers(m.points);
        m.matrix         = s.Reserve(matrix_slots);
        m.rhs            = s.Reserve(n);
        m.direction      = s.Reserve(n);
        m.u              = s.Reserve(n);
        m.du             = s.Reserve(n);
        m.trial          = s.Reserve(n);
        m.force          = s.Reserve(n);
        m.accepted       = s.Reserve(n);
        m.release        = s.Reserve(n);
        m.reactions      = s.Reserve(n);
        if (m.max_iterations) {
            m.krylov   = s.Reserve(size_t(n) * 7);
            m.partials = s.Reserve(size_t(groups(n)) * 3);
            m.scale    = s.Reserve(n);
        }
        m.records = s.Reserve(size_t(m.capacity) * RECORD_SIZE);
        m.samples = s.Reserve(size_t(m.nstage) * (m.ncapture + m.supports));
    }
};
} // namespace Resident
