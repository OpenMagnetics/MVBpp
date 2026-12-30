#pragma once
#include <array>
#include <cstddef>
#include <functional>

#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

// Shared, composable mesh-SIZE policy for the AlfFEM magnetics mesher (2D and 3D).
//
// The whole point: a magnetic needs DIFFERENT element sizes in different places --
//   * skin depth delta in the conductors (eddy/proximity), delta = 1/sqrt(pi f mu sigma)
//   * several elements across each air GAP (fringing / reluctance -> inductance)
//   * a size scaled to each COMPONENT's feature dimension (thin core legs, bobbin, air)
//   * curvature on round wires / posts
// gmsh resolves these by taking the MINIMUM of every active size source at each point. The
// historical AlfFEM bug was calling setAsBackgroundMesh TWICE (conductor then coating) so only the
// LAST field survived. This module fixes that structurally: every feature contributes a sub-field,
// they are composed into ONE `Min` field, registered exactly once, and all competing size sources
// (MeshSizeFromPoints / ExtendFromBoundary) are disabled. Works identically in 2D and 3D.
//
// No silent fallbacks: skin_depth() and the builder throw on missing/invalid inputs rather than
// substitute a default (per project rule). The .cpp wraps the gmsh field API; this header is
// gmsh-free so typed consumers stay light.

namespace mvb::mesh {

// Tunable sizing policy. Every field has a documented default; none is silently substituted.
struct SizingPolicy {
    double N_skin   = 2.5;   // target elements per skin depth near a conductor surface
    double N_gap    = 6.0;   // target elements across each air gap (validated value)
    int    N_curv   = 16;    // elements per 2*pi on round wires/posts (2D only; 3D uses hausd)
    double dist_band = 4.0;  // refinement extends to dist_band * size_min away from the feature
    double grade    = 1.3;   // max neighbour element-size ratio (informational / MMG -hgrad)
    // 3D conductor band: the size grows away from the copper at (cond_grade_3d - 1) per unit distance, up to the
    // air ceiling. Chosen by Alf (2026-11-02) from measurements on 07_cmc / 04_forward / 02_flyback (fast fidelity,
    // core fix in): an abrupt band (old) gave 31.8k / 398 / 397 tets below gamma 0.01 at 2.42M / 2.78M / 3.47M tets;
    // 3.0 gave 14 / 137 / 9 at 3.01M / 3.13M / 3.81M with mesh generation 3x faster; 2.0 gave 0 / 219 / 0 at
    // 3.64M / 3.58M / 4.17M; 1.3 (grade above) gave 4 at 5.38M on 07, over the corpus size limit.
    double cond_grade_3d = 3.0;
};

// THE WIRE-SCALE RULE: a conductor's surface is meshed at 1.2 x its own emitted surface radius [m] (half the thin side
// of a rectangular wire). Throws std::invalid_argument on a non-positive radius (no fallback).
double wire_scale_target(double surface_radius);
// THE FOIL RULE: a foil's surface is meshed at twice its emitted thickness [m]. A foil has no radius to resolve, and
// the wire-scale rule on half its thickness asks for elements its width cannot afford. Chosen by Alf (2026-11-21) from
// two_switch_forward (0.2 mm foil, 11 GB): 0.6 x and 1 x thickness ran out of memory; 2 x meshed with 150 tets below
// gamma 0.01; 4 x meshed with 2,024; at 8 x the foil's facets intersected. Throws on a non-positive thickness.
double foil_scale_target(double thickness);

// EVERY WINDING IS SIZED FROM ITS OWN WIRE. The automatic conductor target of each conductor region, keyed
// "winding_<name>": the target of the winding the region belongs to, from `wire_target_by_winding` (winding name ->
// wire_scale_target or foil_scale_target of its own wire). Region names are the 3D mesher's: "winding_<name>" (one
// continuous conductor), "turn_<name>_<index>" (per-turn solids) and the lumped "winding", which belongs to no single
// winding and gets no entry. A conductor region whose winding is not in the map throws std::runtime_error: it has no
// wire to be sized from.
std::map<std::string, double> automatic_conductor_targets(const std::vector<std::string>& conductor_regions,
                                                          const std::map<std::string, double>& wire_target_by_winding);
// THE CHORD BOUND [m]. A facet of size h on a surface whose radius of curvature is `radius` sags h^2 / (8 radius) off
// it; held to 0.32 of the gap the surface faces, h = 0.8 sqrt(4 radius gap). The radius is the wire's own for a round
// wire, and for any other conductor the radius of curvature of the face itself (a foil's wrap radius, a corner fillet).
// A flat face has no radius and no bound. Throws on a non-positive radius or a negative gap.
double chord_bound(double radius, double gap);
// The widest gap [m] in which a surface of that radius can need elements finer than `target`: where the chord bound
// reaches the target, (target / 0.8)^2 / (4 radius) -- and never more than radius / 0.32, because a surface of radius
// rho cannot sag more than rho whatever the facet, so a gap wider than that keeps its share untouched.
double widest_binding_gap(double radius, double target);
// Whether a surface of that radius and a surface it sees along its normal FACE each other closely enough for a
// target-size facet to reach across. `cos_normals` is the cosine between their outward normals (-1: parallel walls of
// a gap). Along a facet of size t the surface falls away by t^2 / (2 radius) while a wall inclined by alpha opens by
// t alpha, so the facet can only cross when alpha < t / (2 radius); beyond a right angle nothing faces anything.
// This is what tells a gap between two turns from the re-entrant corner where two faces of one body meet.
bool surfaces_face(double cos_normals, double radius, double target);

// The winding a conductor region belongs to ("winding_<name>" -> name, "turn_<name>_<index>" -> name), or none.
std::optional<std::string> winding_of_conductor_region(const std::string& region);

// A corridor's chord bound binds the COARSER of the two surfaces it lies between: it needs local refinement when it is
// under the larger of their two targets [m].
bool corridor_binds(double bound, double target_a, double target_b);

// How one point of a conductor's centreline sees one segment of another centreline that comes near it.
struct NeighbourApproach {
    std::size_t segment;   // the neighbour's segment; those of one conductor are numbered along it
    int conductor;
    bool touching;         // the surfaces touch or overlap: no corridor, but the segment still joins the ones beside it
    double size;           // the element size the gap asks for (unused where touching)
    bool crosses;          // the segment runs across the point's own direction rather than along it (closer to 90 degrees than to 0)
};
// The corridors about that point: the tightest approach of all, and that of every OTHER stretch of a neighbour (consecutive
// segments of it) that crosses. A turn lies against the turn beside it AND rides over a return, and there the ridges of the two
// surfaces meet in a point: unless both are cut short about it, the tet between their two edges has no height (ABT #4253). Ridges
// that run along each other do not, so a second turn alongside is no corridor of this point: on flyback_transformer_complete those
// would double the points (10018 to 19814), the crossings add 6 %. Returns indices into `approaches`, by segment.
std::vector<std::size_t> corridors_about(const std::vector<NeighbourApproach>& approaches);

// Skin depth [m]: delta = 1 / sqrt(pi * f * mu0 * mur * sigma). Copper ~ 66.1/sqrt(f[Hz]) mm.
// Throws std::invalid_argument on non-positive f / sigma (no fallback).
double skin_depth(double f_hz, double sigma, double mur = 1.0);

// Accumulates feature-driven sub-fields, then composes ONE Min background field.
// dim = 2 or 3. air_target is the coarse far-field ceiling [m].
class SizeFieldBuilder {
public:
    SizeFieldBuilder(int dim, double air_target, const SizingPolicy& policy = {});

    // Graded refinement toward CAD entities: size ramps from size_min at the entity to air_target
    // at dist_max away (StopAtDistMax so the far field defers to the ceiling). For dim==2 pass
    // CURVE tags; for dim==3 pass SURFACE tags. dist_min/dist_max default to size_min and
    // dist_band*size_min when <=0. Skipped (no field) if entities is empty.
    void add_distance_refinement(const std::vector<double>& entities, double size_min,
                                 double dist_min = 0.0, double dist_max = 0.0, int sampling = 100);

    // A size of its OWN for CAD CURVES of a 3D model: the mesh edges ON those curves are at most `size` long, and
    // nothing else is sized by it (gmsh asks a Constant field which entity it is meshing, so the surfaces and volumes
    // around the curves keep the other fields, and the field costs a set lookup per evaluation, not a distance query).
    // Skipped (no field) if curves is empty.
    void add_curve_size(const std::vector<double>& curves, double size);

    // Graded refinement toward POINTS (0-dim CAD entities): a small halo around a singular corner,
    // size_min at the point ramping to air_target at dist_max. Use this, not a band along a whole
    // curve, when only the corner is singular (a gap mouth). Skipped (no field) if points is empty.
    void add_point_refinement(const std::vector<double>& points, double size_min,
                              double dist_min, double dist_max);

    // A size of its OWN for a region (2D: surface tags, 3D: volume tags): size_in inside and on its
    // boundary, the air ceiling elsewhere. For a material whose loss integrand needs a resolution of its
    // own (the ferrite's B^beta), not a halo around a feature. Skipped (no field) if regions is empty.
    void add_region_size(const std::vector<double>& regions, double size_in);

    // Axis-aligned box refined to size_in inside, air_target outside, with a graded `thickness`
    // transition band. Use for planar/E-core gaps and winding-window regions.
    void add_box(double size_in, double x0, double y0, double z0,
                 double x1, double y1, double z1, double thickness);

    // Cylinder (round centre-post gap): size_in inside a cylinder of given radius about an axis.
    void add_cylinder(double size_in, double radius, double thickness,
                      double cx, double cy, double cz, double ax, double ay, double az);

    // LOCAL CHORD-BOUND REFINEMENT (2026-09-20). A magnetic's mesh is bounded by the narrow air
    // CORRIDORS between nearly-touching conductor surfaces -- and only THERE. A winding revolved
    // about an axis turns each corridor of the 2D layout cross-section into a CIRCLE about that
    // axis, so the region that needs the fine size is a thin torus, not the whole winding window.
    // One RingBand is one such torus: `size_in` out to `tube` from the circle, then graded over
    // `thickness` to the air ceiling. All bands are composed into ONE MathEval field (gmsh
    // serialises MathEval evaluation, so one field with a nested min() is far cheaper than N).
    // Bands whose size_in is at or above the air ceiling are skipped -- they refine nothing.
    struct RingBand {
        double size_in;    // element size demanded inside the band [m]
        double radius;     // the circle's distance from the revolution axis [m]
        double axis_pos;   // the circle's position ALONG the revolution axis [m]
        double tube;       // fine out to this distance from the circle [m]
        double thickness;  // graded transition from `tube` out to the air ceiling [m]
    };
    // axis: 'X', 'Y' or 'Z' -- the axis the winding is revolved about ('Y' for MVB++ E/ETD/PQ).
    // Throws on a non-positive size/tube/thickness/radius (no silent skip of a real constraint).
    void add_ring_bands(char axis, const std::vector<RingBand>& bands);

    // Constant ceiling size everywhere (always include one so unconstrained air is sane).
    void add_ceiling(double size);

    bool empty() const { return fields_.empty(); }

    // Register a single Min over all sub-fields as the background mesh, disable competing size
    // sources, and set Mesh.MeshSizeMin/Max. min_floor<=0 => derived from the finest sub-field.
    // Returns the Min field tag. Throws if no sub-fields were added.
    int finalize(double min_floor = 0.0);

private:
    int dim_;
    double air_target_;
    SizingPolicy policy_;
    std::vector<int> fields_;
    double finest_ = 1e30;   // smallest size_in seen, for the derived MeshSizeMin floor
};

// WHAT THE WIRE NEEDS, WITHOUT PART NAMES (2026-09-03). A STEP that has been through OCC's
// fragment carries no names, so a mesher working from geometry alone cannot ask "which solid is
// copper". It does not have to: a conductor piece is the only thing in a magnetic whose smallest
// extent is a fraction of a millimetre while the part spans tens. Refining around those solids is
// what turns an unmeshable exact-surface assembly into a meshed one -- measured on
// 01_simple_inductor_etd34_n87 at segments=0: a uniform 1.6 mm ceiling meshed 5 of 30 volumes and
// left 571 mm3 of copper out ("invalid boundary mesh, overlapping facets"), while refining the
// thin solids to 3 elements across meshed 38 of 38 with no unmeshed volume and no gmsh error.
// Reads the CURRENT gmsh model, so call it after the geometry is built and fragmented.
struct ThinSolidRefinement {
    std::size_t solids = 0;    // solids judged thin (conductor pieces)
    std::size_t faces = 0;     // faces handed to the distance field
    double thinnest = 0.0;     // smallest bounding-box extent found [m]
    double size_min = 0.0;     // element size applied at those faces [m]
};
// thin_cut [m]: a solid counts as thin when its smallest bounding-box extent is at or under this.
// A solid must ALSO be elongated -- longest extent at least `min_aspect` times the shortest -- or
// the test degenerates on parts that have no thin features at all: there thin_cut, derived from
// the smallest solid present, admits the core itself (measured on 03_buck, whose four chunky
// solids were all "thin" and got the core refined for nothing). Wire is long and thin; a core
// half or a bobbin is not.
// elements_across: how many elements to put across the thinnest solid (>= 1).
ThinSolidRefinement add_thin_solid_refinement(SizeFieldBuilder& builder, double thin_cut,
                                              int elements_across, double min_aspect = 3.0);

// 3D meshing-algorithm fallback chain (Mesh.Algorithm3D ids), most-robust first.
// 1 = Delaunay (robust boundary recovery, honours size fields + embedded entities),
// 10 = HXT (fast/parallel for large clean models). NEVER 7 (MMG3D) for first-pass generation --
// MMG3D ignores general size fields and is an adaptive backend, not a robust generator.
std::vector<int> algorithm_chain_3d();

// 2D chain (Mesh.Algorithm ids): 6 = Frontal-Delaunay (best quality), 5 = Delaunay (fallback).
// 7 = BAMG only when an anisotropic / boundary-layer metric is requested.
std::vector<int> algorithm_chain_2d(bool boundary_layer = false);

// The surface algorithm (Mesh.Algorithm id) of the outer air-box faces: 5, Delaunay. gmsh's default, 6
// (Frontal-Delaunay), leaves a fine zone of the size field unmeshed when the zone lies strictly inside a face whose
// boundary is coarse -- which is what a box face is wherever the box comes close to the component (ABT #2475).
int outer_face_algorithm_2d();

// The gmsh behaviour that choice rests on, measured: a 45 x 45 mm plane face under a 10 mm ceiling, with a zone of
// the size field at 0.67 mm strictly inside it (within 5.35 mm of a 16 mm line 3.64 mm under the face's centre --
// isolated_buck's top box face over its secondary), meshed by `algorithm2d`. Returns the number of mesh nodes of the
// face inside that zone (|x| < 4 mm, |y| < 8 mm): about 300 when the zone is meshed at its size, a handful when the
// mesher never saw it. Opens and closes its own gmsh session; throws when one is already open.
std::size_t nodes_in_enclosed_fine_zone(int algorithm2d);

// The surface algorithm of the faces of a faceted (round) wire: 5, Delaunay (ABT #2274). On a faceted wire meshed
// coarser than its facets are wide, Frontal-Delaunay lays the facets' own nodes where the wedge under a ridge edge
// comes out flat -- worst on the outside of a bend, where the ridge's chord sags into the little the facet dips.
// Rectangular wires and foils have no facets and keep gmsh's own algorithm (Mesh3d.cpp has the measurements).
int faceted_wire_face_algorithm_2d();

// The gmsh behaviour that choice rests on, measured on a bend alone: a 12-gon wire of radius 0.3767 mm, a vertex on
// the bend's outer equator (radius 1.835 mm), a quarter bend between two 6 mm straights, meshed at 0.48 mm with every
// face by `algorithm2d`. Returns the number of tetrahedra below gamma 0.1. Opens and closes its own gmsh session;
// throws when one is already open.
std::size_t flat_tets_in_faceted_bend(int algorithm2d);

// ---- RIDGE SAG BOUND (ABT #2572) -------------------------------------------------------------------------------
// A RIDGE of a faceted round wire is the CAD curve between two facets. In a bend it is an arc, and a mesh edge of
// length L on an arc of radius R is a chord that sags L^2 / (8 R) towards the bend's centre. The nodes on the two
// ridges beside it lie two facet DIPS under it (dip = r sin^2(pi / N) for an N-gon of radius r). On the CONVEX side of
// the bend the sag is towards the copper: the wedge the tetrahedraliser builds under a ridge edge (the edge and the
// nodes beside it) is dip - sag cos(phi) thick, phi the ridge's angle from the outside of the bend, and it is FLAT
// where the two are equal. 05_pfc (0.8 mm wire as a 12-gon, dip 26.8 um; outer ridge radius 0.822 mm; conductor
// size 0.48 mm, so 426 um edges, sag 27.6 um): four boundary nodes within 0.8 um of one plane, gamma 2e-8 before the
// optimiser, 76 such quads on that mesh.
// The bound holds sag cos(phi) to `share` of the dip: L <= sqrt(8 share R dip / cos(phi)), a size of their own for
// the ridge arcs that need it (SizeFieldBuilder::add_curve_size: the facets and the volume keep theirs).

// The share the mesher uses when its recipe states none (conductor.ridge_sag_share): half the dip. A quarter was
// no better on 05_pfc and 12_boost and slower (2026-11-30).
double ridge_sag_share_default();

struct RidgeSagBound {
    std::size_t ridgeArcs = 0;      // curved curves between two faceted faces
    std::size_t bounded = 0;        // of them, those given a size of their own
    std::size_t sizeClasses = 0;    // the fields that took (sizes within 10 % share one)
    struct Arc { double size, radius, dip, cosPhi, length; std::array<double, 3> at; };   // metres
    std::optional<Arc> tightest;    // the smallest size given, when any was
};

// Reads the CURRENT gmsh model (a 3D model, built and synchronised). `facetedFaces`: the faces of the faceted round
// wires. `conductorSize`: the size those wires are meshed at anyway. An arc gets a size only when its bound is below
// both that size and its own length (an arc no longer than its bound is one edge inside it already). The sizes go
// to `sizer`; a caller that hands Mesh.MeshSizeMin a floor of its own must lower it to tightest->size, or gmsh
// clamps the bound away. Throws on a share outside [0, 1) or a non-positive size; share 0 bounds nothing.
RidgeSagBound bound_ridge_sag(SizeFieldBuilder& sizer, const std::vector<int>& facetedFaces, double share, double conductorSize);

// The behaviour the bound rests on, measured on a bend alone: 05_pfc's wire (a 12-gon of radius 0.4 mm, a vertex on
// the bend's outer equator, ridge radius 0.822 mm there), a quarter bend between two 3 mm straights, meshed at
// 0.48 mm with the faceted-wire surface algorithm and bound_ridge_sag at `share`, not optimised. Returns the worst
// tetrahedron's gamma. Opens and closes its own gmsh session; throws when one is already open.
double worst_tet_in_tight_faceted_bend(double share);
// For the tests: the bound asked of half a cone, every face given as faceted. The cone's curved face ends, at the apex,
// in a degenerate edge (a facet narrowed to a point); the base arc is the one curved ridge, and nothing lies across it.
RidgeSagBound ridge_sag_bound_on_half_cone(double share);

// A SHORT STRAIGHT CURVE TAKES NO MIDDLE NODE (ABT #2572). gmsh gives a curve at least Mesh.MinimumCurveNodes (3) nodes
// unless it holds it as a 3D Line (OCCEdge::minimumMeshSegments), however short the curve is. The sides of a faceted
// wire's polygon sections and the ridges of its straight runs come out of the sweeps and the booleans as straight
// SPLINES: two_switch_forward has 31,884 of them among 65,824 curves, 25,352 shorter than 128 um, each with a node
// forced on its middle. Where a 79 um side of a lead riser ends in a 30 degree tip against its stub, the
// tetrahedraliser used the whole side AND its two halves: three tets of volume 0 (gamma 0, 2026-12-01).
// A straight spline shorter than the finest size of the mesh (Mesh.MeshSizeMin x Mesh.MeshSizeFactor: gmsh clamps every
// size up to it) is held to its two ends (transfinite, 2 nodes). That is exactly the count gmsh gives a Line there: its
// count is int(a + 1.99), a the curve's length measured in local sizes, and a < 1 when the curve is shorter than every
// size. It costs no meshing. Left alone: a straight spline at least that long (where the mesh is coarser than the curve
// it keeps gmsh's middle node; telling which needs the size field, and meshing the curves twice to ask it cost 12 %
// of 01_simple's generation), and every curved curve (its chord is not the curve, the middle node keeps it off its
// neighbours).
// THE SIDES OF ONE SMALL FACE ARE TREATED ALIKE: a straight side of a face that also has a curved side shorter than
// twice the finest size keeps its middle node. Such a curved side has exactly one middle node (gmsh's count), and the
// two ends of a bare straight side with the lone middle nodes of the curved sides that leave them are four nodes on
// one circle with nothing inside it: the tetrahedraliser lays a tet of no height across them (the first form of the
// rule: 06_llc's worst tet 3.0e-4 -> 3.7e-5, 14_dab's 4.1e-3 -> 1.6e-5). Beside a long curved side the straight side
// is held: the bend strips of a wire round a rectangular column are where the rule pays.
// A FACE IS NOT LEFT WITH ONLY ITS CORNERS: where every side of a face of four or more sides would be held, its
// longest side keeps its middle node. Four corners of a flat facet lie on one circle with nothing inside it, and the
// tetrahedraliser then lays a tet of no height across them (the first form of the rule did this on the 15 to 30 um
// corner-only rectangle is the same four-nodes-on-a-circle case with no curved side in it).
// Reads and constrains the CURRENT gmsh model, after its sizes are final (Mesh.MeshSizeMin set) and before the mesh is
// generated; the constraints survive gmsh::model::mesh::clear(), and a later call first removes them from every
// straight spline, so a retry at another size starts clean. Not for a model that carries transfinite curves of its own
// (mapped copper).
struct StraightCurves {
    std::size_t curves = 0;            // all the model's curves
    std::size_t straightSplines = 0;   // straight, and not held by gmsh as a Line
    std::size_t heldToEnds = 0;        // of them, those shorter than the finest size and held to their two ends
    std::size_t keptBesideACurvedSide = 0;    // shorter too, but left their middle node beside a short curved side: see below
    std::size_t keptForACornerOnlyFace = 0;   // the same, for the second reason below
    double finestSize = 0.0;           // Mesh.MeshSizeMin x Mesh.MeshSizeFactor when called, metres
    double seconds = 0.0;              // wall time of the call
};
StraightCurves hold_short_straight_curves_to_their_ends();
// For the tests: a triangle of 1 mm sides in the plane, two sides straight splines and the third a curved spline or
// a straight one, meshed (2D) at `size` everywhere, with the call above or without it. Returns the nodes of the mesh.
// Opens and closes its own gmsh session; throws when one is already open.
struct SplineTriangle { std::size_t nodes = 0; StraightCurves curves; };
SplineTriangle mesh_spline_triangle(double size, bool holdShortStraightCurves, bool curvedSide);
// For the tests: a strip in the plane, meshed (2D) at `size` everywhere after the call above: 1 mm x 0.2 mm with four
// straight splines for sides, or (arcSides) a quarter of a ring 0.2 mm wide, two arcs of 3.1 and 3.5 mm between two
// straight splines of 0.2 mm. Returns the nodes of the mesh. Opens and closes its own gmsh session.
struct SplineStrip { std::size_t nodes = 0; StraightCurves curves; };
SplineStrip mesh_spline_strip(double size, bool arcSides);

// Generate a `dim`-D mesh trying each algorithm in `chain` until one yields a non-empty mesh.
// Sets Mesh.Algorithm (2D) / Mesh.Algorithm3D (3D) per attempt, catches gmsh failures, escalates
// Mesh.ToleranceInitialDelaunay on retry. Returns the algorithm id that succeeded. Throws
// std::runtime_error with the collected failures if every algorithm fails (no silent bad mesh).
int generate_robust(int dim, const std::vector<int>& chain);

// VALIDATION GATE: throw std::runtime_error if any physical group of dimension `topdim` (the
// material regions: faces in 2D, volumes in 3D) has zero mesh elements. A region tagged in the CAD
// but swallowed by the boolean fragment / mis-classified would otherwise produce a SILENTLY wrong
// solve (e.g. a turn with no copper). Fails loud instead. Boundary groups (lower dim) are ignored.
void validate_regions_nonempty(int topdim);

// Run gmsh mesh optimisation (Mesh.Optimize, + Netgen for 3D) to repair slivers before writing.
// Best-effort: logs but does not throw (the region gate is the hard check). In 3D the flat tets it leaves are then refilled
// (FlatTets.h); that step throws if it cannot put its mesh back.
void optimize_mesh(int topdim);

// THE QUALITY FLOOR (mesher.quality_floor, ABT #2475). Throws when the mesh holds a tetrahedron whose gamma (3 x
// inscribed / circumscribed radius, 1 = regular) is below the floor, naming how many, the worst and where it is.
// A flat tet makes the solver's element matrices singular to rounding; the floor is where a mesh stops being one to
// solve on. 0 accepts every mesh. Reads the floor from the recipe's environment (default 1e-6).
//
// TOUCHING-TURN CUSPS (ABT #2738, Alf 2026-12-10). MKF places the coated round turns of a layer one coated diameter
// apart, so drawn at that diameter two neighbours touch along a line, and the air between them narrows to a wedge of
// zero angle there: no tetrahedron touching that line can be well shaped, however fine the mesh. Such a tet is not
// refused when it is in 'air' and lies in the cusp of a touching pair: the sum of its centroid's distances to the two
// turn surfaces is at most 0.12 of the smaller radius (where the wedge is narrower than about 40 degrees). E 42/21/20
// with its bobbin had 78 of them; AlfFEM 3D thermal solved that mesh with an exact energy balance, and its turn
// temperatures were within 0.7 C of a mesh whose cusps had been filled. Every other tet below the floor is still
// refused. `touchingContacts` is asked for the pairs only when some tet is below the floor.
struct TouchingTurnContact {
    std::string nameA, nameB;
    double radiusA = 0.0, radiusB = 0.0;                  // the drawn (coated) radii, metres
    std::vector<std::array<double, 3>> centrelineA, centrelineB;   // closed polylines, metres
};
void require_tet_quality(const std::function<std::vector<TouchingTurnContact>()>& touchingContacts = {});
// true when two closed centrelines, drawn with radii rA and rB, touch: their closest approach is rA + rB to 1 %
bool centrelines_touch(const std::vector<std::array<double, 3>>& a, double rA,
                       const std::vector<std::array<double, 3>>& b, double rB);
// true when point p (metres) is in the air cusp of the touching pair: its distances to the two turn surfaces sum to at
// most 0.12 of the smaller radius, neither more than 0.1 of it inside a turn (the meshed surface is facets)
bool in_touching_turn_cusp(const double p[3], const TouchingTurnContact& contact);

}  // namespace mvb::mesh
