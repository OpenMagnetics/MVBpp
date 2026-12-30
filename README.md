# MVB++

3-D magnetics geometry builder. Reads [MAS](https://github.com/OpenMagnetics/MAS)
JSON, produces solid models (STEP / STL) and 2-D projections (SVG) of cores,
bobbins and windings using OpenCASCADE 7.9.3.

C++23 library with Python (pybind11) and WebAssembly (Emscripten) bindings.
Mirrors the Python/CadQuery [MVB](https://github.com/OpenMagnetics/MVB)
library's API and conventions, but is ~10× faster on the hot paths and
deployable to the browser.

---

## Build

CMake fetches every dependency automatically — OpenCASCADE is built from
source on the first configure (~10 min). Subsequent builds are incremental.

```bash
cmake -S . -B build -GNinja -DCMAKE_BUILD_TYPE=Release
ninja -C build mvb++          # static library
ninja -C build mvb_tests      # Catch2 test runner
```

The test binary links OCCT's shared libs; the library path must be visible
at runtime:

```bash
LD_LIBRARY_PATH=build/occt-install/lib ./build/mvb_tests "[step]"
```

### Python bindings

The one Python package of MVB++ is published on PyPI as **OpenMagneticsVirtualBuilder**
(from 1.0.0; earlier versions of that name were the old Python/FreeCAD MVB). Wheels are built
for Linux (x86_64), Windows (AMD64) and macOS (arm64), CPython 3.10–3.14. A release is
published with the Linux and Windows wheels; the macOS wheels follow when their build finishes:

```bash
pip install OpenMagneticsVirtualBuilder
python -c "import mvbpp"
```

From source:

```bash
pip install -e .                     # scikit-build-core + pybind11
pytest bindings/python/tests/ -v
```

Releasing: bump `version` in `pyproject.toml`, then push a tag `vX.Y.Z` with the same version;
`.github/workflows/publish.yml` builds every wheel and the sdist and uploads them to PyPI.
A manual run of the workflow uploads to TestPyPI instead.

### WebAssembly bindings

Requires the [emsdk](https://emscripten.org/docs/getting_started/downloads.html)
to be active in the shell (`source ~/emsdk/emsdk_env.sh`).

```bash
cd bindings/wasm
npm run build
node tests/test_mvbpp.js
```

The build emits `dist/mvbpp.{js,wasm,d.ts}` ready to be loaded by any
JavaScript host.

---

## Architecture

```
                       ┌──────────────────────┐
                       │   MAS JSON (input)   │
                       └──────────┬───────────┘
                                  │
                  ┌───────────────▼────────────────┐
                  │  MKF magnetic_autocomplete     │   (skipped if MAS
                  │  → enriched MAS::Magnetic      │    already has
                  └───────────────┬────────────────┘    geometricalDescription)
                                  │
        ┌─────────────────────────┼─────────────────────────┐
        │                         │                         │
        ▼                         ▼                         ▼
┌──────────────┐         ┌──────────────────┐      ┌────────────────┐
│ shapes/      │         │ BobbinBuilder    │      │ TurnBuilder    │
│ Factory.cpp  │         │ (rect / round,   │      │ (round / rect, │
│ → ShapeE,    │         │  flanges, holes) │      │  concentric /  │
│   ShapeP,    │         └──────┬───────────┘      │  toroidal)     │
│   ShapeEtd,  │                │                  └───────┬────────┘
│   ShapeT,    │                │                          │
│   ShapeU,    │                │     SpacerBuilder        │
│   ShapeEr,   │                │     FR4Builder           │
│   Toroidal…  │                │                          │
└──────┬───────┘                │                          │
       │                        │                          │
       └────────────┬───────────┴──────────────┬───────────┘
                    ▼                          ▼
            ┌───────────────────────────────────────┐
            │      MagneticBuilder::buildAllNamed   │
            │   → std::vector<NamedShape>           │
            │     (named TopoDS_Shape parts)        │
            └───────────────┬───────────────────────┘
                            │
       ┌────────────────────┼─────────────────────────┐
       ▼                    ▼                         ▼
┌──────────────┐   ┌────────────────────┐    ┌──────────────────┐
│  Symmetry    │   │  SectionBuilder    │    │  StepExporter    │
│  analyze /   │   │  cut2DFaces (XY/   │    │  STEP / STL      │
│  apply /     │   │  XZ/YZ, offset)    │    │  (m → mm)        │
│  filter_by_  │   │  → planar Faces    │    └────────┬─────────┘
│  side        │   └────────┬───────────┘             │
└──────┬───────┘            │                         │
       │                    ▼                         │
       │            ┌───────────────────┐             │
       │            │ Section/Projection│             │
       │            │ Drawing → SVG     │             │
       │            └────────┬──────────┘             │
       │                     │                        │
       └─────────────────────┴────────────┬───────────┘
                                          ▼
                       ┌──────────────────────────────────┐
                       │  Bindings: C++ / Python / WASM   │
                       │  (DrawConfig + draw* dispatch)   │
                       └──────────────────────────────────┘
```

Data flows top-to-bottom: MAS JSON in, enriched by MKF, decomposed into
named OCCT shapes by `MagneticBuilder`, then post-processed (symmetry,
2-D sectioning) and exported. All three binding surfaces (`mvb::`,
`mvbpp` Python module, `mvbpp` WASM module) consume the same
`DrawConfig` and return the same `NamedShape` set.

---

## C++ API

Everything lives in namespace `mvb`. The entry point is `MagneticBuilder`.

```cpp
#include "mvb/MagneticBuilder.h"
#include "mvb/Utils.h"

mvb::MagneticBuilder builder;

// Load and enrich a MAS JSON. The enrichment runs MKF's
// magnetic_autocomplete, which fills in derived geometric data
// (gap descriptions, processed bobbin, turn coordinates).
auto enriched = mvb::magnetic_autocomplete_safe(json_blob);

// 1) Write a STEP file (returns the output path).
mvb::DrawConfig cfg;
cfg.format                = "step";
cfg.includeBobbin         = true;
cfg.scale                 = 1.0;          // the exporters write millimetres; this multiplies on top
cfg.symmetryPlanes        = 0;            // 1 = half, 2 = quarter
cfg.wirePolygonSegments   = 0;            // exact round wire
cfg.corePolygonSegments   = 16;
cfg.useRealWindingGeometry = true;        // one continuous conductor per (winding, parallel)
auto path = builder.drawMagnetic(enriched, "/tmp/out", cfg);

// 2) Build named TopoDS_Shape pieces (no I/O) for downstream use.
auto core   = builder.buildCoreNamed  (enriched.get_core());
auto bobbin = builder.buildBobbinNamed(enriched.get_coil(),
                                       enriched.get_core());
auto turns  = builder.buildTurnsNamed (enriched.get_coil(),
                                       enriched.get_core());
auto all    = builder.buildAllNamed   (enriched);
```

### `DrawConfig` fields

| Field                    | Default  | Meaning                                                                    |
|--------------------------|----------|----------------------------------------------------------------------------|
| `format`                 | `"step"` | `"step"` or `"stl"`                                                        |
| `includeBobbin`          | `true`   | Skip bobbin geometry when `false`                                          |
| `scale`                  | `1.0`    | Extra multiplier. The exporters already write millimetres: keep `1.0`      |
| `symmetryPlanes`         | `0`      | `0` full, `1` half (1 plane), `2` quarter (2 planes)                       |
| `wirePolygonSegments`    | `0`      | `0` = exact round wire, `>0` = faceted wire                                |
| `corePolygonSegments`    | `16`     | Facet count for round cores and bobbins, `0` = exact                       |
| `paintCoating`           | `false`  | `false` draws the copper, `true` the wire with its insulation              |
| `useRealWindingGeometry` | `false`  | Real winding: one continuous conductor per (winding, parallel), with leads |
| `femReady`               | `false`  | Real winding only: the slow one-piece geometry a mesher needs              |
| `minBendRadius`          | `0.0`    | Smallest radius of any drawn corner, metres; `0` = each corner's own       |
| `weld`                   | unset    | Real winding only: `WeldMode::Off`, `Auto` or `All` (see the CLI's `--weld`) |
| `roundedLeadCorners`     | unset    | Real winding only: `true` round lead corners (default), `false` sharp      |

### Symmetry

`mvb::analyze_symmetry(shapes)` reports which of the XY/YZ/XZ planes the
assembly is mirror-symmetric across (volume-based, AABB-prefiltered).
`mvb::cut_to_region(shapes, cuts, bbox)` returns the assembly trimmed to the
selected half-spaces. `apply_symmetry(shapes, N)` is the shortcut used by
`buildAllNamed` when `symmetryPlanes > 0`.

```cpp
auto sym  = mvb::analyze_symmetry(all);                       // {planes, candidates}
auto half = mvb::apply_symmetry(all, /*nPlanes=*/1);          // = cut to half along sym.valid_planes[0]
```

---

## Python API

```python
import mvbpp
mas = open("examples/01_simple_inductor_etd34_n87.json").read()

# Write a STEP file (millimetres).
mvbpp.drawMagnetic(mas, "/tmp/out.step")

# Return bytes (omit outputPath).
step_bytes = mvbpp.drawMagnetic(mas, format="step")

# Real winding: one continuous conductor per (winding, parallel), with its terminal leads.
mvbpp.drawMagnetic(mas, "/tmp/real.step", useRealWindingGeometry=True)

# The same, as the geometry a mesher needs (slow).
mvbpp.drawMagnetic(mas, "/tmp/fem.step", useRealWindingGeometry=True, femReady=True)

# A design that is refused: draw it anyway, to look at what does not fit.
mvbpp.drawMagnetic(mas, "/tmp/debug.step", useRealWindingGeometry=True, skipCollisionCheck=True)

# Render a 2-D section as SVG.
svg = mvbpp.drawView(mas, dimensions=True, plane="XZ", offset=0.0, widthPx=800)
```

Inputs are MAS 1.0 JSON strings. Every `draw*` function returns bytes when
`outputPath` is omitted, or writes the file and returns its path.

### Functions

| Function                     | Input JSON                                   | Extra arguments                                                          |
|------------------------------|----------------------------------------------|--------------------------------------------------------------------------|
| `drawMagnetic`               | `Magnetic` (full assembly)                   | `paintCoating`, `useRealWindingGeometry`, `femReady`, `skipCollisionCheck` |
| `drawCore`                   | `MagneticCore` with `geometricalDescription` |                                                                          |
| `drawCorePiece`              | `CoreShape`                                  |                                                                          |
| `drawSpacer`                 | `MagneticCore` with an additive (spacer) gap |                                                                          |
| `drawShunt`                  | `Magnetic` with `shunts`                     |                                                                          |
| `drawBobbin`                 | `Bobbin` with `processedDescription`         |                                                                          |
| `drawTurns`                  | array of `Turn`                              | `paintCoating`                                                           |
| `drawWinding`                | `Coil`, then `windingName`                   | `paintCoating`                                                           |
| `drawView`                   | `Magnetic` or `MagneticCore`                 | `dimensions`, `widthPx` (returns SVG text)                               |
| `measureTerminalLeadLengths` | `Magnetic`                                   | `polygonSegments`, `paintCoating`, `femReady`                            |

### Arguments shared by every `draw*` function

All are keyword-only, after `outputPath`.

| Argument          | Default     | Meaning                                                                                           |
|-------------------|-------------|---------------------------------------------------------------------------------------------------|
| `mode`            | `"3D"`      | `"3D"` solids, or `"2D"`: cut at `plane` shifted by `offset` and export planar faces (STEP only)   |
| `plane`           | `"XY"`      | `"XY"`, `"XZ"` or `"YZ"`: the cutting plane of `mode="2D"`                                         |
| `offset`          | `0.0`       | Shift of that plane, metres                                                                       |
| `format`          | `"step"`    | `"step"` or `"stl"`                                                                               |
| `scale`           | `1.0`       | Extra multiplier. The file is already in millimetres: keep `1.0`                                  |
| `polygonSegments` | `16`        | Facet count of round cores, bobbins and (unless real winding) wires; `0` = exact surfaces         |
| `symmetry`        | `"none"`    | `"none"`/`"0"` full, `"half"`/`"1"` one symmetry plane, `"quarter"`/`"2"` two. Unknown values raise |
| `side`            | `"+X+Y+Z"`  | Keeps the shapes whose centroid lies in these half-spaces (`"+X"`, `"+X-Y"`, ...). `""`, `"none"` or `"auto"` keeps everything |

`side` defaults to the positive octant, which is what a symmetric FEM model
wants. **To export the whole part, pass `side="none"`.**

### Arguments of `drawMagnetic`

| Argument                 | Default | Meaning |
|--------------------------|---------|---------|
| `paintCoating`           | `False` | `False` draws each turn at its copper (conducting) size, which is what a winding-loss mesh needs; litz becomes its bare bundle as one solid. `True` draws the wire with its insulation, for viewing. (`drawTurns` and `drawWinding` default to `True` and raise for `False`: a bare turn carries no copper data.) |
| `useRealWindingGeometry` | `False` | `False` draws each turn as its own closed loop. `True` winds the coil again through MKF and draws ONE continuous conductor per (winding, parallel), named `"<winding> parallel <k>"`, with layer links, returns and terminal leads. The wire's cross-section stays exact; `polygonSegments` then facets only core and bobbin. |
| `femReady`               | `False` | With real winding. `False` is the fast drawing (overlapping pieces, for a 3-D viewer). `True` builds one welded body per conductor, the geometry to mesh; much slower. |
| `skipCollisionCheck`     | `False` | With real winding: the **debug drawing**. A winding that is refused is drawn anyway, as planned, with each refusal printed to stderr as a `FINDING` and the pieces of each conductor left unwelded. The result may show copper inside copper: a picture to look at, never a part to build or mesh. A winding that cannot be laid out or drawn at all is shown as MKF's ideal layout (closed turns, no leads). |

### `drawView`

`drawView(json, outputPath=None, *, dimensions=True, plane="XY", offset=0.0, widthPx=800, format="svg")`
returns the SVG as text. With `dimensions=True` it supports `plane` `"XY"` or
`"XZ"` at `offset=0.0`; `dimensions=False` draws a plain outline at any plane
and offset.

### `measureTerminalLeadLengths`

`measureTerminalLeadLengths(json, outputPath=None, *, polygonSegments=16, paintCoating=False, femReady=True)`
returns the copper length of the terminal leads per winding, measured on the
real winding: `{"winding_<name>": {"terminal_lead_length_m", "parallels", "ends": [...]}}`.
With `outputPath` (the STEP's path) it also writes `<stem>.leads.json` next to it.

### Refusals

A design that cannot be drawn as asked raises `RuntimeError` with a message that
names what does not fit. MVB++ never substitutes a default for missing MAS data
and never draws something other than what was asked without saying so. The fixed
reasons behind those refusals are listed under [Refusal reasons](#refusal-reasons);
the command-line tool writes them to a report file as values.

---

## WebAssembly API

The embind surface mirrors the Python API and adds two extras
(`drawSpacer`, `drawBoard`). Each `draw*` returns a `Uint8Array`;
each `*ToPath` variant writes to a virtual-FS path inside the WASM module.

```js
import mvbppFactory from "./dist/mvbpp.js";
const mvbpp = await mvbppFactory();

const stepBytes = mvbpp.drawMagnetic(
    masJson,
    /* mode */         "3D",
    /* plane */        "XY",
    /* offset */       0.0,
    /* format */       "step",
    /* scale */        1.0,
    /* polygonSegments*/ 16,
    /* symmetry */     "none",
    /* side */         "+X+Y+Z"
);
```

The trailing arguments (`mode, plane, offset, format, scale, polygonSegments,
symmetry, side`) are required positional arguments; they map 1-to-1 onto
the Python keyword arguments above (same accepted values). `drawMagnetic`
and `drawTurns` take `paintCoating`, `useRealWindingGeometry` and `femReady`
as optional arguments after them. See `bindings/wasm/mvbpp_wasm.cpp` for the full
signature and `bindings/wasm/tests/test_mvbpp.js` for end-to-end usage.

The test helper `_enrichMagnetic(masJson)` exposes `magnetic_autocomplete`
for callers that want the MKF-enriched MAS JSON without going through a
draw call.

---

## Command-line tool

`mvbpp_step_generator` is built with the library (`ninja -C build mvbpp_step_generator`);
it is not part of the Python package. It writes the STEP and, next to it, MKF's
2-D views of the same magnetic (`<name>.svg`, `<name>.top.svg`).

```bash
# A STEP of the magnetic, turns as closed loops.
./build/mvbpp_step_generator design.json -o out.step

# Real winding, judged by every check, with the result as a JSON report.
./build/mvbpp_step_generator design.json --real --checks all -o out.step --report out.report.json

# A design that is refused: the debug drawing, conductors left as unwelded pieces.
./build/mvbpp_step_generator design.json --real --skip-collision-check --weld off \
    -o debug.step --report debug.report.json
```

The four options used most:

- `--real` turns on real-winding geometry.
- `--skip-collision-check` is the debug mode: the part is drawn even where the enamel gate would refuse it.
- `--weld off` (optional) leaves the conductors as unwelded pieces, which is the easier form to inspect a lead in FreeCAD.
- `--report` writes the findings and any refusal as JSON next to the STEP.

### All options

| Option | Meaning |
|--------|---------|
| `<input.json>` | The MAS file: a `Magnetic`, or a document with a `magnetic` key |
| `-o`, `--output <path>` | Output STEP file. Default: `<input name>_mvbpp.step` in the output directory |
| `-d`, `--output-dir <dir>` | Output directory when `-o` is not given. Default: the current directory |
| `--no-mkf` | Draw the MAS as it is, without MKF's autocomplete |
| `--real` | Real winding: one continuous conductor per (winding, parallel), with layer links and terminal leads. MKF winds the coil again; nothing is substituted if it cannot |
| `--checks <off\|gate\|all>` | Which judging passes a real-winding build runs. `off` (default): none, as for the web and the Python package. `gate`: the enamel gate, which proves that no two conductors share volume. `all`: also the pin leads, the port planes and the window. Same as `MVB_CHECKS` |
| `--skip-collision-check` | The debug drawing. Conductors are built even where they overlap; every refusal is printed to stderr as a `FINDING` and listed in the report, and the copper is left as drawn. A winding that cannot be laid out or drawn at all is shown as MKF's ideal layout (closed turns, no leads), with a finding. A picture, never a part. Same as `MVB_SKIP_COLLISION_CHECK=1` |
| `--weld <off\|auto\|all>` | How the pieces of each real-winding conductor are joined. `off`: abutting pieces, unwelded (to inspect). `auto` (default): weld where a junction overlaps, then close the conductor into one body. `all`: weld every junction (slower, for meshing). `MVB_WELD_ALL=1` makes `all` the default |
| `--fem` | The geometry to mesh: one-piece conductors (slow). Default is the fast drawing. With `--real` it also writes `<output>.leads.json`, the terminal-lead copper length per winding |
| `--coated` | Draw the wires with their insulation. Default is the copper; `--copper` is accepted and ignored |
| `--segments <N>` | Facet count of wire and core together; `0` = exact curves. Faceted geometry runs its boolean operations on one thread |
| `--core-segments <N>` | Facet count of the core alone (overrides `--segments` for the core) |
| `--min-bend-radius <m>` | Smallest radius of any drawn corner, metres. Raises a corner's radius, never lowers it. Same as `MVB_MIN_BEND_RADIUS` |
| `--lead-corners <round\|sharp>` | Terminal-lead corners as round bends (default) or sharp mitres. Rectangular and planar wire is always round |
| `--toroid-mounting <vertical\|horizontal>` | How a toroid stands on its base. Default `vertical`; a base record in the MAS overrides it |
| `--litz-deformation` | Let MKF flatten litz turns into ovals where the round bundle does not fit |
| `--report <file.json>` | Write what the run found, as values (below) |
| `-h`, `--help` | Print the options |

The exit code is `0` when the STEP was written and `1` when the design was
refused or the run failed.

### The report file

`--report` writes one JSON object. Every name in it is a fixed value, so a
script decides from the report and never from the words on stderr.

```json
{
  "input": "design.json",
  "drawn": false,
  "realWinding": true,
  "refusal": {"reason": "ConductorCollision", "message": "enamel overlap, CERTIFIED -- ..."},
  "debugFloor": null,
  "enamelGate": "NotRun",
  "enamelGateBuilds": [],
  "findings": [
    {"kind": "SharpCornerBendDoesNotFit", "who": "primary parallel 0", "message": "...", "refusal": null}
  ],
  "findingCounts": {"SharpCornerBendDoesNotFit": 1}
}
```

| Key | Value |
|-----|-------|
| `drawn` | `true` when the STEP was written |
| `realWinding` | `true` when the real winding was drawn; `false` for closed turns, including a debug drawing that fell back to MKF's ideal layout |
| `refusal` | `null`, or `{reason, message}`. `reason` is one of the [refusal reasons](#refusal-reasons), or `null` for a failure that has no typed reason |
| `debugFloor` | `null`, or `{reason, message, stage}` when the debug drawing showed MKF's ideal layout. `stage` is `MkfLayout` (MKF could not lay the winding out) or `Drawing` (MKF laid it out and it could not be drawn) |
| `enamelGate` | The enamel gate's verdict over the whole run: `Certified` (every pair of distinct conductors proven clear), `SampledOnly`, `ReportedAllowed`, `Skipped` (debug drawing), `NotRun` (no check ran, or the build stopped before it). Only `Certified` is a proof |
| `enamelGateBuilds` | The verdict of each judged conductor build, in order |
| `findings` | Each finding, in order: `kind` (a [finding kind](#finding-kinds)), `who` (the conductor it is about), `message`, and `refusal` (the reason the product drawing or the mesh export refuses it with, where there is one) |
| `findingCounts` | How often each kind occurred |

### Refusal reasons

| Reason | Meaning |
|--------|---------|
| `ConductorCollision` | Two conductors, or a conductor and the bobbin, interpenetrate |
| `ConductorInsideCore` | A conductor as drawn shares volume with the core |
| `NoTerminalLeadRoute` | No clear route for a terminal lead |
| `RealWindingOutsideWindow` | MKF's real-winding layout does not fit its winding window |
| `MkfCouldNotWind` | MKF could not lay out the real winding; its account is the message |
| `MkfProducedNoTurns` | MKF wound nothing for a coil that declares turns |
| `MkfAppliedNoConnectionBlocking` | MKF did not reserve room for the connections: the ideal winding does not fit its window |
| `InconsistentMasData` | Turns, columns or windows of the MAS contradict each other |
| `UnsupportedColumnShape` | Real-winding conductors are not modelled around this column shape |
| `SingleBodySweepFailed` | A conductor could not be made into one body |
| `FoilRealWindingUnsupported` | The real winding of a single wide foil sheet is not modelled |
| `FoilLeadOnCopperCoated` | A foil's lead is planned copper on copper, which a coated drawing cannot show |
| `PlanarRealWindingUnsupported` | There is no real-winding model for a PCB (planar) construction |

### Finding kinds

A finding says that something is drawn differently from the plan, and the
drawing was made anyway.

| Kind | Meaning |
|------|---------|
| `SharpCornerBendDoesNotFit` | A corner planned round is drawn sharp: its legs are shorter than the bend needs |
| `SharpCornerBendBelowWireRadius` | Drawn sharp: the planned bend is not above the wire's own radius |
| `SharpCornerNoBendPlanned` | Drawn sharp: no bend radius was planned for it |
| `SharpCornerBendDoesNotClear` | Drawn sharp: the bend fits, but no placement of it clears the other copper |
| `SharpCornerBendNotBuildable` | Drawn sharp: the bend fits on paper and makes no valid solid |
| `LeadStepSlanted` | A short step of a lead is drawn slanted so both of its corners keep their bend |
| `LeadStraightMerged` | A piece too short for its bend is drawn as one straight to its end |
| `LeadShortPieceKept` | A piece too short for its bend stays as planned |
| `LeadJunctionsSimplified` | Slanted steps or merged straights would reach other copper and are not drawn |
| `LeadCornerBendReduced` | A lead's corners take the smallest buildable bend, below the planned one |
| `LeadJunctionDoesNotClear` | A lead junction reaches other copper, round and sharp alike |
| `CornersKeptWithCollision` | No corner drawing clears; the first is kept, with its collision |
| `LeadFanModelClearance` | The lead fan's clearance model reports violations |
| `RealWindingLayoutOutsideWindow` | MKF's real-winding layout leaves its window: drawn to be seen, refused by the mesh export |
| `DebugCollisionDrawn` | Debug drawing: conductors, or a conductor and bobbin, pins or core, interpenetrate |
| `DebugClearanceNotProven` | Debug drawing: a pair could not be proven clear |
| `DebugConductorNotContinuous` | Debug drawing: a conductor's pieces do not meet end to end; the gap is drawn |
| `DebugLevelStepWithoutLane` | Debug drawing: a level step has no lane and is drawn at the crossing |
| `DebugSlotRampMismatch` | Debug drawing: a slot ramp does not land where it was planned |
| `DebugCornerDoesNotAbut` | Debug drawing: a mitred corner whose two sections do not abut is drawn as built |
| `DebugBobbinDrawnUncut` | Debug drawing: the bobbin could not be cut and is drawn whole |
| `DebugIdealLayoutDrawn` | Debug drawing: the real winding could not be laid out or drawn; MKF's ideal layout is shown |

The `Debug*` kinds occur only in the debug drawing; the normal drawing refuses
where they arise.

### Environment variables

The first four act on the library, so they also apply to the Python package;
`MVB_OCC_THREADS` is read by the command-line tool.

| Variable | Effect |
|----------|--------|
| `MVB_CHECKS=off\|gate\|all` | The judging passes of a real-winding build, as `--checks`. Any other value raises |
| `MVB_SKIP_COLLISION_CHECK=1` | The debug drawing, as `--skip-collision-check` |
| `MVB_WELD_ALL=1` | Weld every junction of a real-winding conductor, as `--weld all` |
| `MVB_MIN_BEND_RADIUS=<m>` | Smallest radius of any drawn corner, as `--min-bend-radius` |
| `MVB_OCC_THREADS=<N>` | Command-line tool only: threads OpenCASCADE uses for boolean operations. Memory grows with the thread count |

### Other tools

```bash
# Front + top + XY + XZ SVG projections.
./build/mvbpp_section input.json /tmp/svgs/
```

`mvbpp_generate_bobbins` generates the bobbin library, and `mvbpp_mesh_export`
writes the mesh AlfFEM solves from a recipe (`--recipe`, `--step`, `--format`,
`--unit`, `--parts-only`, `--report`).

---

## Tests

The test binary supports Catch2 tag filters. Common combinations:

```bash
./build/mvb_tests "[step]"               # STEP reference comparisons (~10 s)
./build/mvb_tests "[stl]"                # STL reference comparisons (~10 s)
./build/mvb_tests "[assembly]"           # Full magnetic assemblies (~30 s)
./build/mvb_tests "[shapes]"             # Iterates 882 MAS core shapes
./build/mvb_tests "[symmetry]"           # ~1:35 — boolean cuts on heavy ETD/PQ
./build/mvb_tests "[gapping]"            # ~5 min — additive/subtractive/distributed
./build/mvb_tests "[battery][simple]"    # 25 MAS examples, full pipeline
./build/mvb_tests "[topview]"            # Toroidal 2-D top view
./build/mvb_tests "[json]"               # JSON round-trip
```

Python and WASM tests live under `bindings/{python,wasm}/tests/` and are
invoked via `pytest` and `node` respectively.

### Battery env vars

`tests/test_mas_battery.cpp` honours a few overrides handy for debugging
perf:

| Var                              | Effect                                                |
|----------------------------------|-------------------------------------------------------|
| `MVB_BATTERY_FILTER=<substring>` | Run only fixtures whose filename contains substring   |
| `MVB_BATTERY_DEBUG_PAIRS=1`      | Dump every overlap-checked pair with its volume       |
| `MVB_BATTERY_TURN_CORE_STRIDE=N` | Override turn-vs-core sampling stride (default 16)    |

---

## Conventions and gotchas

* **Internal units are metres; exported files are in millimetres.** `scale` multiplies on top of that: keep `1.0`.
* **Concentric cores** (E, T, U, …) are laid out with the column along Y; the
  generator builds the cross-section in XY, extrudes along Z, then rotates
  −90° around X. **Toroidal** cores stay in their natural XY/Z frame.
* **No silent fallbacks.** Missing MAS data raises an exception rather than
  substituting a default; see the project-wide policy in `AGENTS.md` and
  `CLAUDE.md`.
* OCCT boolean ops must always check `IsDone()` before `Shape()` — null
  shapes propagate silently otherwise. The library does this; callers
  reaching into the OCCT API themselves should too.
* `LD_LIBRARY_PATH=build/occt-install/lib` is required for the test binary
  and any consumer linking the shared OCCT libs.

Developer reference and build-system internals live in
[`AGENTS.md`](AGENTS.md); the current status, open performance items and
design decisions are tracked in [`PLAN.md`](PLAN.md).
