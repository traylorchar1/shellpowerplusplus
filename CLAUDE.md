# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

Shellpower++ is a C99 cross-platform desktop app for designing and simulating solar arrays on solar-car body meshes. C# port of the original [sscp/shellpower](https://github.com/sscp/shellpower), with added auto-layout. Built on raylib 5.5 + raygui (single-header) and libcurl.

## Build & Run

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/shellpower            # macOS/Linux
build\Release\shellpower.exe  # Windows
```

- raylib and curl are fetched via `FetchContent` (tag `5.5` and `curl-8_5_0`) if not found on the system. First build downloads them — expect a slow initial configure.
- Version is derived from `git describe --tags --abbrev=0` and substituted into `src/version.h.in` → `build/generated/version.h`. The auto-updater uses this. Building from a non-tagged commit yields `v0.0.0`.
- `assets/` is copied next to the binary post-build (Inter font is also embedded directly via `src/inter_font.h`).
- No tests, no linter target, no formatter target. `.clang-format` is checked in (LLVM base, 4-space indent, 120-col limit) — run `clang-format -i src/**/*.c src/**/*.h` manually if formatting matters.

## Releases

Tags matching `v*` trigger `.github/workflows/workflow.yml`, which builds Linux x64, macOS arm64, macOS x64 (on `macos-15`), and Windows x64, then attaches binaries plus a `SHA256SUMS.txt` to the release. The in-app updater (`src/updater.c`) polls GitHub releases for the owner/repo parsed from `git remote get-url origin` at build time.

## Architecture

This is a single-binary, single-`AppState` application. All state lives in `AppState` (`src/app.h`), passed by pointer everywhere. There is no separate document/model layer — the struct *is* the document.

```
main.c → AppInit → loop { AppUpdate; AppDraw } → AppClose
                       │           │
                       │           ├── DrawGUI (gui.c)         sidebar tabs
                       │           ├── 3D viewport (raylib)    mesh + cells + wires
                       │           └── status bar
                       │
                       ├── input handling per AppMode
                       ├── auto-layout job (auto_layout.c)
                       └── simulation (simulation/*.c)
```

### Modes (`AppMode` in app.h)

The sidebar swaps panels based on `app->mode`: `Import` → `Cells` → `Wire` → `Sim`. Each panel is a `Draw*Panel` function in `gui.c`. The 3D viewport's input handling in `app.c` also branches on mode (e.g. left-click in `MODE_CELL_PLACEMENT` places a cell; in `MODE_WIRING` it adds the cell to the active string).

### Coordinate system

All sims put the car's nose along world -Z (heading 0 = nose north; `CalculateSunDirection` rotates the sun into that frame). The 3D view draws a NOSE arrow there; `CarLooksSideways` flags a body longer along X than Z, and the Import/Sim tabs warn so the user turns it with Y +/-90. Manual diode placement (Wire tab) is refused unless `DiodeSegmentAllowed` passes (the two clicked cells are in the same string and in one row or column - or next to each other in the string, any direction - within the max length and leads-per-cell limits, and neither cell lead it uses already full (`DiodeLeadCount` vs `diode_opt.max_diodes_per_lead`); a one-cell diode only on a string's end cell); after the first click the allowed second cells are marked gold. A project saved without a mesh sets `layout_needs_mesh`, so the next `LoadVehicleMesh` keeps its cells.

Cells store `local_position`/`local_normal` in **mesh-local** coordinates (pre-transform). World coordinates are derived on the fly via `CellGetWorldPosition` / `CellGetWorldNormal`, so the user can rescale or rotate the imported mesh and existing cells follow correctly. Anywhere you need world positions for raycasting/rendering/simulation, call those helpers — never assume `local_position` is the world position.

Ray casts against the car go through `VehicleRaycast(app, ray)` (app.c), never `GetRayCollisionMesh` directly. It uses a BVH (`src/raycast.c`, `app->vehicle_bvh`) built over **all** the model's meshes in mesh-local coordinates when a mesh loads (`LoadVehicleMeshEx`) and freed on unload/close, so rescaling or rotating the mesh needs no rebuild. Hits match raylib's (same Möller–Trumbore test and tolerance, nearest hit, `distance` = ray parameter); if the build fails it falls back to `GetRayCollisionMesh` on `meshes[0]`. On a 650k-triangle body a ray costs ~3 µs instead of ~6.6 ms.

### Simulation (`src/simulation/`)

The simulation is a real single-diode IV-curve model, not a cosine-only approximation:

1. `IVTrace_CreateCellTrace` builds a per-cell IV curve scaled by `irradiance × cos(angle to sun)` and modulated by ray-cast shading.
2. `StringSim_CalcStringIV` (or `StringSim_CalcStringIVSegments` for bypass diode segments) sums per-cell voltages at each current sample to get the string IV curve, then sweeps for MPP.
3. Bypass diodes operate on **segments** (a contiguous range of cells in a string). Multiple segments per string are allowed and may nest — the smallest segment covering a shaded cell is the one that activates. See `BypassDiode` in `app.h` and `SegmentBypass` in `string_sim.h`.

4. Both sims now solve strings through `SolveStringPhysical` (app.c) → `BypassSim_SolveString` (`simulation/bypass_model.c`): cells get a Bishop reverse-bias branch (`sim_settings.rev_*`), diodes a current/temperature-dependent forward drop and leakage from `DIODE_MODELS[sim_settings.diode_model]`, and a diode conducts only when the voltage of the cells it spans falls below its drop. Per-cell diode flags become 1-cell segments. `StringSim_CalcStringIV*` remain for other callers but use the older Isc rule.

The upstream auto-wire tool (`RunAutoWire`/`RunAutoWireSweep`, `auto_wire.c`) was referenced upstream but never committed; it is not part of this fork. `AutoWireSettings` stays in `AppState` only for compatibility. `WireGridBasis` lives in app.c next to `ApplyGridSnap`; the spec-sheet export is `export_spec.c`.

`RunRouteSimulation` / `RunRouteSpeedSweep` (`src/route_sim.c`) drive the Darwin–Adelaide route: heading = road bearing, sun from the car's actual location at ACST (`route_settings.tz_hours` = 9.5; `sim_settings.tz_hours` <= -50 keeps the old longitude-rounded zone). The built-in scenario lives in `src/wsc_data.c`, generated by `tools/gen_wsc_data.py` from simtool outputs: the GPX track, the minute-by-minute race plan (`use_log`, the default: driving / control stop / charging rows, merged into `step_min` steps, default 10 min; saved in the ROUTEMODE line, the old ROUTESIM step is ignored) and NASA POWER clear-sky DNI/DHI/GHI/air temperature at 28 points (`use_weather`; nearest point, hourly means interpolated). `LoadRouteLogCSV` accepts simtool's speed_vs_time.csv or the older hourly log; `LoadRouteCSV` a lat,lon track. Constant-speed runs use the plan's control-stop km. The MPPT minimum input (`sim_settings.mppt_vin_min`) defaults to 6 V, the TPEE SEC-B175-10A minimum, and is set to 6 V whenever TPEE is selected (and on loading a TPEE project that stored 0). Power per step comes from `SimAllStringsNetPower(app, poa, ambient_c, ...)` (same physical model as the other sims; air temperature from the weather). `SimAllStringsNetPowerEx` also returns each cell's bypassed flag (`BypassDetail.cell_bypassed`); the route sim combines it with the step's shade flags into `RouteSimResults.shade_byp_h` / `shade_nobyp_h` / `shade_nocover_h` / `lit_byp_h` / `lit_nobyp_h` (cell-hours over sunlit steps, wired cells only; shaded = no direct sun on the cell), shown as percentages under SHADE VS BYPASS in the Sim tab.

The Sim tab (`DrawSimulationPanel`) shows only the scenario summary, **Route power**, **Optimise bypass diodes** and results; everything else is behind `sim_show_advanced`.

`RunDiodeOptimizer` dispatches on `diode_opt.method`. Method 0 (default), `RunDiodeOptimizerDP`, the short-diode search: every wired cell inside exactly one diode of at most L cells (`diode_opt.dp_max_cells`, default 5, capped by `HotspotMaxCells` and the reverse rating), i.e. a tiling of each string's series order (strings are independent: one MPPT each). For fixed operating currents I*[t] per step and scenario (`OperatingPoints`: the string's raw MPP on the 80-point grid) the race energy is additive over blocks, sum_t w * I* * E_block(I*), with E_block = `BypassSim_SegmentVoltage` on the block's raw cell voltages at I*; `DpTile` finds the exact best tiling for those currents (each diode pays the keep threshold, so a split must earn it; a cell no allowed diode can cover becomes an uncovered block with a huge penalty and is reported). Then the currents are re-solved and the DP repeats (up to 12 rounds) until the mean energy stops rising. The objective is the mean over the base scenario and `diode_opt.dp_scenarios` (default 3) randomised ones (`RandomiseScenario`: heading +/-2, direct/diffuse light, 1.5 % Isc spread); `diode_opt.mc_runs` further unseen scenarios then measure the layout's gain (held-out test: mean, 10th percentile, worst). Saved in DIODEOPT6 (method dp_max_cells dp_scenarios). Method 1 is the greedy optimiser below. `RunDiodeOptimizer` (`src/diode_optimizer.c`, method 1) caches the route scenario's per-cell irradiance and air temperature once through a `RouteStepSink`, then greedily adds diodes to each wired string as a nested (laminar) set - two diodes are either disjoint or one lies inside the other, as `BypassSim_SolveString` accepts; an inner diode's voltage is part of its outer diode's contents. Each step adds the single diode with the largest race-energy gain anywhere allowed (nested included), evaluated incrementally up the chain of enclosing diodes; budget `diode_opt.max_diodes`, stop below the keep threshold `diode_opt.min_gain_pct` of the no-diode race energy, default 0.1 %, floor 0.5 Wh; `min_gain_wh` is legacy). Order: (1) `PrepScenario` traces the race into a `StepCache` and builds each string's `StrOpt`; (2) hotspot protection, `ProtectString`: per string, a DP over non-overlapping diodes that cover every cell, each of at most `HotspotMaxCells` cells (worst case `HotspotWorstW` = Imp * min((k-1)*Vmp + Vf, Rev Vbr) <= `diode_opt.hotspot_max_w`, default 50 W), maximising stand-alone gain minus the keep threshold per diode; these `Iv.locked` diodes are never removed; (3) `GreedyScenario` adds extras for energy and its clean-up skips locked diodes; (4) Monte Carlo (`diode_opt.mc_runs`, default 10): the layout is re-evaluated in randomised scenarios (`route_settings.heading_offset_deg` +/-2, `dni_scale` 0.90-1.05, `dhi_scale` 0.90-1.30 - run-time fields - and a 1.5 % per-cell Isc spread via `g_isc_scale`); an extra stays only if worth the threshold in >= 90 % of runs; Rev Vbr is never randomised (it is the user's value). The greedy part is a heuristic, not a global optimum. `diode_opt.stability` is legacy. The Sim tab warns while `CountUnprotectedCells` > 0. Shadows: `route_settings.shade_rays` (default 3 = 3x3 rays per cell, saved as ROUTESHADE; the beam is scaled by the lit share) in Route power and the optimiser. Diode length cap from wiring: `DiodeMaxSpanM` = (`diode_opt.wire_max_mv` / Imp) / copper ohm-per-m - leads (default 100 mV -> 0.54 m at 18 AWG), checked in `CellsDiodePair`; off-laminate runs are not part of the cap. DIODEOPT5 = hotspot_max_w wire_max_mv mc_runs. Bypass-loop wiring: `DiodeSegment.r_ohm` (20 C, copper tempco) adds I*R to the diode drop in `BypassSim_SolveString` / `BypassSim_SegmentVoltage` (`Diode_VfLoop`); `DiodeLoopResistance` = copper of `diode_opt.wire_awg` (default 18) over the centre-to-centre distance between the diode's two cells + `wire_extra_m` (0.1 m) + `offlam_m` (1.0 m) when the diode model is not `in_laminate`; saved in DIODEOPT4. A diode may join two cells of the string in the same row or column of the array, or two cells next to each other in the string in any direction, since that diode follows the string's own path (`CellsDiodePair(app, a, b, string_neighbours)` / `CellLineOffsetMm`: in the `WireGridBasis` plane, the second cell's centre within `diode_opt.line_tol_mm`, default 10 mm, of a grid-axis line through the first; centre-to-centre length <= `diode_opt.max_len_m`, default 0 = no limit; both saved in the DIODEOPT3 line), bypassing the cells between them in the string; a one-cell diode is allowed only on a string's end cell. The optimiser places diodes for energy only; cells it finds no gain in stay without a diode (the old cover-every-cell step was removed; `cover_all`, the fourth field of DIODEOPT3, is read and ignored). Diodes per cell lead: a diode over cells p..q (string order) uses the lead before p and the lead after q; at most `diode_opt.max_diodes_per_lead` (default 2, 1-5, Diodes/lead in advanced settings, fifth field of DIODEOPT3) may start at the same cell or end at the same cell (`LeadsFit` in the optimiser, `DiodeLeadCount` for manual placement). `diode_opt.max_leads_per_cell` (default 0 = no limit, third field of DIODEOPT3) caps the diode leads on any one cell - a diode puts one lead on each end cell, both on the cell when it spans one cell; the optimiser checks it in `LeadsFit`, manual placement via `DiodeLeadsOnCell` in `DiodeSegmentAllowed`. `touch_gap_mm` is left over from the old short-edge rule and unused. No diode spans more cells than its reverse rating allows. The clean-up removes diodes whose removal loses less than the keep threshold and fills again. It writes the diodes into the project and re-runs the route sim. A race log CSV (`LoadRouteLogCSV`: race_day, local_hour, status, start_km, end_km[, solar_in_wh]) can drive the route sim instead of a speed.

`RunStaticSimulation` is the instant-time path; `RunTimeSimulationAnimated` integrates over a day using `time_samples × heading_samples` from the auto-layout/sim settings.

### Auto-layout (`auto_layout.c`)

Two layout strategies, selected by `auto_layout.use_grid_layout`:
- **Grid**: project a grid down onto the mesh, place a cell at each grid point that hits a valid surface.
- **Mesh-based**: walk mesh triangles whose normals are within `[min_normal_angle, max_normal_angle]` of vertical *and* whose neighbors are within `surface_threshold`.

Both go through `IsValidSurface` which also checks the optional `min_height`/`max_height` band (used to exclude the canopy). `optimize_occlusion` runs a multi-time-sample raycast occlusion score per candidate and prefers less-shaded ones.

### Modules (`modules/*.json`)

A "module" is a saved cell pattern (positions + normals relative to a placement origin). Used to stamp a designed sub-array onto the mesh repeatedly. Stored as JSON in `modules/` (gitignored). Loaded at startup via `LoadAllModules`.

## Key constants (`app.h`)

```
MAX_CELLS              1000
MAX_STRINGS            50
MAX_CELLS_PER_STRING   500
MAX_BYPASS_DIODES      200      // also the optimiser's default budget; files that saved the old 100 load as 200
MAX_MODULES            50
CELL_SURFACE_OFFSET    0.002f   // m above mesh surface
MIN_UPWARD_NORMAL      0.3f     // dot(normal, up) threshold for placement
```

These are fixed-size array bounds, not soft limits — bumping them grows the `AppState` struct directly. `MAX_CELLS_PER_STRING` was raised from a smaller value recently (see commit `3fc7244`); `STRING_SIM_MAX_CELLS` in `string_sim.h` is a separate, smaller bound (100) used by the sim's stack arrays — keep them aligned if you raise either.

## Things to know before editing

- `SaveProject` / `LoadProject` (app.c) bundle the mesh in the `.shp`. `LoadProject` reloads it with `LoadVehicleMeshEx(..., keep_layout=true)`: plain `LoadVehicleMesh` clears all cells, so never call it after reading a layout.
- `app.c` is ~3100 lines and holds nearly all logic outside GUI/sim/auto-layout. Search by section comment header (`// Cells`, `// Wiring`, `// Bypass diodes`, etc.) rather than scrolling.
- `gui.c` uses raygui's "expanded dropdown draws inline" quirk — dropdowns are drawn *last* in `DrawGUI` (after the rest of the sidebar) so their open list isn't covered. Keep that ordering if you add another dropdown.
- File dialogs go through `tinyfiledialogs` (`src/lib/`). On Windows it requires `comdlg32` and `ole32` (already wired in `CMakeLists.txt`).
- The mesh is loaded via raylib's `LoadModel` for OBJ, and via `src/stl_loader.c` for STL (handles both ASCII and binary). STEP/IGES are not supported — convert externally.
- When adding a new field to `AppState`, initialize it in `AppInit` — `AppState app = {0}` in `main.c` zero-inits, but anything that needs a non-zero default (e.g. `-1` for "none" sentinels like `active_string_id`, `selected_module`, `hovered_cell_id`) must be set explicitly.
