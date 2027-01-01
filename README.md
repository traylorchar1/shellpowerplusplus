## Shellpower ++
Hello!

WELCOME to shellpower plus plus
This project is a crossplatform port of the orginal sscp [shellpower](https://github.com/sscp/shellpower) with additional features such as auto array layout, a physical bypass diode model, a Darwin–Adelaide route simulation and a bypass diode placement optimiser.
<img width="1469" height="887" alt="Screenshot 2025-12-21 at 11 59 57 AM" src="https://github.com/user-attachments/assets/6af733d7-d40d-4f50-817b-1594add23813" />

## What's new
- **Bypass diode models**: choose the diode in the Sim tab — fixed drop (old behaviour), Nexperia PMEG045T100EPE Schottky (from Nexperia's SPICE model), ST SPV1001N30 or TI SM74611 smart diodes. Cells get a reverse-bias model, so a diode only turns on when its segment really needs it, and shaded cells can bypass themselves if their breakdown voltage is low.
- **Diode losses and hotspots**: results show diode forward and leakage losses, the worst cell hotspot (W), and a warning when a segment's voltage exceeds the diode's rating.
- **Wiring resistance**: set wire resistance (mOhm/m) and lead length per string; long jumps between cells are counted as wire.
- **TPEE SEC-B175-10A MPPT model** from the datasheet (losses vs current and voltage, input limits).
- **Simpler Sim tab**: two buttons, **Route power** and **Optimise bypass diodes**, with results underneath. Everything else (MPPT, diode type, wiring, reverse bias, single-instant and one-day sims) is under **Show advanced settings**.
- **Built-in WSC 2027 race scenario**: the Darwin → Adelaide GPX track (3,024 km), the team's clear-sky speed plan from simtool (22–25 Aug 2027: driving, the 9 control stops, morning and evening charging with the array tilted), and NASA POWER clear-sky weather along the route (sunlight and air temperature, 2005–2024 average). The sun is computed at the car's actual position and race clock (ACST), with the car pointing along the road.
- **Bypass diode optimiser**: every wired cell goes inside exactly one diode of at most 5 cells (`Max cells`, advanced settings), which also caps the worst-case hotspot (about 23 W with the LONGi preset). Strings are solved one at a time (each has its own MPPT). For fixed string operating currents, race energy is a plain sum over the diodes, so dynamic programming finds the exact best split of each string into diodes; the currents are then re-solved for the new layout and it repeats until energy stops rising (usually 2–4 rounds). A split into more diodes must earn the keep threshold. It scores the mean of the base race and 3 randomised scenarios (`Scenarios`), then reports the layout's gain in 10 unseen randomised scenarios (`MC runs`): mean, 10th percentile and worst. On a 341-cell test car it placed 87 diodes for +585 Wh over no diodes (with the same 10-cell limit as an earlier greedy optimiser it matched that one's energy to within 2 Wh, 2–3× faster, so the greedy method was removed), with a held-out 10th-percentile gain of +495 Wh, in about 4 minutes on a 2-core machine. It is exact for each round's currents and settles on a very good layout, not a proven global optimum.
- **Diode wiring**: the bypass loop's copper is counted in both sims: the straight distance between a diode's two cells plus a lead allowance, and an extra off-laminate run for parts that can't go in the laminate (the SM74611 is a TO-263 part). At 8 A, 1 m of 18 AWG adds about 0.17 V, which takes most of the smart diode's advantage away.
- **Project save fix**: reopening a saved project no longer loses the cells, wiring and diodes.
- **Updated LONGi preset** (182 × 96 mm half-cell, 28.5% bin) and a fix to the sun clock (+9:30 on the race route).

## Installation
Download the release for your computer over in [releases](https://github.com/traylorchar1/shellpowerplusplus/releases/latest)

## Usage

1) OBJ or STL works, not STEP, but if you can export from cad as OBJ it would be ideal


### 2) Linux

```bash
cd Downloads # or wherever you downloaded the executable
chmod +x shellpower-linux-x64
./shellpower-linux-x64
```
### 2) Mac
Download `shellpower-macos-arm64` (Apple Silicon: M1/M2/M3/M4). Then open the Terminal application:
```bash
cd Downloads # or wherever you downloaded the executable
chmod +x shellpower-macos-arm64
xattr -d com.apple.quarantine shellpower-macos-arm64
./shellpower-macos-arm64
```
The `xattr` line removes macOS's download quarantine; without it macOS will refuse to open an unsigned app.
## 2) Windows
```bash
#double click!
.\shellpower-windows-x64.exe
```
3) click "Load mesh file" and import your body! This needs to be an OBJ OR STL
4) transform so the array surface is facing up ( y axis or the green arrow), MAKE SURE SCALE IS SET SO THE SIZE DISPLAYED IS IN METERS
5) go over to cells, (your view will change to vertical, set `Target` to how many sqm of array you want to try and fit on the car.
6) Dont change any of the checkboxes from defaults and hit `Run Auto-Layout`
7) Wire your strings in the Wire tab.
8) Go over to Sim and click **Route power** for the race energy, or **Optimise bypass diodes** (see below). The hour slider and one-day sim are under **Show advanced settings**.

### Route power and bypass diodes
1) Place cells and wire your strings (Cells and Wire tabs).
2) Open the Sim tab. The top shows what will be simulated: route, race plan, weather and your array.
3) Click **Route power**: energy into the battery over the race, split into driving, control stops and charging, per day, plus diode losses and the worst cell hotspot.
4) A diode can connect two cells of a string in the same row or column of the array (seen from above, along the snap grid's axes), or two cells next to each other in the string in any direction (the diode follows the string's own path); it bypasses the cells between them in the string. For diodes you place by hand, at most 2 may connect to any cell lead (adjust 1–5 with `Diodes/lead`; the optimiser always uses one diode per lead). Under advanced settings, `Line tol.` sets how far off the row/column line a cell may sit (default 10 mm), `Max length` sets the longest diode in metres, centre to centre (default 0 = no limit), and `Leads/cell` limits how many diode leads can attach to one cell (each diode has a lead on the cell at each of its ends; default 0 = no limit). A diode across a single cell is allowed on a string's end cell. Diodes may be nested or separate but never partly overlap (or duplicate) another: the Wire tab refuses one, and the Sim tab warns if a project already has one, since the simulation leaves it out. This applies to the optimiser and to diodes you place by hand: after you click the first cell, the cells you may finish on are marked gold. The report lists each string's allowed pairs.
5) Click **Optimise bypass diodes** (PMEG045T100EPE by default; change it under advanced settings). It replaces all diodes on the wired strings: every wired cell ends up inside exactly one diode of at most `Max cells` (default 5). The report shows the gain over no diodes, the diode lengths, the worst-case hotspot and the held-out test. The exact cell ranges are on **Wire tab → Export Spec Sheet**.

   - **Keep threshold** (`Keep >=`, default 0.1 % of race energy, about 38 Wh on a 38 kWh race): splitting a diode into two must gain at least this much, so the layout uses fewer, longer diodes unless shorter ones clearly pay. Gains smaller than this are inside the model's own error (10-minute time step, an 80-point current grid, a simplified cell curve).
   - **Hotspot protection**: when a cell under a diode is shaded, the other cells in that diode push it into reverse until the diode turns on, to about V_on + (k−1)·Voc for a k-cell diode (Krstić, Tasić & Klimenta, *Facta Universitatis* 2025, using the cold-morning Voc and the conservative end of their correction factor). V_on is the diode's turn-on knee; for the smart diodes (SM74611, SPV1001) that is their FET body diode, about 0.6 V, not their low average drop. How much reverse stress a cell can take comes from its reverse I-V (below). With the default **measured** curve, a diode may span the most cells for which that reverse voltage stays within `Max Vr` (default 3.7 V, the top of the measured data) and a fully dark cell's heat through its breakdown paths, I(V)·V, stays within `Rev heat` (default 5 W). With the LONGi curve and SM74611 diodes: 4 cells → 2.95 V, 0.9 W; 5 cells → 3.73 V, 3.3 W; 6 cells → 4.51 V, 9.6 W. So the defaults allow 4 cells; `Max Vr` 3.75 V allows 5 (on the test car both gave the same route energy; 5 cells used 87 diodes instead of 100). With the **Bishop** model, no shaded cell may reach `Rev Vbr`: N = 1 + (`Rev Vbr` − V_on)/Voc. `Max cells` still applies on top; whichever is stricter wins, and the Sim tab's advanced settings show the limit under `Max cells`. The report gives the breakdown-path heat and an estimate of the total heat in a partly shaded cell (its own photocurrent in reverse, spread over its lit area).
   - **Scenarios** (default 3): the search maximises the mean race energy over the base race and this many randomised ones (heading turned up to ±2°, direct light ×0.90–1.05, diffuse light ×0.90–1.30, a 1.5 % cell-to-cell Isc spread), so the layout doesn't depend on one exact scenario.
   - **Held-out test** (`MC runs`, default 10): the final layout is checked in that many further randomised scenarios it never saw; the report gives its gain over no diodes as mean, 10th percentile and worst. `Rev Vbr` is never randomised. About 15 s per run on a laptop.
   - **Shadow rays** (default 3 = a 3×3 grid per cell, also used by Route power): a cell partly in shadow gets a partial share of direct light instead of all-or-nothing. On a 341-cell test car 1 → 3×3 rays changed race energy by 20 Wh without diodes but by 184 Wh with diodes; 3×3 → 5×5 changed it by 14 Wh.
   - **Wiring cap** (`Wire drop`, default 100 mV at Imp): a diode's span wire (cell to cell plus leads) may drop at most this much, which caps how far apart its two cells can be (0.54 m with 18 AWG).
   - **Diode wire** (`Diode wire` AWG, default 18; `Leads`, default 0.1 m per diode; `Off-lam.`, default 1.0 m, only for parts that can't sit in the laminate): sets the bypass-loop resistance, which adds I·R to the diode's drop while it conducts.
6) Save with **Import tab → Save Project** (`.shp`). The file keeps the mesh, cells, wiring, diodes and settings. Rewire and optimise again to compare layouts.

**Cell reverse I-V** (advanced settings → `Reverse I-V`). `Measured` (the default) is a power-law fit to a dark reverse I-V measurement, I = k·V^n, with the current in excess of the cell's photocurrent flowing through that branch. The default k = 2.01 mA, n = 4.62 is the fit to a measured LONGi HPBC half-cell up to 3.7 V / 0.84 A: it has no sharp breakdown (soft breakdown), so current rises smoothly and steeply with voltage. Enter your own fit for other cells; reverse leakage usually rises with temperature, and the fit is at the measurement temperature. `Bishop` is the older generic model (`Rev Rsh`, `Rev Vbr`, `Rev a`, `Rev m`) with a hard breakdown voltage. Saved in the project as `REVIV`; projects saved before this load with the measured LONGi curve.

Energy is computed for cells at their real temperature (air temperature plus heating from sunlight, NOCT 45 °C), so it is lower than a model that keeps cells at 25 °C.

### Changing the race scenario
Under **Show advanced settings → RACE SCENARIO**:
- **Load plan CSV**: a new `speed_vs_time.csv` from `simtool optimize` (or an hourly race log, below). **Built-in plan** switches back.
- **Constant speed**: drive at one speed with the plan's control stops; **Compare 70/80/90 km/h + plan** runs all of them.
- **Load route CSV**: one `lat,lon` line per point, Darwin to Adelaide. **Built-in route** switches back.
- Shadow checks use a fast mesh search (a bounding volume hierarchy), so even very detailed car meshes (hundreds of thousands of triangles) load in about a second and the shading trace is near-instant. All objects in an OBJ cast shadows, not just the first.
- **Shade vs bypass** (shown after Route power): of the time cells spend shaded, how much of it they are bypassed by a conducting diode vs not (and how much of that is cells with no diode at all); and of the unshaded time, how much is bypassed vs not. "Shaded" means no direct sun on the cell; times are summed over all wired cells and sunlit steps.
- **Step**: simulation time step, 10 min by default. 60 min runs about 3× faster for quick comparisons, within about 1% on race energy.
- **NASA clear-sky weather** off: use the simple clear-sky model with the `Irrad.` and `Ambient` values instead.

To rebuild the built-in scenario after re-running simtool:
```bash
python3 tools/gen_wsc_data.py wsc_darwin_adelaide.gpx speed_vs_time.csv clearsky_aug_2005_2024.json > src/wsc_data.c
```

**Hourly race log** (the older format, still accepted by Load plan CSV; header names are what matter):
```
race_day,local_hour,status,start_km,end_km,...,solar_in_wh
1,2027-08-22 08:00,driving,0.0,87.6,...,481.1
2,2027-08-23 07:00,charging,778.7,778.7,...,628.4
```
Hours marked `charging` where the car doesn't move are static charging (tilted up to `Tilt max`). If `solar_in_wh` is present, the results show it next to the simulated energy.

## Credit
Credit to DC for the orginal C# project! [https://github.com/sscp/shellpower](https://github.com/sscp/shellpower)
