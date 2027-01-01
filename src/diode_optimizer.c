// Bypass diode placement optimiser (short-diode search).
//
// Works on the strings exactly as wired. Every wired cell is put inside exactly one diode of
// at most L cells (diode_opt.dp_max_cells, default 5, also capped by the hotspot limit and
// the diode's reverse rating), so each string's layout is a tiling of its series order.
// 1. Run the route scenario once and cache every step's per-cell irradiance and air
//    temperature (shading does not depend on the diodes, so the ray casts happen once).
// 2. Per string, cache each step's cell voltages on a current grid as prefix sums, so any
//    run of cells' summed voltage is one subtraction.
// 3. Strings are independent (one MPPT each). For fixed operating currents I*[t] the race
//    energy is a plain sum over the diodes, sum_t w * I* * E_block(I*), so dynamic
//    programming finds the exact best tiling for those currents (DpTile; a split into more
//    diodes must earn the keep threshold). The currents are then re-solved for the new layout
//    and the DP repeats until energy stops rising. Each round can only raise true energy.
// 4. The objective is the mean over the base scenario and diode_opt.dp_scenarios randomised
//    ones (heading +/-2 deg, direct x0.90-1.05, diffuse x0.90-1.30 light, 1.5 % cell Isc
//    spread); diode_opt.mc_runs unseen scenarios then measure the layout's gain. Rev Vbr is
//    never randomised: it is the user's value.
// Every diode joins two cells in one row or column, or next to each other in the string
// (CellsDiodePair), within the wiring cap (DiodeMaxSpanM) and Max length. Exact for each
// round's currents; the rounds settle on a very good layout, not a proven global optimum.
// Energies use the same physics as the route sim (bypass_model.c, string and bypass-loop
// wiring resistance, MPPT model) on a coarser current grid; the final layout is re-run
// through the normal route sim for the reported numbers.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "app.h"
#include "simulation/bypass_model.h"

#define OPT_K 80
#define OPT_MAX_IV MAX_BYPASS_DIODES // diodes per string

//------------------------------------------------------------------------------
// Step cache (filled by the route sim through a sink)
//------------------------------------------------------------------------------
typedef struct {
    int n_cells, steps, cap;
    float *poa; // steps x n_cells
    float *amb; // air temperature per step (C)
    float *w;   // step length (h)
} StepCache;

static float CacheSink(void *user, const float *poa, float ambient_c, float step_h) {
    StepCache *c = (StepCache *)user;
    if (c->steps == c->cap) {
        int ncap = c->cap ? c->cap * 2 : 256;
        float *np = (float *)realloc(c->poa, (size_t)ncap * c->n_cells * sizeof(float));
        if (np) c->poa = np;
        float *nw = (float *)realloc(c->w, (size_t)ncap * sizeof(float));
        if (nw) c->w = nw;
        float *na = (float *)realloc(c->amb, (size_t)ncap * sizeof(float));
        if (na) c->amb = na;
        if (!np || !nw || !na) return 0;
        c->cap = ncap;
    }
    memcpy(c->poa + (size_t)c->steps * c->n_cells, poa, c->n_cells * sizeof(float));
    c->amb[c->steps] = ambient_c;
    c->w[c->steps++] = step_h;
    return 0;
}

//------------------------------------------------------------------------------
// Per-string optimisation state: a nested ("laminar") set of diodes. Any two diodes
// either cover separate cells or one lies entirely inside the other - the same rule
// the physical solver (BypassSim_SolveString) accepts. An outer diode's contents are
// its loose cells plus the inner diodes' voltages, exactly as in that solver.
//------------------------------------------------------------------------------
typedef struct {
    int a, b;   // inclusive cell range (string order)
    int parent; // smallest diode containing this one, -1 = top level
    float *G;   // steps x K: contents voltage (loose cells + inner diodes)
    float *E;   // steps x K: voltage across the diode's span (clamped by the diode)
} Iv;

typedef struct {
    int sid;      // index into app->strings
    int n;        // cells
    int *cell;    // app->cells index per string position
    int steps;
    float *pref;  // steps x (n+1) x K prefix sums of cell voltage
    float *tpref; // steps x (n+1) prefix sums of cell temperature
    float *di;    // steps: grid step (A)
    float *Vtot;  // steps x K: string voltage
    float wire_r;
    float energy; // current race energy of this string (Wh)
    float e_none; // with no diodes
    float sun_min, sun_max;
    unsigned char *touch; // n x n: a diode may join cells p and q (CellsDiodePair)
    float *r20;           // n x n: bypass-loop wiring resistance of a diode over p..q (ohm, 20 C)
    int n_pairs;
    Iv iv[OPT_MAX_IV];
    int niv;
} StrOpt;

typedef struct {
    AppState *app;
    const DiodeModel *dm;
    float fixed_vf;
    const float *w;
    int max_seg;
    int max_leads; // diode leads per cell, 0 = no limit
    int per_lead;  // diodes per cell lead (>= 1)
    float min_gain; // keep threshold (Wh); also the per-diode cost in ProtectString
} OptCtx;

static float StepNet(const OptCtx *oc, const StrOpt *so, int t, const float *V) {
    IVTrace tr;
    tr.n_samples = OPT_K;
    float di = so->di[t], best = 0;
    int mp = 0;
    for (int k = 0; k < OPT_K; k++) {
        float I = k * di;
        float v = V[k] - I * so->wire_r;
        tr.I[k] = I;
        tr.V[k] = v > 0 ? v : 0;
        if (I * tr.V[k] > best) {
            best = I * tr.V[k];
            mp = k;
        }
    }
    tr.Voc = tr.V[0];
    tr.Isc = tr.I[OPT_K - 1];
    tr.Vmp = tr.V[mp];
    tr.Imp = tr.I[mp];
    AppState *app = oc->app;
    return MpptNetPower(app->sim_settings.mppt_type, app->sim_settings.battery_voltage, app->sim_settings.mppt_vin_min,
                        &tr, NULL, NULL, NULL);
}

// Summed voltage of cells a..b with no diode
static void Raw(const StrOpt *so, int t, int a, int b, float *out) {
    const float *P = so->pref + (size_t)t * (so->n + 1) * OPT_K;
    for (int k = 0; k < OPT_K; k++)
        out[k] = P[(size_t)(b + 1) * OPT_K + k] - P[(size_t)a * OPT_K + k];
}

// Voltage across a diode over cells a..b whose contents voltage is G
static void DiodeClamp(const OptCtx *oc, const StrOpt *so, int t, int a, int b, const float *G, float *out) {
    const float *T = so->tpref + (size_t)t * (so->n + 1);
    float tc = (T[b + 1] - T[a]) / (float)(b - a + 1);
    float di = so->di[t];
    for (int k = 0; k < OPT_K; k++)
        out[k] = BypassSim_SegmentVoltage(G, di, OPT_K, k * di, oc->dm, oc->fixed_vf, tc,
                                          so->r20[(size_t)a * so->n + b], NULL, NULL);
}

// What diode i changes versus loose cells: D = E - Raw (added to its parent's contents)
static void AddD(const StrOpt *so, int t, int i, float sign, float *acc) {
    float R[OPT_K];
    Raw(so, t, so->iv[i].a, so->iv[i].b, R);
    const float *E = so->iv[i].E + (size_t)t * OPT_K;
    for (int k = 0; k < OPT_K; k++)
        acc[k] += sign * (E[k] - R[k]);
}

static bool Inside(int a, int b, int A, int B) { return a >= A && b <= B; } // [a,b] within [A,B]

// A diode may join cells p and q when they share a row or column, or are next to each other
// in the string (CellsDiodePair), or cover a string's end cell alone. Never the whole
// string, never more cells than the reverse rating.
static bool DiodeAllowed(const OptCtx *oc, const StrOpt *so, int p, int q) {
    if (q < p) return false;
    if (q - p + 1 > oc->max_seg) return false;
    if (p == 0 && q == so->n - 1) return false;
    if (p == q) return p == 0 || q == so->n - 1;
    return so->touch[(size_t)p * so->n + q];
}

// [p,q] can join the set: no partial overlap and not already there. Returns its parent.
static bool FitsSet(const StrOpt *so, int p, int q, int *parent) {
    int par = -1, psize = 1 << 30;
    for (int i = 0; i < so->niv; i++) {
        const Iv *v = &so->iv[i];
        if (v->a == p && v->b == q) return false;
        bool disjoint = q < v->a || p > v->b;
        if (disjoint) continue;
        if (Inside(p, q, v->a, v->b)) {
            if (v->b - v->a < psize) psize = v->b - v->a, par = i;
        } else if (!Inside(v->a, v->b, p, q)) {
            return false; // partial overlap
        }
    }
    *parent = par;
    return true;
}

static void RecomputeNode(const OptCtx *oc, StrOpt *so, int i) {
    Iv *v = &so->iv[i];
    for (int t = 0; t < so->steps; t++) {
        float *G = v->G + (size_t)t * OPT_K;
        Raw(so, t, v->a, v->b, G);
        for (int j = 0; j < so->niv; j++)
            if (so->iv[j].parent == i) AddD(so, t, j, 1.0f, G);
        DiodeClamp(oc, so, t, v->a, v->b, G, v->E + (size_t)t * OPT_K);
    }
}

static void RecomputeTop(const OptCtx *oc, StrOpt *so) {
    double e = 0;
    for (int t = 0; t < so->steps; t++) {
        float *V = so->Vtot + (size_t)t * OPT_K;
        Raw(so, t, 0, so->n - 1, V);
        for (int j = 0; j < so->niv; j++)
            if (so->iv[j].parent < 0) AddD(so, t, j, 1.0f, V);
        e += StepNet(oc, so, t, V) * oc->w[t];
    }
    so->energy = (float)e;
}

static void RecomputeUp(const OptCtx *oc, StrOpt *so, int cur) {
    while (cur >= 0) {
        RecomputeNode(oc, so, cur);
        cur = so->iv[cur].parent;
    }
    RecomputeTop(oc, so);
}

static bool InsertDiode(const OptCtx *oc, StrOpt *so, int p, int q) {
    int par;
    if (so->niv >= OPT_MAX_IV || !FitsSet(so, p, q, &par)) return false;
    Iv *v = &so->iv[so->niv];
    v->a = p, v->b = q, v->parent = par;
    v->G = (float *)malloc((size_t)so->steps * OPT_K * sizeof(float));
    v->E = (float *)malloc((size_t)so->steps * OPT_K * sizeof(float));
    if (!v->G || !v->E) {
        free(v->G), free(v->E);
        return false;
    }
    int x = so->niv++;
    for (int i = 0; i < x; i++)
        if (so->iv[i].parent == par && Inside(so->iv[i].a, so->iv[i].b, p, q)) so->iv[i].parent = x;
    RecomputeNode(oc, so, x);
    RecomputeUp(oc, so, par);
    return true;
}

static void RemoveDiode(const OptCtx *oc, StrOpt *so, int x) {
    int par = so->iv[x].parent;
    free(so->iv[x].G), free(so->iv[x].E);
    for (int i = 0; i < so->niv; i++)
        if (so->iv[i].parent == x) so->iv[i].parent = par;
    memmove(&so->iv[x], &so->iv[x + 1], (so->niv - x - 1) * sizeof(Iv));
    so->niv--;
    for (int i = 0; i < so->niv; i++)
        if (so->iv[i].parent > x) so->iv[i].parent--;
    if (par > x) par--;
    RecomputeUp(oc, so, par);
}

static void FreeStr(StrOpt *so) {
    free(so->cell);
    free(so->touch);
    free(so->r20);
    free(so->pref);
    free(so->tpref);
    free(so->di);
    free(so->Vtot);
    for (int i = 0; i < so->niv; i++)
        free(so->iv[i].G), free(so->iv[i].E);
}

static void Progress(AppState *app, const char *line1, const char *line2, float frac) {
    BeginDrawing();
    ClearBackground(BLACK);
    AppDraw(app);
    int cx = app->screen_width / 2, cy = app->screen_height / 2 - 200;
    DrawRectangle(cx - 210, cy - 50, 420, 100, (Color){30, 30, 30, 245});
    DrawRectangleLines(cx - 210, cy - 50, 420, 100, WHITE);
    DrawText(line1, cx - 195, cy - 40, 18, WHITE);
    DrawText(line2, cx - 195, cy - 12, 16, LIGHTGRAY);
    DrawRectangle(cx - 190, cy + 18, 380, 14, DARKGRAY);
    DrawRectangle(cx - 190, cy + 18, (int)(380 * (frac < 0 ? 0 : (frac > 1 ? 1 : frac))), 14, GREEN);
    EndDrawing();
}

static bool Cancelled(void) {
    PollInputEvents();
    return WindowShouldClose() || IsKeyDown(KEY_ESCAPE);
}

typedef struct {
    int c, ord;
} OrdCell;

static int CmpOrd(const void *a, const void *b) { return ((const OrdCell *)a)->ord - ((const OrdCell *)b)->ord; }

// Monte Carlo: per-cell Isc multipliers (indexed like app->cells), NULL = 1
static const float *g_isc_scale = NULL;

// One optimisation scenario: the race traced with the current route settings and every
// wired string prepared.
typedef struct {
    StrOpt *so;
    int ns;
    float *w; // step lengths (h), referenced by oc
    OptCtx oc;
    float e0; // race energy with no diodes (Wh, model)
} Scenario;

static void FreeScenario(Scenario *sc) {
    for (int i = 0; i < sc->ns; i++)
        FreeStr(&sc->so[i]);
    free(sc->so);
    free(sc->w);
    sc->so = NULL;
    sc->w = NULL;
    sc->ns = 0;
}

// Trace the race and build every string's caches. Returns 0 ok, 1 cancelled / no daylight,
// 2 out of memory.
static int PrepScenario(AppState *app, const DiodeModel *dm, int max_seg, const char *label, Scenario *sc) {
    RouteSimSettings *rs = &app->route_settings;
    memset(sc, 0, sizeof(*sc));
    int wired = 0;
    for (int s = 0; s < app->string_count; s++)
        if (app->strings[s].cell_count >= 2) wired++;
    StepCache cache = {app->cell_count, 0, 0, NULL, NULL, NULL};
    RouteSimResults dummy;
    if (!RouteSimCore(app, rs->use_log ? false : rs->use_profile, rs->use_log ? 0 : rs->speed_kmh, &dummy,
                      TextFormat("Diode optimiser: tracing the race%s (esc)", label), true, CacheSink, &cache) ||
        cache.steps == 0) {
        free(cache.poa);
        free(cache.w);
        free(cache.amb);
        return 1;
    }
    sc->w = cache.w;
    sc->oc = (OptCtx) {app,     dm, app->cell.bypass_v_drop, cache.w, max_seg, app->diode_opt.max_leads_per_cell,
                       app->diode_opt.max_diodes_per_lead > 0 ? app->diode_opt.max_diodes_per_lead : 1, 0.0f};
    CellPreset *preset = &app->cell;
    CellReverseModel rev = CellReverseFromSettings(app);

    // Per-string caches (cells in series order, whatever gaps the order numbers have)
    StrOpt *so = (StrOpt *)calloc(app->string_count, sizeof(StrOpt));
    OrdCell *oc_buf = (OrdCell *)malloc(app->cell_count * sizeof(OrdCell));
    int ns = 0;
    bool oom = !so || !oc_buf;
    for (int s = 0; s < app->string_count && !oom; s++) {
        CellString *str = &app->strings[s];
        int n = 0;
        for (int c = 0; c < app->cell_count; c++)
            if (app->cells[c].string_id == str->id) oc_buf[n].c = c, oc_buf[n].ord = app->cells[c].order_in_string, n++;
        if (n < 2) continue;
        if (n > MAX_CELLS_PER_STRING) n = MAX_CELLS_PER_STRING;
        qsort(oc_buf, n, sizeof(OrdCell), CmpOrd);
        StrOpt *o = &so[ns];
        o->sid = s;
        o->cell = (int *)malloc(n * sizeof(int));
        for (int i = 0; o->cell && i < n; i++)
            o->cell[i] = oc_buf[i].c;
        o->n = n;
        o->touch = (unsigned char *)calloc((size_t)n * n, 1);
        o->r20 = (float *)calloc((size_t)n * n, sizeof(float));
        if (o->touch && o->cell && o->r20) {
            for (int p = 0; p < n; p++)
                for (int q = p; q < n; q++) {
                    SolarCell *cp = &app->cells[o->cell[p]], *cq = &app->cells[o->cell[q]];
                    o->r20[(size_t)p * n + q] = DiodeLoopResistance(app, cp, cq);
                    if (q > p && CellsDiodePair(app, cp, cq, q == p + 1)) {
                        o->touch[(size_t)p * n + q] = o->touch[(size_t)q * n + p] = 1;
                        o->n_pairs++;
                    }
                }
        }
        o->steps = cache.steps;
        o->wire_r = StringWiringResistance(app, str, NULL);
        o->pref = (float *)malloc((size_t)cache.steps * (n + 1) * OPT_K * sizeof(float));
        o->tpref = (float *)malloc((size_t)cache.steps * (n + 1) * sizeof(float));
        o->di = (float *)malloc(cache.steps * sizeof(float));
        o->Vtot = (float *)malloc((size_t)cache.steps * OPT_K * sizeof(float));
        if (!o->cell || !o->touch || !o->r20 || !o->pref || !o->tpref || !o->di || !o->Vtot) {
            oom = true;
            FreeStr(o);
            break;
        }
        static IVTrace tr[MAX_CELLS_PER_STRING];
        float row[OPT_K];
        float *sun = (float *)calloc(n, sizeof(float));
        for (int t = 0; t < cache.steps; t++) {
            const float *poa = cache.poa + (size_t)t * app->cell_count;
            float imax = 0;
            float *T = o->tpref + (size_t)t * (n + 1);
            T[0] = 0;
            for (int i = 0; i < n; i++) {
                float poa_i = poa[o->cell[i]];
                if (sun) sun[i] += poa_i * cache.w[t];
                float tc = CellTempFromIrradiance(cache.amb[t], poa_i);
                float isc = preset->isc * (g_isc_scale ? g_isc_scale[o->cell[i]] : 1.0f);
                IVTrace_CreateCellTrace(&tr[i], preset->voc, isc, preset->n_ideal, preset->series_r, poa_i / 1000.0f,
                                        tc);
                if (tr[i].Isc > imax) imax = tr[i].Isc;
                T[i + 1] = T[i] + tc;
            }
            float di = imax > 0 ? imax / (OPT_K - 1) : 1e-3f;
            o->di[t] = di;
            float *P = o->pref + (size_t)t * (n + 1) * OPT_K;
            memset(P, 0, OPT_K * sizeof(float));
            for (int i = 0; i < n; i++) {
                BypassSim_CellGrid(&tr[i], &rev, di, OPT_K, row);
                for (int k = 0; k < OPT_K; k++)
                    P[(size_t)(i + 1) * OPT_K + k] = P[(size_t)i * OPT_K + k] + row[k];
            }
        }
        o->sun_min = 1e30f;
        o->sun_max = 0;
        for (int i = 0; sun && i < n; i++) {
            if (sun[i] < o->sun_min) o->sun_min = sun[i];
            if (sun[i] > o->sun_max) o->sun_max = sun[i];
        }
        free(sun);
        o->niv = 0;
        RecomputeTop(&sc->oc, o);
        o->e_none = o->energy;
        ns++;
        Progress(app, TextFormat("Diode optimiser: preparing strings%s (esc)", label),
                 TextFormat("string %d/%d", ns, wired), (float)ns / wired);
    }
    free(cache.poa);
    free(cache.amb);
    free(oc_buf);
    sc->so = so;
    sc->ns = ns;
    if (oom) {
        FreeScenario(sc);
        return 2;
    }
    for (int i = 0; i < ns; i++)
        sc->e0 += so[i].energy;
    return 0;
}

static float Gauss(void) {
    float u = (rand() + 1.0f) / (RAND_MAX + 2.0f), v = (rand() + 1.0f) / (RAND_MAX + 2.0f);
    return sqrtf(-2.0f * logf(u)) * cosf(6.2831853f * v);
}

// ---------------------------------------------------------------------------------------
// Short-diode optimiser (diode_opt.method == 0, the default)
//
// Every wired cell is put inside exactly one diode of at most L cells (L = diode_opt.dp_max_cells,
// default 5, also capped by the hotspot limit and the reverse rating), so a string's layout is
// a tiling of its series order into blocks. Strings are independent (one MPPT each).
//
// For fixed operating currents I*[t] (one per step and scenario) the race energy is a plain
// sum over blocks: sum_t w_t * I*_t * E_block(I*_t), where E_block is the diode-clamped voltage
// of the block's cells at that current. Dynamic programming over the string then finds the
// exact best tiling for those currents (each diode also pays the keep threshold, so splitting
// a block must earn it). The currents are then re-solved for the new layout (the MPPT's true
// optimum) and the DP runs again, until race energy stops rising. Each round's true energy
// can only rise: the MPPT does at least as well as the old currents, which the DP optimised.
// The objective is the mean over the base scenario and diode_opt.dp_scenarios randomised ones
// (heading +/-2 deg, direct x0.90-1.05, diffuse x0.90-1.30 light, 1.5 % cell Isc spread).
// diode_opt.mc_runs further, unseen scenarios then measure the layout's gain (held-out test).
// ---------------------------------------------------------------------------------------

#define DP_MAX_SCEN 8

// Randomise the route settings and per-cell Isc for one Monte Carlo scenario
static void RandomiseScenario(AppState *app, const RouteSimSettings *saved, float *isc) {
    RouteSimSettings *rs = &app->route_settings;
    *rs = *saved;
    rs->heading_offset_deg = -2.0f + 4.0f * rand() / (float)RAND_MAX;
    rs->dni_scale = 0.90f + 0.15f * rand() / (float)RAND_MAX;
    rs->dhi_scale = 0.90f + 0.40f * rand() / (float)RAND_MAX;
    for (int c = 0; c < app->cell_count; c++)
        isc[c] = 1.0f + 0.015f * Gauss();
    g_isc_scale = isc;
}

static void ClearStr(const OptCtx *oc, StrOpt *so) {
    while (so->niv > 0)
        RemoveDiode(oc, so, so->niv - 1);
}

// Operating current index per step: the string's raw maximum-power point
static void OperatingPoints(const StrOpt *so, int *kstar) {
    for (int t = 0; t < so->steps; t++) {
        const float *V = so->Vtot + (size_t)t * OPT_K;
        float di = so->di[t], best = -1;
        int mp = 0;
        for (int k = 0; k < OPT_K; k++) {
            float I = k * di, p = I * (V[k] - I * so->wire_r);
            if (p > best) best = p, mp = k;
        }
        kstar[t] = mp;
    }
}

// DP over one string in every scenario. seg_a/seg_b receive the tiling (diode list); returns
// the count, or -1 if some cell cannot be covered (uncov receives how many were left out).
static int DpTile(const OptCtx *ocs, StrOpt **sos, int S, int L, float lambda, int **kstar, int *seg_a, int *seg_b,
                  int *uncov) {
    int n = sos[0]->n;
    float *best = (float *)malloc((n + 1) * sizeof(float));
    int *from = (int *)malloc((n + 1) * sizeof(int));
    bool *is_diode = (bool *)malloc((n + 1) * sizeof(bool));
    if (!best || !from || !is_diode) {
        free(best), free(from), free(is_diode);
        return -1;
    }
    const float BIG = 1e7f; // an uncovered cell: only if nothing else can cover it
    best[0] = 0;
    for (int j = 1; j <= n; j++) {
        best[j] = -1e30f;
        from[j] = -1;
        is_diode[j] = false;
        for (int len = 1; len <= L && len <= j; len++) {
            int a = j - len, b = j - 1;
            if (best[a] < -1e29f) continue;
            bool diode = DiodeAllowed(&ocs[0], sos[0], a, b);
            if (!diode && len > 1) continue;
            // Block value: mean over scenarios of sum_t w * I* * E(I*)
            float val = 0;
            for (int s = 0; s < S; s++) {
                const StrOpt *so = sos[s];
                const OptCtx *oc = &ocs[s];
                for (int t = 0; t < so->steps; t++) {
                    float G[OPT_K];
                    Raw(so, t, a, b, G);
                    int k = kstar[s][t];
                    float di = so->di[t], I = k * di;
                    float e;
                    if (diode) {
                        const float *T = so->tpref + (size_t)t * (so->n + 1);
                        float tc = (T[b + 1] - T[a]) / (float)(b - a + 1);
                        e = BypassSim_SegmentVoltage(G, di, OPT_K, I, oc->dm, oc->fixed_vf, tc,
                                                     so->r20[(size_t)a * so->n + b], NULL, NULL);
                    } else {
                        e = G[k];
                    }
                    val += oc->w[t] * I * e;
                }
            }
            val /= S;
            float v = best[a] + val - (diode ? lambda : BIG);
            if (v > best[j]) best[j] = v, from[j] = a, is_diode[j] = diode;
        }
    }
    int cnt = 0;
    *uncov = 0;
    for (int j = n; j > 0 && from[j] >= 0; j = from[j]) {
        if (is_diode[j]) {
            seg_a[cnt] = from[j];
            seg_b[cnt] = j - 1;
            cnt++;
        } else {
            (*uncov)++;
        }
    }
    bool ok = from[n] >= 0;
    free(best), free(from), free(is_diode);
    return ok ? cnt : -1;
}

static float MeanEnergy(StrOpt **sos, int S) {
    float e = 0;
    for (int s = 0; s < S; s++)
        e += sos[s]->energy;
    return e / S;
}

static bool ApplyTiling(const OptCtx *ocs, StrOpt **sos, int S, const int *a, const int *b, int cnt) {
    for (int s = 0; s < S; s++) {
        ClearStr(&ocs[s], sos[s]);
        for (int d = 0; d < cnt; d++)
            if (!InsertDiode(&ocs[s], sos[s], a[d], b[d])) return false;
    }
    return true;
}

static void RunDiodeOptimizerDP(AppState *app, const DiodeModel *dm, int max_seg, int budget) {
    RouteSimSettings *rs = &app->route_settings;
    int S = 1 + (app->diode_opt.dp_scenarios > 0 ? app->diode_opt.dp_scenarios : 0);
    if (S > DP_MAX_SCEN) S = DP_MAX_SCEN;
    int L = app->diode_opt.dp_max_cells > 0 ? app->diode_opt.dp_max_cells : 5;
    int kh = HotspotMaxCells(app);
    if (L > kh) L = kh;
    if (L > max_seg) L = max_seg;
    if (L < 1) L = 1;

    // Scenarios: the base race and S-1 randomised ones
    static Scenario sc[DP_MAX_SCEN];
    float *isc = (float *)malloc(app->cell_count * sizeof(float));
    RouteSimSettings saved = *rs;
    srand(1234567);
    int built = 0;
    bool fail = !isc;
    for (int s = 0; s < S && !fail; s++) {
        if (s > 0) RandomiseScenario(app, &saved, isc);
        char lab[64];
        snprintf(lab, sizeof(lab), s ? " - scenario %d/%d" : " - base scenario", s + 1, S);
        int r = PrepScenario(app, dm, max_seg, lab, &sc[s]);
        *rs = saved;
        g_isc_scale = NULL;
        if (r) {
            fail = true;
            break;
        }
        built++;
    }
    if (fail || built == 0 || sc[0].ns == 0) {
        for (int s = 0; s < built; s++)
            FreeScenario(&sc[s]);
        free(isc);
        SetStatus(app, "Diode optimiser cancelled (or out of memory / no daylight steps)");
        return;
    }
    float e0 = sc[0].e0;
    float pct = app->diode_opt.min_gain_pct > 0 ? app->diode_opt.min_gain_pct : 0.1f;
    float lambda = pct / 100.0f * e0;
    if (lambda < 0.5f) lambda = 0.5f;
    float e0_mean = 0;
    for (int s = 0; s < S; s++) {
        sc[s].oc.min_gain = lambda;
        e0_mean += sc[s].e0;
    }
    e0_mean /= S;

    // Per string: DP rounds until the mean race energy stops rising
    int ns = sc[0].ns;
    int total = 0, rounds_max = 0, uncovered = 0;
    int lens[16] = {0};
    bool cancelled = false;
    char gains[512] = "";
    int gl = 0;
    for (int i = 0; i < ns && !cancelled; i++) {
        StrOpt *sos[DP_MAX_SCEN];
        OptCtx ocs[DP_MAX_SCEN];
        int *kstar[DP_MAX_SCEN];
        for (int s = 0; s < S; s++) {
            sos[s] = &sc[s].so[i];
            ocs[s] = sc[s].oc;
            kstar[s] = (int *)malloc(sos[s]->steps * sizeof(int));
        }
        int n = sos[0]->n;
        int *ca = (int *)malloc(n * sizeof(int)), *cb = (int *)malloc(n * sizeof(int));
        int *ba = (int *)malloc(n * sizeof(int)), *bb = (int *)malloc(n * sizeof(int));
        int bcnt = -1, unc = 0;
        float e_best = MeanEnergy(sos, S); // no diodes
        int round = 0;
        for (; round < 12 && !cancelled; round++) {
            for (int s = 0; s < S; s++)
                OperatingPoints(sos[s], kstar[s]);
            int cnt = DpTile(ocs, sos, S, L, lambda, kstar, ca, cb, &unc);
            if (cnt < 0 || !ApplyTiling(ocs, sos, S, ca, cb, cnt)) break;
            float e = MeanEnergy(sos, S);
            Progress(app, "Diode optimiser: short-diode search (esc)",
                     TextFormat("string %d/%d, round %d: %+.0f Wh", i + 1, ns, round + 1, e - sos[0]->e_none),
                     (i + (round + 1) / 12.0f) / ns);
            cancelled = Cancelled();
            if (bcnt >= 0 && e <= e_best + 0.01f) break; // no further rise: keep the best
            e_best = e;
            bcnt = cnt;
            memcpy(ba, ca, cnt * sizeof(int));
            memcpy(bb, cb, cnt * sizeof(int));
        }
        if (round + 1 > rounds_max) rounds_max = round + 1;
        if (bcnt >= 0) ApplyTiling(ocs, sos, S, ba, bb, bcnt);
        else bcnt = 0;
        uncovered += unc;
        total += bcnt;
        for (int d = 0; d < bcnt; d++) {
            int l = bb[d] - ba[d] + 1;
            lens[l < 15 ? l : 15]++;
        }
        if (gl < (int)sizeof(gains) - 64)
            gl += snprintf(gains + gl, sizeof(gains) - gl, "S%d (%d cells): %d diodes, %+.0f Wh\n",
                           app->strings[sos[0]->sid].id, n, bcnt, sos[0]->energy - sos[0]->e_none);
        for (int s = 0; s < S; s++)
            free(kstar[s]);
        free(ca), free(cb), free(ba), free(bb);
    }
    if (cancelled) {
        for (int s = 0; s < S; s++)
            FreeScenario(&sc[s]);
        free(isc);
        SetStatus(app, "Diode optimiser cancelled (diodes unchanged)");
        return;
    }
    float e_mean = 0, e_base = 0;
    for (int s = 0; s < S; s++)
        for (int i = 0; i < ns; i++)
            e_mean += sc[s].so[i].energy;
    e_mean /= S;
    for (int i = 0; i < ns; i++)
        e_base += sc[0].so[i].energy;

    // Write the layout (from the base scenario) into the project
    ClearAllBypassDiodes(app);
    StrOpt *so = sc[0].so;
    for (int i = 0; i < ns; i++)
        for (int j = 0; j < so[i].niv; j++)
            AddBypassDiode(app, app->cells[so[i].cell[so[i].iv[j].a]].id, app->cells[so[i].cell[so[i].iv[j].b]].id);
    // Keep each string's layout as (a,b) lists for the held-out test
    static int lay_a[64][MAX_CELLS_PER_STRING], lay_b[64][MAX_CELLS_PER_STRING], lay_n[64];
    for (int i = 0; i < ns && i < 64; i++) {
        lay_n[i] = so[i].niv;
        for (int j = 0; j < so[i].niv; j++)
            lay_a[i][j] = so[i].iv[j].a, lay_b[i][j] = so[i].iv[j].b;
    }
    for (int s = 0; s < S; s++)
        FreeScenario(&sc[s]);

    // Held-out Monte Carlo test: unseen randomised scenarios, gain of the layout vs no diodes
    int runs = app->diode_opt.mc_runs > 0 ? app->diode_opt.mc_runs : 0, done = 0;
    float g_sum = 0, g_min = 1e30f, g_list[64];
    srand(20270822);
    for (int r = 0; r < runs && r < 64 && !cancelled && isc; r++) {
        RandomiseScenario(app, &saved, isc);
        Scenario sv;
        char lab[64];
        snprintf(lab, sizeof(lab), " - held-out test %d/%d", r + 1, runs);
        int pr = PrepScenario(app, dm, max_seg, lab, &sv);
        *rs = saved;
        g_isc_scale = NULL;
        if (pr) {
            cancelled = (pr == 1);
            break;
        }
        float en = sv.e0, ew = 0;
        for (int i = 0; i < sv.ns && i < 64; i++) {
            for (int j = 0; j < lay_n[i]; j++)
                InsertDiode(&sv.oc, &sv.so[i], lay_a[i][j], lay_b[i][j]);
            ew += sv.so[i].energy;
        }
        g_list[done++] = ew - en;
        g_sum += ew - en;
        if (ew - en < g_min) g_min = ew - en;
        FreeScenario(&sv);
        cancelled = Cancelled();
    }
    *rs = saved;
    free(isc);
    // 10th percentile of the held-out gains
    float p10 = 0;
    if (done > 0) {
        for (int x = 1; x < done; x++)
            for (int y = x; y > 0 && g_list[y] < g_list[y - 1]; y--) {
                float tmp = g_list[y];
                g_list[y] = g_list[y - 1];
                g_list[y - 1] = tmp;
            }
        p10 = g_list[(int)floorf(0.1f * (done - 1))];
    }

    // Report
    char *rep = app->diode_opt_report;
    size_t cap = sizeof(app->diode_opt_report);
    int len = 0;
#define REP(...)                                                                                                      \
    do {                                                                                                              \
        if (len < (int)cap) len += snprintf(rep + len, cap - len, __VA_ARGS__);                                       \
    } while (0)
    REP("%s diodes, %s. Short-diode search (dynamic programming)\n", dm->short_name,
        rs->use_log ? "race plan" : "constant speed");
    if (e0 < 1.0f) {
        REP("Route energy is 0 Wh even without diodes, so nothing can be compared. Check the MPPT settings.\n");
    } else {
        REP("Route energy %.0f Wh (%+.0f vs no diodes)\n", e_base, e_base - e0);
        REP("%d diodes, every wired cell inside exactly one diode of <= %d cells", total, L);
        REP(" (lengths:");
        for (int l = 1; l < 16; l++)
            if (lens[l]) REP(" %dx%d", lens[l], l);
        REP(")\n");
        if (uncovered) REP("WARNING: %d cells could not be covered under the placement rules\n", uncovered);
        if (kh >= 100000)
            REP("Hotspot: no limit set (Rev Vbr / reverse limits are 0)\n");
        else if (app->sim_settings.rev_model == 1)
            REP("Hotspot (measured reverse I-V, %.2f mA * V^%.2f): a dark cell sees at most %.2f V reverse, "
                "%.1f W through its breakdown paths (limits %.2f V, %.1f W allow <= %d cells per diode%s)\n",
                app->sim_settings.rev_pk_ma, app->sim_settings.rev_pn, HotspotReverseV(app, L), HotspotShadedW(app, L),
                app->sim_settings.rev_vlim, app->sim_settings.rev_max_w, kh,
                kh < app->diode_opt.dp_max_cells ? ", stricter than Max cells" : "");
        else
            REP("Hotspot: a shaded cell reaches at most %.1f V reverse before its diode turns on, below Rev Vbr "
                "%.1f V (breakdown rule allows <= %d cells per diode%s)\n",
                HotspotReverseV(app, L), app->sim_settings.rev_vbr, kh,
                kh < app->diode_opt.dp_max_cells ? ", stricter than Max cells" : "");
        REP("  total heat in a partly shaded cell up to about %.0f W%s\n", HotspotWorstW(app, L),
            app->sim_settings.rev_model == 1 ? " (its own photocurrent, spread over its lit area)" : "");
        if (total > budget) REP("NOTE: %d diodes exceeds the budget of %d (covering every cell needs them)\n", total,
                                budget);
        REP("Optimised on the mean of %d scenarios (base + %d randomised): %+.0f Wh vs no diodes; %d round%s "
            "at most\n",
            S, S - 1, e_mean - e0_mean, rounds_max, rounds_max == 1 ? "" : "s");
        REP("Splitting a diode must earn the keep threshold, %.0f Wh (%.2f%% of the race)\n", lambda, pct);
        if (done > 0)
            REP("Held-out test, %d unseen scenarios: gain vs no diodes mean %+.0f Wh, 10th percentile %+.0f, worst "
                "%+.0f\n",
                done, g_sum / done, p10, g_min);
        REP("Exact for its fixed operating currents each round; the rounds settle on a very good layout, not a "
            "proven global optimum.\n");
        REP("Max %d cells per diode (%.0f V rating)\n", max_seg, dm->vr_max);
        if (DiodeMaxSpanM(app) < 1e8f)
            REP("Wiring cap: span wire <= %.0f mV at Imp, so diodes reach at most %.2f m cell to cell (%d AWG)\n",
                app->diode_opt.wire_max_mv, DiodeMaxSpanM(app), app->diode_opt.wire_awg);
        REP("Each diode joins two cells in one row or column (within %.0f mm) or next to each other in the string\n",
            app->diode_opt.line_tol_mm);
        REP("%s", gains);
    }
    REP("Cell ranges: Wire tab > Export Spec Sheet\n");
#undef REP
    RunRouteSimulation(app);
    SetStatus(app, "Diode optimiser: %d diodes placed, %+.0f Wh vs no diodes (Import tab > Save Project to keep)", total,
              app->route_results.total_wh - e0);
}

void RunDiodeOptimizer(AppState *app) {
    int wired = 0;
    for (int s = 0; s < app->string_count; s++)
        if (app->strings[s].cell_count >= 2) wired++;
    if (app->cell_count == 0 || !app->mesh_loaded || wired == 0) {
        SetStatus(app, "Diode optimiser: wire at least one string of 2+ cells first (Wire tab)");
        snprintf(app->diode_opt_report, sizeof(app->diode_opt_report),
                 "Nothing to optimise: no wired strings.\nWire the array in the Wire tab first.\n");
        return;
    }
    int dmi = app->sim_settings.diode_model;
    if (dmi < 0 || dmi >= DIODE_MODEL_COUNT) dmi = 1;
    const DiodeModel *dm = &DIODE_MODELS[dmi];
    int budget = app->diode_opt.max_diodes;
    if (budget > MAX_BYPASS_DIODES) budget = MAX_BYPASS_DIODES;
    if (budget < 0) budget = 0;

    // Longest segment the diode's reverse rating allows (cold-morning Voc at 10 C)
    float voc_cold = app->cell.voc * (1.0f + 0.0027f * 15.0f);
    int max_seg = dm->vr_max < 1e6f ? (int)floorf(dm->vr_max / voc_cold) : 100000;
    if (max_seg < 1) max_seg = 1;

    RunDiodeOptimizerDP(app, dm, max_seg, budget);
}
