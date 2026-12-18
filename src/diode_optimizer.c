// Bypass diode placement optimiser.
//
// Works on the strings exactly as wired. Each string is a chain of "blocks" (runs of
// consecutive cells), each either covered by one bypass diode or not.
// 1. Run the route scenario once and cache every step's per-cell irradiance and air
//    temperature (shading does not depend on the diodes, so the ray casts happen once).
// 2. Per string, cache each step's cell voltages on a current grid as prefix sums, so
//    any run of cells' summed voltage is one subtraction.
// 3. Greedy: every string starts with no diodes. Each step adds the single diode with
//    the largest race-energy gain, anywhere allowed - including inside an existing diode
//    (nested) - until nothing gains diode_opt.min_gain_wh or the budget is used. Each
//    diode joins two cells of the string in one row or column, or next to each other in
//    the string (CellsDiodePair), within the length and leads-per-cell limits, and spans
//    no more cells than its
//    reverse-voltage rating allows. Strings
//    are coupled only through the shared budget (each has its own MPPT).
// 4. Clean-up: remove diodes that later ones made useless, then fill again.
// Energies use the same physics as the route sim (bypass_model.c, wiring resistance,
// MPPT model) on a coarser current grid; the final layout is re-run through the normal
// route sim for the reported numbers.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "app.h"
#include "simulation/bypass_model.h"

#define OPT_K 80
#define OPT_MAX_IV MAX_BYPASS_DIODES // diodes per string
#define OPT_EPS_WH 0.01f // gains below this are noise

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
    int n_pairs;
    Iv iv[OPT_MAX_IV];
    int niv;
    // best single addition, valid for the current set
    bool cand_ok;
    int cand_p, cand_q;
    float cand_gain;
} StrOpt;

typedef struct {
    AppState *app;
    const DiodeModel *dm;
    float fixed_vf;
    const float *w;
    int max_seg;
    int max_leads; // diode leads per cell, 0 = no limit
    int per_lead;  // diodes per cell lead (>= 1)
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
        out[k] = BypassSim_SegmentVoltage(G, di, OPT_K, k * di, oc->dm, oc->fixed_vf, tc, NULL, NULL);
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

// Adding [p,q] keeps every cell within the diode-lead limit. Each diode puts one lead on
// its first and one on its last cell (both on the cell when it spans one cell).
// Also at most per_lead diodes per cell lead: diodes starting at p share the lead before p,
// diodes ending at q the lead after q.
static bool LeadsFit(const OptCtx *oc, const StrOpt *so, int p, int q) {
    int nin = 0, nout = 0;
    for (int i = 0; i < so->niv; i++)
        nin += so->iv[i].a == p, nout += so->iv[i].b == q;
    if (nin >= oc->per_lead || nout >= oc->per_lead) return false;
    if (oc->max_leads <= 0) return true;
    int np = (p == q) ? 2 : 1, nq = (p == q) ? 0 : 1;
    for (int i = 0; i < so->niv; i++) {
        const Iv *v = &so->iv[i];
        np += (v->a == p) + (v->b == p);
        if (p != q) nq += (v->a == q) + (v->b == q);
    }
    return np <= oc->max_leads && nq <= oc->max_leads;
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

// Pass a contents change dG up from diode `cur` to the top; returns the string voltage
static void Climb(const OptCtx *oc, const StrOpt *so, int t, int cur, float *dG, float *V) {
    float Gn[OPT_K], En[OPT_K];
    while (cur >= 0) {
        const Iv *v = &so->iv[cur];
        const float *G = v->G + (size_t)t * OPT_K, *E = v->E + (size_t)t * OPT_K;
        for (int k = 0; k < OPT_K; k++)
            Gn[k] = G[k] + dG[k];
        DiodeClamp(oc, so, t, v->a, v->b, Gn, En);
        for (int k = 0; k < OPT_K; k++)
            dG[k] = En[k] - E[k];
        cur = v->parent;
    }
    const float *Vt = so->Vtot + (size_t)t * OPT_K;
    for (int k = 0; k < OPT_K; k++)
        V[k] = Vt[k] + dG[k];
}

// Race energy with a new diode over [p, q] (parent par)
static float InsertEnergy(const OptCtx *oc, const StrOpt *so, int p, int q, int par) {
    int kids[OPT_MAX_IV], nk = 0;
    for (int i = 0; i < so->niv; i++)
        if (so->iv[i].parent == par && Inside(so->iv[i].a, so->iv[i].b, p, q)) kids[nk++] = i;
    float R[OPT_K], Gx[OPT_K], Ex[OPT_K], dK[OPT_K], dG[OPT_K], V[OPT_K];
    double e = 0;
    for (int t = 0; t < so->steps; t++) {
        Raw(so, t, p, q, R);
        memset(dK, 0, sizeof(dK));
        for (int j = 0; j < nk; j++)
            AddD(so, t, kids[j], 1.0f, dK);
        for (int k = 0; k < OPT_K; k++)
            Gx[k] = R[k] + dK[k];
        DiodeClamp(oc, so, t, p, q, Gx, Ex);
        for (int k = 0; k < OPT_K; k++)
            dG[k] = (Ex[k] - R[k]) - dK[k];
        Climb(oc, so, t, par, dG, V);
        e += StepNet(oc, so, t, V) * oc->w[t];
    }
    return (float)e;
}

// Race energy without diode x (its inner diodes move up to x's parent)
static float RemoveEnergy(const OptCtx *oc, const StrOpt *so, int x) {
    float dG[OPT_K], V[OPT_K];
    double e = 0;
    for (int t = 0; t < so->steps; t++) {
        memset(dG, 0, sizeof(dG));
        for (int i = 0; i < so->niv; i++)
            if (so->iv[i].parent == x) AddD(so, t, i, 1.0f, dG);
        AddD(so, t, x, -1.0f, dG);
        Climb(oc, so, t, so->iv[x].parent, dG, V);
        e += StepNet(oc, so, t, V) * oc->w[t];
    }
    return (float)e;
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
    so->cand_ok = false;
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
    so->cand_ok = false;
}

// Cells of the string not inside any diode yet
static int MarkUncovered(const StrOpt *so, bool *unc) {
    for (int c = 0; c < so->n; c++)
        unc[c] = true;
    for (int i = 0; i < so->niv; i++)
        for (int c = so->iv[i].a; c <= so->iv[i].b; c++)
            unc[c] = false;
    int k = 0;
    for (int c = 0; c < so->n; c++)
        k += unc[c];
    return k;
}

// Cheapest diode that brings uncovered cells under a diode: best race-energy gain (it may be
// slightly negative: diode leakage), counting 0.05 Wh per newly covered cell so fewer, wider
// diodes win near-ties. Sets cand_p/cand_q (-1: none possible).
static void BestCover(const OptCtx *oc, StrOpt *so, const bool *unc) {
    so->cand_gain = -1e30f;
    so->cand_p = so->cand_q = -1;
    float best = -1e30f;
    for (int p = 0; p < so->n; p++)
        for (int q = p; q < so->n; q++) {
            int newc = 0;
            for (int c = p; c <= q; c++)
                newc += unc[c];
            if (!newc) continue;
            int par;
            if (!DiodeAllowed(oc, so, p, q) || !LeadsFit(oc, so, p, q) || !FitsSet(so, p, q, &par)) continue;
            float g = InsertEnergy(oc, so, p, q, par) - so->energy;
            float score = g + 0.05f * newc;
            if (score > best) best = score, so->cand_gain = g, so->cand_p = p, so->cand_q = q;
        }
    so->cand_ok = false; // BestInsert's cache no longer holds
}

// Best single diode to add to this string (gain in Wh)
static void BestInsert(const OptCtx *oc, StrOpt *so) {
    so->cand_ok = true;
    so->cand_gain = -1e30f;
    so->cand_p = so->cand_q = -1;
    for (int p = 0; p < so->n; p++)
        for (int q = p; q < so->n; q++) {
            int par;
            if (!DiodeAllowed(oc, so, p, q) || !LeadsFit(oc, so, p, q) || !FitsSet(so, p, q, &par)) continue;
            float g = InsertEnergy(oc, so, p, q, par) - so->energy;
            if (g > so->cand_gain) so->cand_gain = g, so->cand_p = p, so->cand_q = q;
        }
}

static int Nested(const StrOpt *so) {
    int k = 0;
    for (int i = 0; i < so->niv; i++)
        if (so->iv[i].parent >= 0) k++;
    return k;
}

static void FreeStr(StrOpt *so) {
    free(so->cell);
    free(so->touch);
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
    RouteSimSettings *rs = &app->route_settings;
    int dmi = app->sim_settings.diode_model;
    if (dmi < 0 || dmi >= DIODE_MODEL_COUNT) dmi = 1;
    const DiodeModel *dm = &DIODE_MODELS[dmi];
    int budget = app->diode_opt.max_diodes;
    if (budget > MAX_BYPASS_DIODES) budget = MAX_BYPASS_DIODES;
    if (budget < 0) budget = 0;
    float min_gain = app->diode_opt.min_gain_wh > 0.05f ? app->diode_opt.min_gain_wh : 0.05f;

    // 1. Cache the race's per-cell irradiance
    StepCache cache = {app->cell_count, 0, 0, NULL, NULL, NULL};
    RouteSimResults dummy;
    if (!RouteSimCore(app, rs->use_log ? false : rs->use_profile, rs->use_log ? 0 : rs->speed_kmh, &dummy,
                      "Diode optimiser: tracing the race (esc)", true, CacheSink, &cache) ||
        cache.steps == 0) {
        free(cache.poa);
        free(cache.w);
        free(cache.amb);
        SetStatus(app, cache.steps == 0 ? "Diode optimiser: no daylight steps" : "Diode optimiser cancelled");
        return;
    }

    CellPreset *preset = &app->cell;
    CellReverseModel rev = {app->sim_settings.rev_rsh, app->sim_settings.rev_vbr, app->sim_settings.rev_a,
                            app->sim_settings.rev_m};

    // Longest segment the diode's reverse rating allows (cold-morning Voc at 10 C)
    float voc_cold = preset->voc * (1.0f + 0.0027f * 15.0f);
    int max_seg = dm->vr_max < 1e6f ? (int)floorf(dm->vr_max / voc_cold) : 100000;
    if (max_seg < 1) max_seg = 1;
    OptCtx oc = {app,     dm, app->cell.bypass_v_drop, cache.w, max_seg, app->diode_opt.max_leads_per_cell,
                 app->diode_opt.max_diodes_per_lead > 0 ? app->diode_opt.max_diodes_per_lead : 1};

    // 2. Per-string caches (cells in series order, whatever gaps the order numbers have)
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
        if (o->touch && o->cell) {
            for (int p = 0; p < n; p++)
                for (int q = p + 1; q < n; q++)
                    if (CellsDiodePair(app, &app->cells[o->cell[p]], &app->cells[o->cell[q]], q == p + 1)) {
                        o->touch[(size_t)p * n + q] = o->touch[(size_t)q * n + p] = 1;
                        o->n_pairs++;
                    }
        }
        o->steps = cache.steps;
        o->wire_r = StringWiringResistance(app, str, NULL);
        o->pref = (float *)malloc((size_t)cache.steps * (n + 1) * OPT_K * sizeof(float));
        o->tpref = (float *)malloc((size_t)cache.steps * (n + 1) * sizeof(float));
        o->di = (float *)malloc(cache.steps * sizeof(float));
        o->Vtot = (float *)malloc((size_t)cache.steps * OPT_K * sizeof(float));
        if (!o->cell || !o->touch || !o->pref || !o->tpref || !o->di || !o->Vtot) {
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
                IVTrace_CreateCellTrace(&tr[i], preset->voc, preset->isc, preset->n_ideal, preset->series_r,
                                        poa_i / 1000.0f, tc);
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
        RecomputeTop(&oc, o);
        o->e_none = o->energy;
        ns++;
        Progress(app, "Diode optimiser: preparing strings (esc)", TextFormat("string %d/%d", ns, wired),
                 (float)ns / wired);
    }
    free(cache.poa);
    free(cache.amb);
    free(oc_buf);
    if (oom) {
        for (int i = 0; i < ns; i++)
            FreeStr(&so[i]);
        free(so);
        free(cache.w);
        SetStatus(app, "Diode optimiser: out of memory (try a longer time step)");
        return;
    }

    float e0 = 0;
    for (int i = 0; i < ns; i++)
        e0 += so[i].energy;

    // 3. Greedy placement: add the diode with the largest race-energy gain, anywhere
    //    allowed (nested inside another diode included), until nothing gains min_gain
    //    or the budget is used. 4. Then drop diodes that later additions made useless
    //    and fill again, until the set stops changing.
    int total = 0;
    int curve_n[MAX_BYPASS_DIODES + 4];
    float curve_e[MAX_BYPASS_DIODES + 4];
    int nc = 0;
    curve_n[nc] = 0;
    curve_e[nc++] = e0;
    float first_best = -1e30f; // best single diode from none (diagnostics)
    bool cancelled = false;
    for (int i = 0; i < ns && !cancelled; i++) {
        Progress(app, "Diode optimiser: scoring first diodes (esc)", TextFormat("string %d/%d", i + 1, ns),
                 (float)i / ns);
        BestInsert(&oc, &so[i]);
        if (so[i].cand_p >= 0 && so[i].cand_gain > first_best) first_best = so[i].cand_gain;
        cancelled = Cancelled();
    }
    int dropped = 0;
    for (int round = 0; round < 4 && !cancelled; round++) {
        int added = 0;
        while (!cancelled && total < budget) {
            int bi = -1;
            float best = -1e30f;
            for (int i = 0; i < ns; i++) {
                if (!so[i].cand_ok) BestInsert(&oc, &so[i]);
                if (so[i].cand_p >= 0 && so[i].cand_gain > best) best = so[i].cand_gain, bi = i;
            }
            if (bi < 0 || best < min_gain) break;
            if (!InsertDiode(&oc, &so[bi], so[bi].cand_p, so[bi].cand_q)) {
                so[bi].cand_p = -1; // could not store it: stop offering it
                continue;
            }
            total++;
            added++;
            float et = 0;
            for (int i = 0; i < ns; i++)
                et += so[i].energy;
            if (nc < MAX_BYPASS_DIODES + 4) {
                curve_n[nc] = total;
                curve_e[nc++] = et;
            }
            Progress(app, "Diode optimiser: placing diodes (esc)",
                     TextFormat("%d diodes, %+.0f Wh vs no diodes", total, et - e0),
                     (float)total / (budget > 0 ? budget : 1));
            cancelled = Cancelled();
        }
        // Clean-up: remove any diode the string now does as well or better without
        int removed = 0;
        for (int i = 0; i < ns && !cancelled; i++) {
            for (int x = 0; x < so[i].niv;) {
                if (RemoveEnergy(&oc, &so[i], x) > so[i].energy - OPT_EPS_WH) {
                    RemoveDiode(&oc, &so[i], x);
                    removed++;
                    total--;
                } else {
                    x++;
                }
            }
        }
        dropped += removed;
        if (removed == 0 && added == 0) break;
        if (removed == 0) break; // nothing freed: another fill would find the same
    }
    // 5. Every cell bypassable: add the cheapest diodes that cover cells still outside every
    //    diode (allowed pairs, nesting, leads and budget permitting)
    int cover_added = 0, uncovered = 0;
    {
        static bool unc[MAX_CELLS_PER_STRING];
        for (int i = 0; i < ns && !cancelled && app->diode_opt.cover_all; i++) {
            while (MarkUncovered(&so[i], unc) > 0 && total < budget) {
                BestCover(&oc, &so[i], unc);
                if (so[i].cand_p < 0 || !InsertDiode(&oc, &so[i], so[i].cand_p, so[i].cand_q)) break;
                total++;
                cover_added++;
                Progress(app, "Diode optimiser: covering every cell (esc)",
                         TextFormat("string %d/%d, %d diodes added", i + 1, ns, cover_added), (float)i / ns);
                cancelled = Cancelled();
                if (cancelled) break;
            }
        }
        for (int i = 0; i < ns; i++)
            uncovered += MarkUncovered(&so[i], unc);
    }
    if (cancelled) {
        for (int i = 0; i < ns; i++)
            FreeStr(&so[i]);
        free(so);
        free(cache.w);
        SetStatus(app, "Diode optimiser cancelled (diodes unchanged)");
        return;
    }
    int nested = 0;
    for (int i = 0; i < ns; i++)
        nested += Nested(&so[i]);

    // 6. Write the layout into the project
    float e_opt = 0;
    ClearAllBypassDiodes(app);
    char *rep = app->diode_opt_report;
    size_t cap = sizeof(app->diode_opt_report);
    int len = 0;
    for (int i = 0; i < ns; i++) {
        e_opt += so[i].energy;
        for (int j = 0; j < so[i].niv; j++)
            AddBypassDiode(app, app->cells[so[i].cell[so[i].iv[j].a]].id, app->cells[so[i].cell[so[i].iv[j].b]].id);
    }
#define REP(...)                                                                                                      \
    do {                                                                                                              \
        if (len < (int)cap) len += snprintf(rep + len, cap - len, __VA_ARGS__);                                       \
    } while (0)
    REP("%s diodes, %s\n", dm->short_name, rs->use_log ? "race plan" : "constant speed");
    if (e0 < 1.0f) {
        float v = MpptVinMinTooHigh(app);
        REP("Route energy is 0 Wh even without diodes,\nso nothing can be compared.\n");
        if (v > 0)
            REP("MPPT Vin min (%.0f V) is above your strings' working voltage (~%.0f V): they never reach the MPPT. "
                "TPEE input minimum is 6 V (the battery minimum is a different setting).\n",
                app->sim_settings.mppt_vin_min, v);
        else
            REP("Check the MPPT and battery settings (advanced).\n");
    } else if (total == 0) {
        REP("No diode placement raises route energy\nby %.1f Wh or more.\n", min_gain);
        REP("Best single change: %+.1f Wh over the race\n", first_best > -1e29f ? first_best : 0.0f);
        float worst = 1.0f;
        for (int i = 0; i < ns; i++)
            if (so[i].sun_max > 0 && so[i].sun_min / so[i].sun_max < worst) worst = so[i].sun_min / so[i].sun_max;
        REP("Least-lit cell gets %.0f%% of the best-lit\n", worst * 100.0f);
        REP("cell's sunlight in its string: too little\nmismatch for a diode to pay for itself.\n");
    } else {
        REP("Route energy %.0f Wh (%+.0f vs no diodes)\n", e_opt, e_opt - e0);
        REP("%d diodes, %d of them nested inside another\n", total, nested);
        REP("Max %d cells per diode (%.0f V rating)\n", max_seg, dm->vr_max);
        if (dropped) REP("Clean-up removed %d made useless by later ones\n", dropped);
        if (cover_added) REP("%d diodes added so every cell is bypassable\n", cover_added);
        if (app->diode_opt.cover_all && uncovered == 0) REP("Every wired cell is inside a diode\n");
        if (uncovered) REP("%d cells still have no diode (rules, leads or budget)\n", uncovered);
        if (total >= budget) REP("Budget of %d used: raise it to try more\n", budget);
        // Gain curve: race energy after the greedy step that reached each diode count
        REP("Gain by diode count (n: Wh):");
        int marks[] = {0, 1, 2, 5, 10, 15, 20, 30, 40, 60, 80, 100};
        int last_printed = -1;
        for (int m = 0; m < (int)(sizeof(marks) / sizeof(marks[0])); m++) {
            int idx = -1;
            for (int c = 0; c < nc; c++)
                if (curve_n[c] <= marks[m]) idx = c;
            if (idx < 0 || idx == last_printed) continue;
            REP(" %d:%+.0f", curve_n[idx], curve_e[idx] - e0);
            last_printed = idx;
        }
        if (last_printed != nc - 1) REP(" %d:%+.0f", curve_n[nc - 1], curve_e[nc - 1] - e0);
        REP("\n");
    }
    if (app->diode_opt.max_len_m > 0)
        REP("Each diode joins two cells in one row or column (within %.0f mm) or next to each other in the "
            "string, at most %.2f m apart:\n",
            app->diode_opt.line_tol_mm, app->diode_opt.max_len_m);
    else
        REP("Each diode joins two cells in one row or column (within %.0f mm) or next to each other in the "
            "string:\n",
            app->diode_opt.line_tol_mm);
    REP("At most %d diode%s per cell lead\n", oc.per_lead, oc.per_lead == 1 ? "" : "s");
    if (oc.max_leads > 0) REP("At most %d diode leads per cell\n", oc.max_leads);
    for (int i = 0; i < ns; i++) {
        int d = so[i].niv;
        if (d) REP("S%d (%d cells, %d allowed pairs): %d diodes, %+.0f Wh\n", app->strings[so[i].sid].id, so[i].n,
                   so[i].n_pairs, d, so[i].energy - so[i].e_none);
        else REP("S%d (%d cells, %d allowed pairs): no diodes\n", app->strings[so[i].sid].id, so[i].n,
                 so[i].n_pairs);
    }
    REP("Cell ranges: Wire tab > Export Spec Sheet\n");
#undef REP

    for (int i = 0; i < ns; i++)
        FreeStr(&so[i]);
    free(so);
    free(cache.w);

    // Full-resolution numbers for the new layout
    RunRouteSimulation(app);
    if (total > 0)
        SetStatus(app, "Diode optimiser: %d diodes placed, %+.0f Wh vs no diodes (Import tab > Save Project to keep)",
                  total, e_opt - e0);
    else
        SetStatus(app, "Diode optimiser: no diode placement raises route energy for this wiring (see report)");
}
