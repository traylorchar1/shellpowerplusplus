// Bounding volume hierarchy for ray casts against the vehicle mesh (see raycast.h).

#include "raycast.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "raymath.h"

#define BVH_LEAF_TRIS 4
#define BVH_STACK 256
#define BVH_MIDPOINT_DEPTH 48 // deeper than this, split evenly (keeps the tree shallow)
#define RAYLIB_EPSILON 0.000001f // GetRayCollisionTriangle's tolerance

typedef struct {
    float bmin[3], bmax[3];
    int left;  // interior: left child index; leaf: -1
    int start; // interior: right child index; leaf: first triangle (build order)
    int count; // leaf: triangle count
} BvhNode;

struct MeshBvh {
    BvhNode *nodes;
    int nnodes;
    float *v; // 9 floats per triangle (a, b, c), in build order
    int ntri;
};

typedef struct {
    float c[3];              // centroid
    float bmin[3], bmax[3];  // triangle bounds
    int id;
} TriRef;

int BvhTriangleCount(const MeshBvh *bvh) { return bvh ? bvh->ntri : 0; }

static void Grow(float *bmin, float *bmax, const float *lo, const float *hi) {
    for (int k = 0; k < 3; k++) {
        if (lo[k] < bmin[k]) bmin[k] = lo[k];
        if (hi[k] > bmax[k]) bmax[k] = hi[k];
    }
}

// Recursive build over refs[lo, hi): split at the centroid-bounds midpoint of the
// longest axis (falls back to an even split when all centroids coincide, or deep in
// the tree, so the depth stays well under the traversal stack size).
static int Build(MeshBvh *b, TriRef *refs, int lo, int hi, int *cap, int depth) {
    if (b->nnodes == *cap) {
        *cap *= 2;
        BvhNode *nn = (BvhNode *)realloc(b->nodes, (size_t)(*cap) * sizeof(BvhNode));
        if (!nn) return -1;
        b->nodes = nn;
    }
    int idx = b->nnodes++;
    BvhNode node;
    for (int k = 0; k < 3; k++)
        node.bmin[k] = FLT_MAX, node.bmax[k] = -FLT_MAX;
    float cmin[3] = {FLT_MAX, FLT_MAX, FLT_MAX}, cmax[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (int i = lo; i < hi; i++) {
        Grow(node.bmin, node.bmax, refs[i].bmin, refs[i].bmax);
        Grow(cmin, cmax, refs[i].c, refs[i].c);
    }
    int n = hi - lo;
    if (n <= BVH_LEAF_TRIS) {
        node.left = -1, node.start = lo, node.count = n;
        b->nodes[idx] = node;
        return idx;
    }
    int axis = 0;
    for (int k = 1; k < 3; k++)
        if (cmax[k] - cmin[k] > cmax[axis] - cmin[axis]) axis = k;
    float mid = 0.5f * (cmin[axis] + cmax[axis]);
    int i = lo, j = hi - 1;
    while (i <= j) {
        if (refs[i].c[axis] < mid) i++;
        else {
            TriRef t = refs[i];
            refs[i] = refs[j];
            refs[j--] = t;
        }
    }
    int split = i;
    if (split == lo || split == hi || depth >= BVH_MIDPOINT_DEPTH) split = lo + n / 2;
    node.left = -1;
    node.start = 0, node.count = 0;
    b->nodes[idx] = node;
    int l = Build(b, refs, lo, split, cap, depth + 1);
    if (l < 0) return -1;
    int r = Build(b, refs, split, hi, cap, depth + 1);
    if (r < 0) return -1;
    b->nodes[idx].left = l;
    b->nodes[idx].start = r; // interior nodes reuse `start` as the right child
    return idx;
}

MeshBvh *BvhBuild(Model model) {
    int total = 0;
    for (int m = 0; m < model.meshCount; m++)
        if (model.meshes[m].vertices) total += model.meshes[m].triangleCount;
    if (total <= 0) return NULL;

    MeshBvh *b = (MeshBvh *)calloc(1, sizeof(MeshBvh));
    TriRef *refs = (TriRef *)malloc((size_t)total * sizeof(TriRef));
    float *src = (float *)malloc((size_t)total * 9 * sizeof(float));
    if (!b || !refs || !src) {
        free(b), free(refs), free(src);
        return NULL;
    }
    int t = 0;
    for (int m = 0; m < model.meshCount; m++) {
        Mesh mesh = model.meshes[m];
        if (!mesh.vertices) continue;
        const Vector3 *vd = (const Vector3 *)mesh.vertices;
        for (int i = 0; i < mesh.triangleCount; i++) {
            Vector3 p[3];
            for (int k = 0; k < 3; k++)
                p[k] = mesh.indices ? vd[mesh.indices[i * 3 + k]] : vd[i * 3 + k];
            float *dst = src + (size_t)t * 9;
            TriRef *r = &refs[t];
            for (int a = 0; a < 3; a++)
                r->bmin[a] = FLT_MAX, r->bmax[a] = -FLT_MAX;
            for (int k = 0; k < 3; k++) {
                float xyz[3] = {p[k].x, p[k].y, p[k].z};
                memcpy(dst + k * 3, xyz, sizeof(xyz));
                Grow(r->bmin, r->bmax, xyz, xyz);
            }
            for (int a = 0; a < 3; a++)
                r->c[a] = 0.5f * (r->bmin[a] + r->bmax[a]);
            r->id = t++;
        }
    }
    b->ntri = total;
    int cap = 2 * total / BVH_LEAF_TRIS + 16;
    b->nodes = (BvhNode *)malloc((size_t)cap * sizeof(BvhNode));
    if (!b->nodes || Build(b, refs, 0, total, &cap, 0) < 0) {
        free(refs), free(src), BvhFree(b);
        return NULL;
    }
    // Store triangles in leaf order so leaves read contiguous memory
    b->v = (float *)malloc((size_t)total * 9 * sizeof(float));
    if (!b->v) {
        free(refs), free(src), BvhFree(b);
        return NULL;
    }
    for (int i = 0; i < total; i++)
        memcpy(b->v + (size_t)i * 9, src + (size_t)refs[i].id * 9, 9 * sizeof(float));
    free(refs);
    free(src);
    return b;
}

void BvhFree(MeshBvh *bvh) {
    if (!bvh) return;
    free(bvh->nodes);
    free(bvh->v);
    free(bvh);
}

// Slab test: entry distance along the ray, or FLT_MAX when missed / beyond tmax
static float HitBox(const BvhNode *n, const float *o, const float *inv, float tmax) {
    float t0 = 0.0f, t1 = tmax;
    for (int k = 0; k < 3; k++) {
        float a = (n->bmin[k] - o[k]) * inv[k], c = (n->bmax[k] - o[k]) * inv[k];
        if (a > c) {
            float s = a;
            a = c;
            c = s;
        }
        if (a > t0) t0 = a;
        if (c < t1) t1 = c;
        if (t0 > t1) return FLT_MAX;
    }
    return t0;
}

RayCollision BvhRaycast(const MeshBvh *bvh, Ray ray, Matrix transform) {
    RayCollision best = {0};
    if (!bvh || bvh->nnodes == 0) return best;

    // Ray into mesh coordinates. The ray parameter t is unchanged by an affine map, so
    // distances and hit points come out exactly as raylib's world-space test gives them.
    Matrix inv = MatrixInvert(transform);
    Vector3 o = Vector3Transform(ray.position, inv);
    Matrix invLin = inv;
    invLin.m12 = invLin.m13 = invLin.m14 = 0;
    Vector3 d = Vector3Transform(ray.direction, invLin);
    // raylib rejects |det| < EPSILON in world units; det scales by det(transform)
    float detM = transform.m0 * (transform.m5 * transform.m10 - transform.m9 * transform.m6) -
                 transform.m4 * (transform.m1 * transform.m10 - transform.m9 * transform.m2) +
                 transform.m8 * (transform.m1 * transform.m6 - transform.m5 * transform.m2);
    float eps_det = RAYLIB_EPSILON / (fabsf(detM) > 1e-30f ? fabsf(detM) : 1e-30f);

    float of[3] = {o.x, o.y, o.z}, df[3] = {d.x, d.y, d.z}, invd[3];
    for (int k = 0; k < 3; k++)
        invd[k] = (fabsf(df[k]) > 1e-30f) ? 1.0f / df[k] : (df[k] >= 0 ? 1e30f : -1e30f);

    float tbest = FLT_MAX;
    int besttri = -1;
    int stack[BVH_STACK], sp = 0;
    if (HitBox(&bvh->nodes[0], of, invd, tbest) != FLT_MAX) stack[sp++] = 0;
    while (sp > 0) {
        const BvhNode *n = &bvh->nodes[stack[--sp]];
        if (HitBox(n, of, invd, tbest) == FLT_MAX) continue;
        if (n->left < 0) {
            for (int i = n->start; i < n->start + n->count; i++) {
                const float *p = bvh->v + (size_t)i * 9;
                // Moller-Trumbore, as in raylib's GetRayCollisionTriangle (no culling)
                float e1[3] = {p[3] - p[0], p[4] - p[1], p[5] - p[2]};
                float e2[3] = {p[6] - p[0], p[7] - p[1], p[8] - p[2]};
                float pv[3] = {df[1] * e2[2] - df[2] * e2[1], df[2] * e2[0] - df[0] * e2[2],
                               df[0] * e2[1] - df[1] * e2[0]};
                float det = e1[0] * pv[0] + e1[1] * pv[1] + e1[2] * pv[2];
                if (det > -eps_det && det < eps_det) continue;
                float invDet = 1.0f / det;
                float tv[3] = {of[0] - p[0], of[1] - p[1], of[2] - p[2]};
                float u = (tv[0] * pv[0] + tv[1] * pv[1] + tv[2] * pv[2]) * invDet;
                if (u < 0.0f || u > 1.0f) continue;
                float q[3] = {tv[1] * e1[2] - tv[2] * e1[1], tv[2] * e1[0] - tv[0] * e1[2],
                              tv[0] * e1[1] - tv[1] * e1[0]};
                float v = (df[0] * q[0] + df[1] * q[1] + df[2] * q[2]) * invDet;
                if (v < 0.0f || u + v > 1.0f) continue;
                float t = (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) * invDet;
                if (t > RAYLIB_EPSILON && t < tbest) tbest = t, besttri = i;
            }
        } else {
            // Visit the nearer child first so far boxes get culled by tbest
            int l = n->left, r = n->start;
            float tl = HitBox(&bvh->nodes[l], of, invd, tbest), tr = HitBox(&bvh->nodes[r], of, invd, tbest);
            // depth <= BVH_MIDPOINT_DEPTH + log2(triangles) < BVH_STACK / 2, so this never fills
            if (tl <= tr) {
                if (tr != FLT_MAX) stack[sp++] = r;
                if (tl != FLT_MAX) stack[sp++] = l;
            } else {
                if (tl != FLT_MAX) stack[sp++] = l;
                if (tr != FLT_MAX) stack[sp++] = r;
            }
        }
    }
    if (besttri < 0) return best;

    // World normal of the hit triangle: transform the mesh-space normal by the inverse
    // transpose (equals raylib's normalize(cross(edge1, edge2)) of world vertices)
    const float *p = bvh->v + (size_t)besttri * 9;
    Vector3 e1 = {p[3] - p[0], p[4] - p[1], p[5] - p[2]}, e2 = {p[6] - p[0], p[7] - p[1], p[8] - p[2]};
    Vector3 nl = Vector3CrossProduct(e1, e2);
    Vector3 nw = {inv.m0 * nl.x + inv.m1 * nl.y + inv.m2 * nl.z, inv.m4 * nl.x + inv.m5 * nl.y + inv.m6 * nl.z,
                  inv.m8 * nl.x + inv.m9 * nl.y + inv.m10 * nl.z};
    if (detM < 0) nw = Vector3Negate(nw);
    best.hit = true;
    best.distance = tbest;
    best.normal = Vector3Normalize(nw);
    best.point = Vector3Add(ray.position, Vector3Scale(ray.direction, tbest));
    return best;
}
