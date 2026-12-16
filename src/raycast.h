// Fast ray casts against the vehicle mesh: a bounding volume hierarchy (BVH) built once
// per mesh load, in the mesh's own coordinates, so rescaling/rotating the mesh needs no
// rebuild. Results match raylib's GetRayCollisionMesh (same Moller-Trumbore test, same
// tolerance, nearest hit, distance = ray parameter t) over all of the model's meshes.
#ifndef RAYCAST_H
#define RAYCAST_H

#include "raylib.h"

typedef struct MeshBvh MeshBvh;

// Build over every mesh in the model (vertex data must be on the CPU). NULL on failure.
MeshBvh *BvhBuild(Model model);
void BvhFree(MeshBvh *bvh);
int BvhTriangleCount(const MeshBvh *bvh);

// Nearest hit of a world-space ray against the mesh placed by `transform`
RayCollision BvhRaycast(const MeshBvh *bvh, Ray ray, Matrix transform);

#endif
