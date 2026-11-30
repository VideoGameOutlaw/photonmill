#pragma once
#include <vector>
#include "vecmath.h"

namespace pm {

// Four-wide bounding volume hierarchy collapsed from a binned SAH binary tree.
class Bvh {
public:
    struct Node {
        float lo[3][4], hi[3][4];
        int32_t child[4];  // >= 0 inner node, < 0 leaf: ~first
        int32_t count[4];  // primitives in a leaf, 0 for inner, -1 for an empty slot
    };
    void build(const std::vector<Aabb>& boxes);
    const std::vector<uint32_t>& order() const { return order_; }
    const std::vector<Node>& nodes() const { return nodes_; }
    const Aabb& bounds() const { return bounds_; }

    // leaf(orderIndex, ray) tests one primitive, shrinks ray.tmax on a hit and returns true to
    // stop the whole traversal (any-hit queries).
    template <class F>
    bool traverse(Ray& ray, F&& leaf) const {
        if (nodes_.empty()) return false;
        const float o[3] = {ray.o.x, ray.o.y, ray.o.z};
        float inv[3];
        int neg[3];
        for (int a = 0; a < 3; ++a) {
            float d = ray.d[a];
            inv[a] = 1.0f / (std::fabs(d) > 1e-12f ? d : std::copysign(1e-12f, d));
            neg[a] = inv[a] < 0;
        }
        struct Entry { int32_t node, count; float t; };
        Entry stack[128];
        int sp = 0;
        stack[sp++] = {0, 0, 0.0f};
        while (sp > 0) {
            Entry e = stack[--sp];
            if (e.t > ray.tmax) continue;
            if (e.count > 0) {
                for (int i = 0; i < e.count; ++i)
                    if (leaf(uint32_t(~e.node + i), ray)) return true;
                continue;
            }
            const Node& n = nodes_[e.node];
            float tn[4], tf[4];
            for (int k = 0; k < 4; ++k) { tn[k] = 0; tf[k] = ray.tmax; }
            for (int a = 0; a < 3; ++a) {
                const float* nearp = neg[a] ? n.hi[a] : n.lo[a];
                const float* farp = neg[a] ? n.lo[a] : n.hi[a];
                for (int k = 0; k < 4; ++k) {
                    float t0 = (nearp[k] - o[a]) * inv[a];
                    float t1 = (farp[k] - o[a]) * inv[a] * 1.0000004f;
                    tn[k] = t0 > tn[k] ? t0 : tn[k];
                    tf[k] = t1 < tf[k] ? t1 : tf[k];
                }
            }
            // Push the hit children sorted far to near.
            int hits[4], nh = 0;
            for (int k = 0; k < 4; ++k) {
                if (n.count[k] < 0 || !(tn[k] <= tf[k])) continue;
                int j = nh++;
                while (j > 0 && tn[hits[j - 1]] < tn[k]) { hits[j] = hits[j - 1]; --j; }
                hits[j] = k;
            }
            for (int j = 0; j < nh; ++j) stack[sp++] = {n.child[hits[j]], n.count[hits[j]], tn[hits[j]]};
        }
        return false;
    }

private:
    std::vector<Node> nodes_;
    std::vector<uint32_t> order_;
    Aabb bounds_;
};

}  // namespace pm
