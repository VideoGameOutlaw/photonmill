#include "bvh.h"
#include <numeric>

namespace pm {

namespace {
struct BinNode {
    Aabb box;
    int left = -1, right = -1;
    int first = 0, count = 0;
};
struct Builder {
    const std::vector<Aabb>& boxes;
    std::vector<uint32_t>& order;
    std::vector<V3> centers;
    std::vector<BinNode> nodes;

    int build(int first, int count, int depth) {
        int id = int(nodes.size());
        nodes.push_back({});
        Aabb box, cb;
        for (int i = first; i < first + count; ++i) {
            box.grow(boxes[order[i]]);
            cb.grow(centers[order[i]]);
        }
        nodes[id].box = box;
        nodes[id].first = first;
        nodes[id].count = count;
        if (count <= 1) return id;
        constexpr int kBins = 16;
        float best = kInf;
        int bestAxis = -1, bestBin = 0;
        for (int ax = 0; ax < 3; ++ax) {
            float lo = cb.lo[ax], ext = cb.hi[ax] - lo;
            if (!(ext > 1e-9f)) continue;
            Aabb bb[kBins];
            int bc[kBins] = {};
            for (int i = first; i < first + count; ++i) {
                int b = std::min(kBins - 1, int((centers[order[i]][ax] - lo) / ext * kBins));
                bb[b].grow(boxes[order[i]]);
                ++bc[b];
            }
            float ra[kBins];
            int rc[kBins];
            Aabb acc;
            int n = 0;
            for (int b = kBins - 1; b > 0; --b) {
                acc.grow(bb[b]);
                n += bc[b];
                ra[b] = acc.area();
                rc[b] = n;
            }
            acc = Aabb();
            n = 0;
            for (int b = 0; b < kBins - 1; ++b) {
                acc.grow(bb[b]);
                n += bc[b];
                if (n == 0 || rc[b + 1] == 0) continue;
                float cost = acc.area() * n + ra[b + 1] * rc[b + 1];
                if (cost < best) { best = cost; bestAxis = ax; bestBin = b; }
            }
        }
        float leafCost = box.area() * count;
        float splitCost = best + box.area() * 0.6f;
        if (bestAxis < 0 || (count <= 4 && leafCost <= splitCost)) {
            if (count <= 8) return id;
        }
        int mid;
        if (bestAxis >= 0 && depth < 48) {
            float lo = cb.lo[bestAxis], ext = cb.hi[bestAxis] - lo;
            auto it = std::partition(order.begin() + first, order.begin() + first + count, [&](uint32_t p) {
                return std::min(kBins - 1, int((centers[p][bestAxis] - lo) / ext * kBins)) <= bestBin;
            });
            mid = int(it - order.begin());
        } else mid = first + count / 2;
        if (mid == first || mid == first + count) mid = first + count / 2;
        int l = build(first, mid - first, depth + 1);
        int r = build(mid, first + count - mid, depth + 1);
        nodes[id].left = l;
        nodes[id].right = r;
        nodes[id].count = 0;
        return id;
    }
};
}  // namespace

void Bvh::build(const std::vector<Aabb>& boxes) {
    nodes_.clear();
    order_.resize(boxes.size());
    bounds_ = Aabb();
    if (boxes.empty()) return;
    std::iota(order_.begin(), order_.end(), 0u);
    Builder b{boxes, order_, {}, {}};
    b.centers.reserve(boxes.size());
    for (const auto& x : boxes) b.centers.push_back(x.center());
    b.nodes.reserve(boxes.size() * 2);
    b.build(0, int(boxes.size()), 0);
    bounds_ = b.nodes[0].box;

    struct Job { int bin; int out; };
    std::vector<Job> jobs{{0, 0}};
    nodes_.push_back({});
    while (!jobs.empty()) {
        Job j = jobs.back();
        jobs.pop_back();
        int kids[4], n = 0;
        if (b.nodes[j.bin].left < 0) kids[n++] = j.bin;
        else { kids[n++] = b.nodes[j.bin].left; kids[n++] = b.nodes[j.bin].right; }
        // Greedily open the child with the largest area until four slots are used.
        while (n < 4) {
            int pick = -1;
            float area = -1;
            for (int k = 0; k < n; ++k) {
                const auto& c = b.nodes[kids[k]];
                if (c.left >= 0 && c.box.area() > area) { area = c.box.area(); pick = k; }
            }
            if (pick < 0) break;
            int c = kids[pick];
            kids[pick] = b.nodes[c].left;
            kids[n++] = b.nodes[c].right;
        }
        Node out;
        for (int k = 0; k < 4; ++k) {
            const bool used = k < n;
            for (int a = 0; a < 3; ++a) {
                out.lo[a][k] = used ? b.nodes[kids[k]].box.lo[a] : kInf;
                out.hi[a][k] = used ? b.nodes[kids[k]].box.hi[a] : -kInf;
            }
            out.child[k] = 0;
            out.count[k] = -1;
            if (!used) continue;
            const auto& c = b.nodes[kids[k]];
            if (c.left < 0) {
                out.child[k] = ~c.first;
                out.count[k] = c.count;
            } else {
                out.child[k] = int32_t(nodes_.size());
                out.count[k] = 0;
                nodes_.push_back({});
                jobs.push_back({kids[k], out.child[k]});
            }
        }
        nodes_[j.out] = out;
    }
}

}  // namespace pm
