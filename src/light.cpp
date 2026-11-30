#include "light.h"

namespace pm {

V3 sampleCone(P2 u, float omc, const V3& axis) {
    float k = u.x * omc, c = 1 - k;
    float s = safeSqrt(k * (2 - k)), phi = 2 * kPi * u.y;
    return Frame(axis).toWorld(V3(s * std::cos(phi), s * std::sin(phi), c));
}

Spec emitted(const Light& l, const V3& n, const V3& w, const Waves& waves) {
    float c = dot(n, w);
    if (c <= 0 || (l.beam() && c < l.cosCone)) return Spec();
    return l.radiance.eval(waves);
}

static float sphereOneMinusCos(float r, float d) {
    float s2 = sqr(r / d);
    return s2 / (1 + safeSqrt(1 - s2));
}

bool sampleLight(const Light& l, const Geometry& g, const V3& p, P2 u, const Waves& w, LightSample& s) {
    const Prim& pr = g.prims[l.prim];
    if (l.shape == Shape::Quad) {
        const Quad& q = g.quads[pr.index];
        if (l.beam()) {
            // Choose a direction inside the cone and walk back to the emitter plane.
            V3 d = sampleCone(u, 1 - l.cosCone, q.n);
            s.wi = -d;
            float dn = dot(s.wi, q.n);
            s.dist = dot(q.p - p, q.n) / dn;
            if (!(s.dist > 0)) return false;
            V3 x = p + s.wi * s.dist - q.p;
            float a = dot(cross(x, q.v), q.n) / q.area, b = dot(cross(q.u, x), q.n) / q.area;
            if (a < 0 || a > 1 || b < 0 || b > 1) return false;
            s.pdf = conePdf(l.cosCone);
        } else {
            V3 x = q.p + q.u * u.x + q.v * u.y - p;
            float d2 = length2(x);
            s.dist = std::sqrt(d2);
            s.wi = x / s.dist;
            float c = -dot(s.wi, q.n);
            if (c <= 0) return false;
            s.pdf = d2 / (c * q.area);
        }
    } else {
        const Sphere& q = g.spheres[pr.index];
        V3 c = q.c - p;
        float d = length(c);
        if (d <= q.r) return false;
        float omc = sphereOneMinusCos(q.r, d);
        s.wi = sampleCone(u, omc, c / d);
        float b = dot(c, s.wi);
        s.dist = b - safeSqrt(q.r * q.r - (d * d - b * b));
        s.pdf = 1 / (2 * kPi * omc);
    }
    s.L = l.radiance.eval(w);
    return s.pdf > 0;
}

float lightPdf(const Light& l, const Geometry& g, const V3& p, const V3&, const V3& n, const V3& wi, float dist) {
    const Prim& pr = g.prims[l.prim];
    float c = -dot(n, wi);
    if (c <= 0) return 0;
    if (l.shape == Shape::Quad) {
        if (l.beam()) return c >= l.cosCone ? conePdf(l.cosCone) : 0;
        return dist * dist / (c * g.quads[pr.index].area);
    }
    const Sphere& q = g.spheres[pr.index];
    float d = length(q.c - p);
    return d > q.r ? 1 / (2 * kPi * sphereOneMinusCos(q.r, d)) : 0;
}

bool sampleEmission(const Light& l, const Geometry& g, P2 up, P2 ud, const V3& tc, float tr, const Waves& w, Emission& e) {
    const Prim& pr = g.prims[l.prim];
    if (l.shape == Shape::Quad) {
        const Quad& q = g.quads[pr.index];
        e.p = q.p + q.u * up.x + q.v * up.y;
        e.n = q.n;
        e.pdfPos = 1 / q.area;
    } else {
        const Sphere& q = g.spheres[pr.index];
        e.n = sphericalDir(1 - 2 * up.x, 2 * kPi * up.y);
        e.p = q.c + e.n * q.r;
        e.pdfPos = 1 / (4 * kPi * q.r * q.r);
    }
    if (l.beam()) {
        e.d = sampleCone(ud, 1 - l.cosCone, e.n);
        e.pdfDir = conePdf(l.cosCone);
    } else {
        V3 c = tc - e.p;
        float d = length(c);
        if (d > tr * 1.0001f) {
            float omc = sphereOneMinusCos(tr, d);
            e.d = sampleCone(ud, omc, c / d);
            e.pdfDir = 1 / (2 * kPi * omc);
        } else {
            V3 x = sampleCosine(ud.x, ud.y);
            e.d = Frame(e.n).toWorld(x);
            e.pdfDir = x.z * kInvPi;
        }
    }
    e.L = emitted(l, e.n, e.d, w);
    return e.pdfDir > 0 && !e.L.black();
}

V3 Environment::rgb(const V3& d) const {
    V3 c;
    if (d.y >= 0) {
        float t = std::pow(1 - d.y, 4.0f);
        c = zenith * (1 - t) + horizon * t;
    } else {
        float t = clampf(-d.y * 12, 0, 1);
        c = horizon * (1 - t) + ground * t;
    }
    if (sunCos <= 1 && dot(d, sunDir) >= sunCos) c += sunColor;
    return c * scale;
}
Spec Environment::eval(const V3& d, const Waves& w) const {
    const auto& b = IlluminantBasis::get();
    V3 c = b.coefficients(rgb(d));
    return b.basis[0].eval(w) * c.x + b.basis[1].eval(w) * c.y + b.basis[2].eval(w) * c.z;
}
void Environment::build() {
    sunDir = normalize(sunDir);
    f_.assign(W * H, 0);
    cdfCol_.assign((W + 1) * H, 0);
    cdfRow_.assign(H + 1, 0);
    double row = 0;
    std::vector<double> rows(H);
    for (int y = 0; y < H; ++y) {
        double s = 0;
        for (int x = 0; x < W; ++x) {
            double v = 0;
            for (int k = 0; k < 16; ++k) {
                float th = kPi * (y + ((k & 3) + 0.5f) / 4) / H, ph = 2 * kPi * (x + ((k >> 2) + 0.5f) / 4) / W;
                V3 d(std::sin(th) * std::cos(ph), std::cos(th), std::sin(th) * std::sin(ph));
                v += linearSrgbToXyz(rgb(d)).y / 16;
            }
            f_[y * W + x] = float(v + 1e-4 * scale);
            s += f_[y * W + x];
            cdfCol_[y * (W + 1) + x + 1] = float(s);
        }
        for (int x = 0; x <= W; ++x) cdfCol_[y * (W + 1) + x] /= float(s);
        rows[y] = s * std::sin(kPi * (y + 0.5) / H);
        row += rows[y];
    }
    double acc = 0;
    for (int y = 0; y < H; ++y) {
        acc += rows[y];
        cdfRow_[y + 1] = float(acc / row);
    }
    total_ = row;
}
float Environment::texelPdf(int x, int y) const {
    // Row and column choice as drawn, uniform in (theta, phi) inside the texel.
    float pr = cdfRow_[y + 1] - cdfRow_[y];
    float pc = cdfCol_[y * (W + 1) + x + 1] - cdfCol_[y * (W + 1) + x];
    return pr * pc * W * H / (2 * kPi * kPi);
}
static int findInterval(const float* c, int n, float u) {
    int lo = 0, hi = n;
    while (hi - lo > 1) {
        int m = (lo + hi) / 2;
        if (c[m] <= u) lo = m;
        else hi = m;
    }
    return lo;
}
V3 Environment::sample(P2 u, float& pdf) const {
    int y = findInterval(cdfRow_.data(), H, u.x);
    const float* c = &cdfCol_[y * (W + 1)];
    int x = findInterval(c, W, u.y);
    float fy = clampf((u.x - cdfRow_[y]) / (cdfRow_[y + 1] - cdfRow_[y]), 0, kOneMinusEps);
    float fx = clampf((u.y - c[x]) / (c[x + 1] - c[x]), 0, kOneMinusEps);
    float th = kPi * (y + fy) / H, ph = 2 * kPi * (x + fx) / W, s = std::sin(th);
    pdf = s > 0 ? texelPdf(x, y) / s : 0;
    return {s * std::cos(ph), std::cos(th), s * std::sin(ph)};
}
float Environment::pdf(const V3& d) const {
    float th = std::acos(clampf(d.y, -1, 1)), ph = std::atan2(d.z, d.x);
    if (ph < 0) ph += 2 * kPi;
    int x = std::min(W - 1, int(ph / (2 * kPi) * W)), y = std::min(H - 1, int(th / kPi * H));
    float s = std::sin(th);
    return s > 0 ? texelPdf(x, y) / s : 0;
}

}  // namespace pm
