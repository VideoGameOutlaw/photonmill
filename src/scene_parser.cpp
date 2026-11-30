#include <fstream>
#include <sstream>
#include "mesh.h"
#include "scene.h"

namespace pm {

void Scene::makeLight(int prim, const Spd& L, float cone) {
    Light l;
    l.prim = prim;
    l.shape = geometry.prims[prim].shape;
    l.radiance = L;
    float area, solid = kPi;
    if (l.shape == Shape::Quad) area = geometry.quads[geometry.prims[prim].index].area;
    else area = 4 * kPi * sqr(geometry.spheres[geometry.prims[prim].index].r);
    if (cone > 0) {
        l.cosCone = std::cos(radians(cone));
        solid = 2 * kPi * (1 - l.cosCone);
    }
    l.power = std::max(1e-9f, spdToXyz(L).y * area * solid);
    geometry.prims[prim].light = int(lights.size());
    lights.push_back(l);
}

void Scene::finalize() {
    camera.width = film.width;
    camera.height = film.height;
    camera.finalize();
    for (auto& m : media) m.scatters = m.sigmaS.maxValue() > 0;
    if (env.present) env.build();
    geometry.build();
    for (const auto& m : materials) hasBubbles |= m.type == MatType::Bubble;
    // Lights are picked half uniformly and half by power; the sky counts as one average light.
    const int n = lightCount();
    float total = 0;
    for (const auto& l : lights) total += l.power;
    const float sky = lights.empty() ? 1.0f : total / lights.size();
    if (env.present) total += sky;
    lightPick.clear();
    lightCdf.clear();
    float acc = 0;
    for (int i = 0; i < n; ++i) {
        float pw = i < int(lights.size()) ? lights[i].power : sky;
        lightPick.push_back(0.5f / n + 0.5f * pw / total);
        lightCdf.push_back(acc += lightPick.back());
    }
    Aabb b;
    for (const auto& p : geometry.prims)
        if (materials[p.material].isDelta() && p.light < 0) b.grow(geometry.primBounds(p));
    if (!b.empty()) {
        casterCenter = b.center();
        casterRadius = length(b.hi - b.lo) * 0.5f;
    }
}

namespace {

struct Token { std::string s; int col; };

size_t editDistance(const std::string& a, const std::string& b) {
    std::vector<size_t> r(b.size() + 1);
    for (size_t j = 0; j <= b.size(); ++j) r[j] = j;
    for (size_t i = 1; i <= a.size(); ++i) {
        size_t diag = r[0];
        r[0] = i;
        for (size_t j = 1; j <= b.size(); ++j) {
            size_t t = r[j];
            r[j] = std::min({r[j] + 1, r[j - 1] + 1, diag + (a[i - 1] != b[j - 1])});
            diag = t;
        }
    }
    return r[b.size()];
}

class Parser {
public:
    Parser(const std::string& text, std::string file, std::string base) : file_(std::move(file)), base_(std::move(base)) {
        std::istringstream in(text);
        std::string line;
        int n = 0;
        while (std::getline(in, line)) {
            ++n;
            std::vector<Token> t;
            for (size_t i = 0; i < line.size();) {
                if (std::isspace(static_cast<unsigned char>(line[i]))) { ++i; continue; }
                if (line[i] == '#') break;
                size_t j = i;
                while (j < line.size() && !std::isspace(static_cast<unsigned char>(line[j])) && line[j] != '#') ++j;
                t.push_back({line.substr(i, j - i), int(i) + 1});
                i = j;
            }
            if (t.empty()) continue;
            // A leading + continues the previous statement.
            if (t[0].s == "+" && !lines_.empty()) {
                for (size_t k = 1; k < t.size(); ++k) { lines_.back().push_back(t[k]); lineNo_.back().push_back(n); }
                continue;
            }
            lines_.push_back(t);
            lineNo_.push_back(std::vector<int>(t.size(), n));
        }
    }

    Scene run() {
        for (li_ = 0; li_ < lines_.size(); ++li_) {
            pos_ = 1;
            statement(lines_[li_][0]);
        }
        if (scene_.geometry.prims.empty()) throw ParseError(file_ + ": the scene contains no geometry");
        if (scene_.lights.empty() && !scene_.env.present) throw ParseError(file_ + ": the scene has no light (add 'emit' to a quad or sphere, or an 'env')");
        if (!fogName_.s.empty()) scene_.fog = medium(fogName_, fogLine_);
        scene_.finalize();
        return std::move(scene_);
    }

private:
    Scene scene_;
    std::string file_, base_;
    std::vector<std::vector<Token>> lines_;
    std::vector<std::vector<int>> lineNo_;
    size_t li_ = 0, pos_ = 0;
    Token fogName_{"", 0};
    int fogLine_ = 0;

    [[noreturn]] void fail(const Token& t, int line, const std::string& msg) const {
        throw ParseError(file_ + ":" + std::to_string(line) + ":" + std::to_string(t.col) + ": " + msg);
    }
    int lineAt(size_t i) const { return lineNo_[li_][std::min(i, lineNo_[li_].size() - 1)]; }
    [[noreturn]] void fail(const std::string& msg) const {
        size_t i = pos_ > 0 ? pos_ - 1 : 0;
        i = std::min(i, lines_[li_].size() - 1);
        fail(lines_[li_][i], lineAt(i), msg);
    }
    static std::string suggest(const std::string& s, const std::vector<std::string>& opts) {
        size_t best = 99;
        std::string pick;
        for (auto& o : opts) {
            size_t d = editDistance(s, o);
            if (d < best) { best = d; pick = o; }
        }
        if (best <= std::max<size_t>(2, s.size() / 3) && best < 99) return " (did you mean '" + pick + "'?)";
        std::string r = " (expected one of:";
        for (auto& o : opts) r += " " + o;
        return r + ")";
    }
    bool more() const { return pos_ < lines_[li_].size(); }
    const Token& next(const char* what) {
        if (!more()) {
            pos_ = lines_[li_].size();
            fail(std::string("expected ") + what + " at end of statement");
        }
        return lines_[li_][pos_++];
    }
    float num(const char* what) {
        const Token& t = next(what);
        char* end = nullptr;
        float v = std::strtof(t.s.c_str(), &end);
        if (end == t.s.c_str() || *end || !std::isfinite(v)) fail(std::string("expected ") + what + ", got '" + t.s + "'");
        return v;
    }
    float positive(const char* what) {
        float v = num(what);
        if (!(v > 0)) fail(std::string(what) + " must be greater than zero");
        return v;
    }
    int integer(const char* what, int lo, int hi) {
        float v = num(what);
        if (v != std::floor(v) || v < lo || v > hi)
            fail(std::string(what) + " must be a whole number from " + std::to_string(lo) + " to " + std::to_string(hi));
        return int(v);
    }
    V3 vec(const char* what) { float a = num(what), b = num(what), c = num(what); return {a, b, c}; }
    bool isNumber() const {
        if (!more()) return false;
        char* e = nullptr;
        const std::string& s = lines_[li_][pos_].s;
        std::strtof(s.c_str(), &e);
        return e != s.c_str() && !*e;
    }
    int material(const Token& t) {
        std::vector<std::string> names;
        for (size_t i = 0; i < scene_.materials.size(); ++i) {
            if (scene_.materials[i].name == t.s) return int(i);
            names.push_back(scene_.materials[i].name);
        }
        fail("unknown material '" + t.s + "'" + suggest(t.s, names));
    }
    int medium(const Token& t, int line) {
        std::vector<std::string> names;
        for (size_t i = 0; i < scene_.media.size(); ++i) {
            if (scene_.media[i].name == t.s) return int(i);
            names.push_back(scene_.media[i].name);
        }
        fail(t, line, "unknown medium '" + t.s + "'" + suggest(t.s, names));
    }
    // Emission: d65 | blackbody K | rgb r g b
    Spd emission() {
        const Token& t = next("an emission spectrum");
        if (t.s == "d65") return d65();
        if (t.s == "blackbody") return blackbody(positive("a colour temperature"));
        if (t.s == "rgb") return illuminantFromRgb(vec("an rgb component"));
        fail("unknown emission spectrum '" + t.s + "'" + suggest(t.s, {"d65", "blackbody", "rgb"}));
    }
    Spd dielectricIor() {
        if (isNumber()) return Spd(positive("an index of refraction"));
        const Token& t = next("a glass name or an index");
        if (t.s == "cauchy") {
            float a = positive("Cauchy A"), b = num("Cauchy B (um^2)");
            return Spd::from([&](float l) { return a + b / (l * l * 1e-6f); });
        }
        Spd s;
        auto opts = glassNames();
        opts.push_back("cauchy");
        if (!glassIor(t.s, s)) fail("unknown glass '" + t.s + "'" + suggest(t.s, opts));
        return s;
    }

    void statement(const Token& kw) {
        const std::string& k = kw.s;
        if (k == "film") film();
        else if (k == "camera") camera();
        else if (k == "material") materialDef();
        else if (k == "medium") mediumDef();
        else if (k == "fog") { fogName_ = next("a medium name"); fogLine_ = lineAt(pos_ - 1); }
        else if (k == "env") env();
        else if (k == "sphere" || k == "quad" || k == "lens" || k == "torus") primitive(k);
        else if (k == "box" || k == "prism" || k == "brilliant" || k == "stepcut" || k == "lathe" || k == "obj") mesh(k);
        else {
            pos_ = 1;
            fail("unknown statement '" + k + "'" + suggest(k, {"film", "camera", "material", "medium", "fog", "env", "sphere", "quad", "lens",
                                                               "torus", "box", "prism", "brilliant", "stepcut", "lathe", "obj"}));
        }
        if (k == "fog" && more()) { ++pos_; fail("unexpected '" + lines_[li_][pos_ - 1].s + "'"); }
    }
    void film() {
        auto& f = scene_.film;
        while (more()) {
            std::string p = next("a film property").s;
            if (p == "width") f.width = integer("width", 1, 16384);
            else if (p == "height") f.height = integer("height", 1, 16384);
            else if (p == "spp") f.spp = integer("spp", 1, 1 << 20);
            else if (p == "depth") f.depth = integer("depth", 1, 1000);
            else if (p == "exposure") f.exposure = positive("exposure");
            else if (p == "clamp") f.clamp = num("a clamp value");
            else if (p == "bloom") f.bloom = num("a bloom fraction");
            else if (p == "photons") f.photons = num("a photon count in millions");
            else fail("unknown film property '" + p + "'" + suggest(p, {"width", "height", "spp", "depth", "exposure", "clamp", "bloom", "photons"}));
        }
    }
    void camera() {
        auto& c = scene_.camera;
        while (more()) {
            std::string p = next("a camera property").s;
            if (p == "eye") c.eye = vec("a coordinate");
            else if (p == "look") c.look = vec("a coordinate");
            else if (p == "up") c.up = vec("a coordinate");
            else if (p == "fov") c.fovY = positive("a field of view in degrees");
            else if (p == "aperture") c.aperture = num("an aperture radius");
            else if (p == "focus") c.focus = positive("a focus distance");
            else if (p == "blades") c.blades = integer("blades", 0, 64);
            else if (p == "rotate") c.bladeRotation = num("an angle");
            else fail("unknown camera property '" + p + "'" + suggest(p, {"eye", "look", "up", "fov", "aperture", "focus", "blades", "rotate"}));
        }
    }
    void mediumDef() {
        Medium m;
        m.name = next("a medium name").s;
        V3 a, s;
        float scale = 1;
        while (more()) {
            std::string p = next("a medium property").s;
            if (p == "absorb") a = vec("an absorption coefficient");
            else if (p == "scatter") s = vec("a scattering coefficient");
            else if (p == "scale") scale = num("a scale");
            else if (p == "g") {
                m.g = num("an anisotropy");
                if (std::fabs(m.g) >= 1) fail("g must lie strictly between -1 and 1");
            } else fail("unknown medium property '" + p + "'" + suggest(p, {"absorb", "scatter", "scale", "g"}));
        }
        // Coefficients use the same smooth spectra as reflectances, rescaled to their peak.
        auto spectrum = [&](const V3& c) {
            float mx = std::max({c.x, c.y, c.z});
            if (mx <= 0) return Spd(0.0f);
            return reflectanceFromRgb(c / (mx * 1.25f)).scaled(mx * 1.25f * scale);
        };
        m.sigmaA = spectrum(a);
        m.sigmaS = spectrum(s);
        scene_.media.push_back(m);
    }
    void materialDef() {
        Material m;
        m.name = next("a material name").s;
        for (auto& o : scene_.materials)
            if (o.name == m.name) fail("material '" + m.name + "' is already defined");
        const Token& t = next("a material type");
        const std::vector<std::string> types{"diffuse", "metal", "dielectric", "bubble", "coated"};
        if (t.s == "diffuse") m.type = MatType::Diffuse;
        else if (t.s == "metal") m.type = MatType::Conductor;
        else if (t.s == "dielectric") m.type = MatType::Dielectric;
        else if (t.s == "bubble") { m.type = MatType::Bubble; m.filmNm = 400; }
        else if (t.s == "coated") { m.type = MatType::Coated; m.alpha = 0.01f; }
        else fail("unknown material type '" + t.s + "'" + suggest(t.s, types));
        if (m.type == MatType::Conductor) {
            if (isNumber()) {
                m.ior = Spd(positive("an index n"));
                m.k = Spd(num("an extinction k"));
            } else {
                const Token& n = next("a metal name or n k");
                if (!metalIor(n.s, m.ior, m.k)) fail("unknown metal '" + n.s + "'" + suggest(n.s, metalNames()));
            }
        }
        if (m.type == MatType::Dielectric) m.ior = dielectricIor();
        while (more()) {
            std::string p = next("a material property").s;
            const bool hasColor = m.type == MatType::Diffuse || m.type == MatType::Coated;
            const bool hasRough = m.type != MatType::Diffuse && m.type != MatType::Bubble;
            if (p == "color" && hasColor) {
                V3 c = vec("a colour component");
                if (std::min({c.x, c.y, c.z}) < 0 || std::max({c.x, c.y, c.z}) > 1) fail("reflectance must lie in 0..1");
                m.albedo = reflectanceFromRgb(c);
            } else if (p == "rough" && hasRough) {
                float r = num("a roughness");
                if (r < 0 || r > 1) fail("roughness must lie in 0..1");
                m.alpha = r * r;
            } else if (p == "ior" && m.type == MatType::Coated) m.ior = Spd(positive("an index of refraction"));
            else if (p == "film" && hasRough && m.type != MatType::Coated) { m.filmNm = num("a thickness in nm"); m.filmIor = dielectricIor(); }
            else if (p == "thickness" && m.type == MatType::Bubble) m.filmNm = positive("a thickness in nm");
            else if (p == "ior" && m.type == MatType::Bubble) m.filmIor = dielectricIor();
            else if (p == "medium" && m.type == MatType::Dielectric) { const Token& n = next("a medium name"); m.medium = medium(n, lineAt(pos_ - 1)); }
            else fail("property '" + p + "' does not apply to material type '" + t.s + "'" );
        }
        scene_.addMaterial(m);
    }
    void env() {
        auto& e = scene_.env;
        e.present = true;
        while (more()) {
            std::string p = next("an env property").s;
            if (p == "uniform") e.zenith = e.horizon = e.ground = vec("a colour component");
            else if (p == "zenith") e.zenith = vec("a colour component");
            else if (p == "horizon") e.horizon = vec("a colour component");
            else if (p == "ground") e.ground = vec("a colour component");
            else if (p == "scale") e.scale = positive("a scale");
            else if (p == "sun") {
                e.sunDir = vec("a direction component");
                float a = positive("a sun radius in degrees");
                e.sunColor = vec("a colour component");
                e.sunCos = std::cos(radians(a));
            } else fail("unknown env property '" + p + "'" + suggest(p, {"uniform", "zenith", "horizon", "ground", "scale", "sun"}));
        }
    }
    struct Emit { bool on = false; Spd s; float scale = 1, cone = -1; };
    bool emitProp(const std::string& p, Emit& e) {
        if (p == "emit") { e.on = true; e.s = emission(); return true; }
        if (p == "power") { e.scale = positive("an emission scale"); return true; }
        if (p == "cone") { e.cone = positive("a cone half angle in degrees"); return true; }
        return false;
    }
    void primitive(const std::string& k) {
        V3 axis(0, 1, 0), at, u, v;
        float r = 1, r2 = 0.25f, r0 = 2, r1 = 2, h = 0.5f;
        int mat = -1;
        Emit e;
        bool gotUV = false;
        while (more()) {
            std::string p = next("a property").s;
            if (p == "material") mat = material(next("a material name"));
            else if (p == "at") at = vec("a coordinate");
            else if (p == "radius" && k != "quad" && k != "lens") r = positive("a radius");
            else if (p == "tube" && k == "torus") r2 = positive("a tube radius");
            else if (p == "axis" && (k == "torus" || k == "lens")) axis = normalize(vec("a direction component"));
            else if (p == "curvature" && k == "lens") { r0 = positive("a radius"); r1 = positive("a radius"); }
            else if (p == "aperture" && k == "lens") h = positive("a semi-diameter");
            else if (p == "u" && k == "quad") { u = vec("a component"); gotUV = true; }
            else if (p == "v" && k == "quad") v = vec("a component");
            else if ((k == "quad" || k == "sphere") && emitProp(p, e)) continue;
            else fail("unknown " + k + " property '" + p + "'");
        }
        pos_ = 1;
        if (mat < 0) {
            if (!e.on) fail(k + " needs a 'material'");
            mat = lightMaterial();
        }
        auto& g = scene_.geometry;
        if (k == "sphere") {
            int id = g.addSphere(at, r, mat);
            if (e.on) scene_.makeLight(id, e.s.scaled(e.scale));
        } else if (k == "quad") {
            if (!gotUV || length2(cross(u, v)) == 0) fail("quad needs two independent edges 'u' and 'v'");
            int id = g.addQuad(at, u, v, mat);
            if (e.on) scene_.makeLight(id, e.s.scaled(e.scale), e.cone);
        } else if (k == "lens") {
            if (h >= r0 || h >= r1) fail("lens aperture must be smaller than both curvature radii");
            g.addLens(Lens::make(at, axis, r0, r1, h), mat);
        } else {
            if (r2 >= r) fail("torus tube must be thinner than its radius");
            g.addTorus({at, axis, r, r2}, mat);
        }
    }
    int lightMaterial() {
        for (size_t i = 0; i < scene_.materials.size(); ++i)
            if (scene_.materials[i].name == "_emitter") return int(i);
        Material m;
        m.name = "_emitter";
        m.albedo = Spd(0.0f);
        return scene_.addMaterial(m);
    }
    void mesh(const std::string& k) {
        Transform t;
        int mat = -1, segments = 96, sub = 8;
        V3 size(1, 1, 1);
        float side = 1, height = 1, bevel = 0;
        bool smooth = false;
        std::string path;
        std::vector<std::pair<float, float>> profile;
        if (k == "obj") path = next("an OBJ path").s;
        while (more()) {
            std::string p = next("a property").s;
            if (p == "material") mat = material(next("a material name"));
            else if (p == "at") t.at = vec("a coordinate");
            else if (p == "rotate") t.rotate = vec("an angle");
            else if (p == "scale") t.scale = positive("a scale");
            else if (p == "size" && k == "box") size = vec("an edge length");
            else if (p == "side" && k == "prism") side = positive("a side length");
            else if (p == "height" && k == "prism") height = positive("a height");
            else if (p == "bevel" && (k == "prism" || k == "box")) bevel = positive("a bevel width");
            else if (p == "smooth" && k == "obj") smooth = true;
            else if (p == "segments" && k == "lathe") segments = integer("segments", 3, 2048);
            else if (p == "subdivide" && k == "lathe") sub = integer("subdivide", 1, 64);
            else if (p == "profile" && k == "lathe") {
                while (isNumber()) { float a = num("a radius"), b = num("a height"); profile.push_back({a, b}); }
            } else fail("unknown " + k + " property '" + p + "'");
        }
        pos_ = 1;
        if (mat < 0) fail(k + " needs a 'material'");
        auto& g = scene_.geometry;
        if (k == "box") boxMesh(size, bevel).emit(g, t, mat);
        else if (k == "prism") prismMesh(side, height, bevel).emit(g, t, mat);
        else if (k == "brilliant") brilliantMesh().emit(g, t, mat);
        else if (k == "stepcut") stepCutMesh().emit(g, t, mat);
        else if (k == "lathe") {
            if (profile.size() < 2) fail("lathe needs a 'profile' of at least two radius height pairs");
            latheMesh(profile, segments, sub).emit(g, t, mat);
        } else {
            try { loadObj(path[0] == '/' ? path : base_ + path, smooth).emit(g, t, mat); }
            catch (const std::runtime_error& e) { fail(e.what()); }
        }
    }
};

}  // namespace

Scene parseScene(const std::string& text, const std::string& file, const std::string& base) {
    return Parser(text, file, base).run();
}
Scene loadScene(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw ParseError(path + ": cannot open scene file");
    std::stringstream ss;
    ss << in.rdbuf();
    size_t sl = path.find_last_of('/');
    return parseScene(ss.str(), path, sl == std::string::npos ? "" : path.substr(0, sl + 1));
}

}  // namespace pm
