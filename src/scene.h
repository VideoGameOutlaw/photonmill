#pragma once
#include <stdexcept>
#include <string>
#include <vector>
#include "bsdf.h"
#include "camera.h"
#include "light.h"

namespace pm {

struct Medium {
    std::string name;
    Spd sigmaA, sigmaS;
    float g = 0;
    bool scatters = false;
};

struct FilmSettings {
    int width = 1000, height = 700, spp = 64, depth = 12;
    float exposure = 1, clamp = 0, bloom = 0, photons = 0;  // photons in millions
};

struct Scene {
    FilmSettings film;
    Camera camera;
    std::vector<Material> materials;
    std::vector<Medium> media;
    Geometry geometry;
    std::vector<Light> lights;
    Environment env;
    int fog = -1;  // medium filling all space outside objects
    bool hasBubbles = false;
    V3 casterCenter;
    float casterRadius = 0;  // bounds of every specular object, the target of light tracing

    void finalize();
    std::vector<float> lightPick, lightCdf;  // selection probabilities, environment last
    float pickProbability(int light) const { return lightPick[light]; }
    int lightCount() const { return int(lights.size()) + (env.present ? 1 : 0); }
    int addMaterial(Material m) { m.finalize(); materials.push_back(m); return int(materials.size()) - 1; }
    void makeLight(int prim, const Spd& radiance, float coneDeg = -1);
};

struct ParseError : std::runtime_error { using std::runtime_error::runtime_error; };
Scene parseScene(const std::string& text, const std::string& fileName, const std::string& baseDir);
Scene loadScene(const std::string& path);

}  // namespace pm
