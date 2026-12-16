#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace arc {
using std::vector;
using Array = vector<double>;
using Path = std::filesystem::path;
constexpr double pi = 3.14159265358979323846, ambient = 293.15, p0 = 101325.;
inline void check(bool ok, const std::string &why) {
    if (!ok)
        throw std::runtime_error(why);
}
inline double seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}
inline double sq(double a) {
    return a * a;
}
struct V {
    double x = 0, y = 0, z = 0;
    V operator+(V a) const { return {x + a.x, y + a.y, z + a.z}; }
    V operator-(V a) const { return {x - a.x, y - a.y, z - a.z}; }
    V operator*(double a) const { return {x * a, y * a, z * a}; }
    V operator/(double a) const { return *this * (1 / a); }
    V &operator+=(V a) { return *this = *this + a; }
    V &operator-=(V a) { return *this = *this - a; }
};
inline V normal(V a) {
    return {a.z, 0, -a.x};
}
inline double dot(V a, V b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline V cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double length(V a) {
    return std::sqrt(dot(a, a));
}
struct Circuit {
    double rms = 220, frequency = 50, R = .2, L = 1e-4;
    struct Point {
        double I = 0, U = 0, kvl = 0;
    };
    Point solve(double t, double dt, double old, double G) const {
        check(G > 0 && std::isfinite(G), "invalid conductance");
        double supply = std::sqrt(2.) * rms * std::cos(2 * pi * frequency * t),
               Z = dt > 0 ? L / dt : 0;
        double i = (supply + Z * old) / (R + Z + 1 / G);
        return {i, i / G, supply - R * i - i / G - Z * (i - old)};
    }
};
struct Air {
    struct Row {
        double T, rho, h, sigma, k, mu, nec, cp;
    };
    vector<Row> a;
    explicit Air(Path file) {
        std::ifstream in(file);
        std::string s;
        getline(in, s);
        while (getline(in, s)) {
            std::replace(s.begin(), s.end(), ',', ' ');
            std::istringstream f(s);
            Row b;
            check(bool(f >> b.T >> b.rho >> b.h >> b.sigma >> b.k >> b.mu >> b.nec >> b.cp),
                  "air row");
            check(a.empty() || (b.T > a.back().T && b.h > a.back().h), "nonmonotone air");
            a.push_back(b);
        }
        check(a.size() > 1, "air data absent");
    }
    template <double Row::*field> Row interpolate(double u) const {
        if (!(u >= a.front().*field && u <= a.back().*field))
            throw std::domain_error("air property outside supported range: " + std::to_string(u));
        auto it = std::lower_bound(a.begin() + 1, a.end(), u,
                                   [](const Row &r, double x) { return r.*field < x; });
        const Row &l = it[-1];
        const Row &r = *it;
        double w = (u - l.*field) / (r.*field - l.*field);
        auto v = [w](double x, double y) { return x + w * (y - x); };
        return {v(l.T, r.T), v(l.rho, r.rho), v(l.h, r.h),     v(l.sigma, r.sigma),
                v(l.k, r.k), v(l.mu, r.mu),   v(l.nec, r.nec), v(l.cp, r.cp)};
    }
    Row fromT(double t) const { return interpolate<&Row::T>(t); }
    Row fromH(double h) const { return interpolate<&Row::h>(h); }
};
struct Vertex {
    V ref, sine, cosine, x, old;
    int terminal = -1;
    bool exterior = false;
};
struct Edge {
    int a, b, left, right = -1;
};
struct Triangle {
    std::array<int, 3> v, edge;
    std::array<V, 3> grad;
    double area;
};
struct Mesh {
    Circuit circuit;
    vector<Vertex> points;
    vector<Triangle> tri;
    vector<Edge> edges;
    vector<int> material;
    Array y;
    int n, layers = 1;
    double depth, angle = -1;
    Mesh(Path dir, bool bands) {
        std::ifstream f(dir / "planar.dat");
        int nv, count;
        check(bool(f >> nv >> n >> count >> depth >> circuit.rms >> circuit.frequency >>
                   circuit.R >> circuit.L) &&
                  nv > 2 && n > 0 && depth > 0,
              "mesh header");
        points.resize(nv);
        tri.resize(n);
        material.resize(n);
        for (auto &a : points)
            check(bool(f >> a.ref.x >> a.ref.z >> a.sine.x >> a.sine.z >> a.cosine.x >>
                       a.cosine.z >> a.terminal >> a.exterior),
                  "mesh point");
        std::map<std::pair<int, int>, int> index;
        for (int i = 0; i < n; i++) {
            auto &t = tri[i];
            for (int &v : t.v)
                check(bool(f >> v) && v >= 0 && v < nv, "invalid index");
            f >> material[i];
            for (int a = 0; a < 3; a++) {
                int j = t.v[(a + 1) % 3], k = t.v[(a + 2) % 3];
                auto [it, fresh] = index.emplace(std::minmax(j, k), int(edges.size()));
                t.edge[a] = it->second;
                if (fresh)
                    edges.push_back({j, k, i});
                else {
                    auto &e = edges[it->second];
                    check(e.right < 0 && e.a == k, "nonmanifold edge");
                    e.right = i;
                }
            }
        }
        y = {0, depth};
        if (bands) {
            std::ifstream g(dir / "layers.dat");
            check(bool(g >> layers) && layers > 1, "layers");
            y.resize(layers + 1);
            for (int k = 0; k <= layers; k++)
                check(bool(g >> y[k]) && (!k || y[k] > y[k - 1]), "depth");
            material.resize(n * layers);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < layers; j++)
                    check(bool(g >> material[i + j * n]), "layer tags");
            check(std::count(material.begin(), material.end(), 1) == count, "gas count");
        }
        for (int k : material)
            check((k >= 1 && k <= 6) || (k >= 10 && k <= 18), "material");
        move(0);
    }
    double weight() const { return layers > 1 ? 2. : 1.; }
    double dy(int k) const { return y[k + 1] - y[k]; }
    double volume(int i) const { return tri[i % n].area * dy(i / n); }
    V center(int i) const {
        auto &t = tri[i % n];
        V c = (points[t.v[0]].x + points[t.v[1]].x + points[t.v[2]].x) / 3;
        c.y = layers > 1 ? .5 * (y[i / n] + y[i / n + 1]) : 0;
        return c;
    }
    void move(double time) {
        double now = std::min(.36, 180 * time);
        bool changed = angle != now;
        angle = now;
        double s = std::sin(angle), c = std::cos(angle) - 1;
        for (auto &p : points) {
            p.old = p.x;
            if (changed)
                p.x = p.ref + p.sine * s + p.cosine * c;
        }
        if (!changed)
            return;
        for (auto &t : tri) {
            V a = points[t.v[0]].x, b = points[t.v[1]].x, c = points[t.v[2]].x;
            double twice = dot(b - a, normal(c - a));
            check(twice > 0, "inverted triangle");
            t.area = .5 * twice;
            t.grad = {normal(b - c) / twice, normal(c - a) / twice, normal(a - b) / twice};
        }
    }
};
} // namespace arc
