#pragma once
#include "fields.hpp"
namespace arc {
struct Planar final : Fields {
    static constexpr bool volumeMesh = false;
    vector<std::array<int, 3>> E, M;
    vector<int> terminals, body;
    double enclosure = .016;
    explicit Planar(Mesh &mesh)
        : Fields(mesh, mesh.points.size(), mesh.points.size()), E(n), M(n), terminals(nv, -1),
          body(nv) {
        for (int i = 0; i < n; i++) {
            auto &v = m.tri[i].v;
            for (int a = 0; a < 3; a++) {
                int u = v[a], j = v[(a + 1) % 3], tag = m.material[i];
                E[i][a] = electric.link(u, j);
                M[i][a] = magnetic.link(u, j);
                terminals[u] = m.points[u].terminal;
                if (tag != 1 && tag != 6 && (!body[u] || body[u] == 5))
                    body[u] = tag;
                if (terminals[u] >= 0)
                    potential[u] = terminals[u];
            }
        }
        electric.symbolic();
        magnetic.symbolic();
    }
    double relativeMu(int i) const { return m.material[i] >= 10 ? 1000. : 1.; }
    void conduction() override {
        electric.zero();
        Array r(nv);
        for (int i = 0; i < n; i++) {
            auto &t = m.tri[i];
            for (int a = 0; a < 3; a++) {
                int b = (a + 1) % 3, u = t.v[a], v = t.v[b];
                double g = -sigma[i] * m.volume(i) * dot(t.grad[a], t.grad[b]);
                electric.resistor(E[i][a], g);
                double q = g * (potential[u] - potential[v]);
                r[u] -= q;
                r[v] += q;
            }
        }
        for (int j = 0; j < nv; j++)
            if (terminals[j] >= 0)
                r[j] = 0;
        for (auto &e : electric.edges)
            if (terminals[e.a] >= 0 || terminals[e.b] >= 0)
                e.value = 0;
        Array dv = electric.solve(r);
        double I[2] = {};
        for (int i = 0; i < n; i++) {
            auto &t = m.tri[i];
            auto v = t.v;
            auto drop = [&](int a) {
                return (potential[v[a]] - potential[v[0]]) + (dv[v[a]] - dv[v[0]]);
            };
            J[i] = (t.grad[1] * drop(1) + t.grad[2] * drop(2)) * (-sigma[i]);
            joule[i] = dot(J[i], J[i]) / sigma[i];
            phi[i] = 0;
            for (int a = 0; a < 3; a++) {
                int u = v[a];
                phi[i] += (potential[u] + dv[u]) / 3;
                double q = -m.volume(i) * dot(t.grad[a], J[i]);
                if (terminals[u] >= 0)
                    I[terminals[u]] += q;
                if (body[u] && (m.material[i] == 1 || m.material[i] == 6))
                    branch[body[u]] += q;
            }
        }
        for (int j = 0; j < nv; j++)
            potential[j] += dv[j];
        conductance(I[1], I[0]);
    }
    void induction() override {
        bool changed = magneticAngle != m.angle;
        if (changed)
            magnetic.zero();
        double ratio = m.depth / enclosure, drive = ratio * (3 - sq(ratio)) * .5,
               loss = 12 / sq(enclosure);
        Array rhs(nv);
        for (int i = 0; i < n; i++) {
            auto &t = m.tri[i];
            for (int a = 0; a < 3; a++) {
                rhs[t.v[a]] += relativeMu(i) * drive * t.area * dot(t.grad[a], normal(J[i]));
                if (changed) {
                    magnetic.diag[t.v[a]] += relativeMu(i) * t.area * loss / 3;
                    magnetic.resistor(M[i][a], -relativeMu(i) * t.area *
                                                   dot(t.grad[a], t.grad[(a + 1) % 3]));
                }
            }
        }
        for (int j = 0; j < nv; j++)
            if (m.points[j].exterior)
                rhs[j] = 0;
        if (changed)
            for (auto &e : magnetic.edges)
                if (m.points[e.a].exterior || m.points[e.b].exterior)
                    e.value = 0;
        if (changed && m.angle >= .36)
            magnetic.factor();
        Array psi = magnetic.solve(rhs, m.angle >= .36, 1e-6);
        for (int i = 0; i < n; i++) {
            auto v = m.tri[i].v;
            B[i] = {0, 4 * pi * 1.e-7 * relativeMu(i) * (psi[v[0]] + psi[v[1]] + psi[v[2]]) / 3, 0};
        }
    }
};
} // namespace arc
