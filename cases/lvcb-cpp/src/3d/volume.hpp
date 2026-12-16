#pragma once
#include "fields.hpp"
namespace arc {
struct Volume final : Fields {
    static constexpr bool volumeMesh = true;
    struct Wedge {
        std::array<int, 6> node;
        std::array<int, 15> e;
    };
    vector<Wedge> wedges;
    vector<int> terminal, body;
    vector<V> J0, J1;
    explicit Volume(Mesh &mesh)
        : Fields(mesh, mesh.points.size() * (mesh.layers + 1),
                 mesh.points.size() * (mesh.layers + 1)),
          wedges(n), terminal(electric.n, -1), body(electric.n), J0(n), J1(n) {
        check(m.layers > 1, "expected volume mesh");
        for (int i = 0; i < n; i++) {
            auto &w = wedges[i];
            int s = 0;
            for (int a = 0; a < 6; a++) {
                int v = m.tri[i % nt].v[a % 3], u = w.node[a] = v + (i / nt + a / 3) * nv;
                terminal[u] = m.points[v].terminal;
                int tag = m.material[i];
                if (tag != 1 && tag != 6 && (!body[u] || body[u] == 5))
                    body[u] = tag;
                for (int b = 0; b < a; b++) {
                    w.e[s++] = electric.link(u, w.node[b]);
                    magnetic.link(u, w.node[b]);
                }
            }
        }
        for (int j = 0; j < electric.n; j++)
            if (terminal[j] >= 0)
                potential[j] = terminal[j];
        electric.symbolic(m.layers + 1);
        magnetic.symbolic(m.layers + 1);
    }
    double permeability(int i) const { return m.material[i] >= 10 ? 1000. : 1.; }
    static double stiffness(const Triangle &t, double h, int a, int b) {
        bool same = a / 3 == b / 3;
        double side = dot(t.grad[a % 3], t.grad[b % 3]) * (same ? 1. / 3 : 1. / 6);
        double normal = (a % 3 == b % 3 ? 1. / 6 : 1. / 12) / (h * h);
        return side + (same ? normal : -normal);
    }
    void conduction() override {
        bool changed = m.angle != magneticAngle;
        electric.zero();
        if (changed)
            magnetic.zero();
        Array r(electric.n);
        for (int i = 0; i < n; i++) {
            auto &w = wedges[i];
            int s = 0;
            for (int a = 0; a < 6; a++)
                for (int b = 0; b < a; b++, s++) {
                    double g = -m.volume(i) * stiffness(m.tri[i % nt], m.dy(i / nt), a, b);
                    electric.resistor(w.e[s], g * sigma[i]);
                    if (changed)
                        magnetic.resistor(w.e[s], g * permeability(i));
                    int u = w.node[a], v = w.node[b];
                    double load = g * sigma[i] * (potential[u] - potential[v]);
                    r[u] -= load;
                    r[v] += load;
                }
        }
        if (changed)
            for (auto &e : magnetic.edges)
                if (e.a < nv || e.b < nv)
                    e.value = 0;
        for (int j = 0; j < electric.n; j++)
            if (terminal[j] >= 0)
                r[j] = 0;
        for (auto &e : electric.edges)
            if (terminal[e.a] >= 0 || terminal[e.b] >= 0)
                e.value = 0;
        Array dv = electric.solve(r);
        double I[2] = {};
        for (int i = 0; i < n; i++) {
            auto &w = wedges[i];
            auto &t = m.tri[i % nt];
            double h = m.dy(i / nt);
            auto drop = [&](int a, int b) {
                int u = w.node[a], v = w.node[b];
                return (potential[u] - potential[v]) + (dv[u] - dv[v]);
            };
            V lo = (t.grad[1] * drop(1, 0) + t.grad[2] * drop(2, 0)) * (-sigma[i]);
            V hi = (t.grad[1] * drop(4, 3) + t.grad[2] * drop(5, 3)) * (-sigma[i]);
            J0[i] = lo;
            J1[i] = hi;
            J[i] = (lo + hi) * .5;
            double squareY = 0, sumY = 0;
            phi[i] = 0;
            for (int a = 0; a < 3; a++) {
                double jy = sigma[i] * drop(a, a + 3) / h;
                sumY += jy;
                squareY += jy * jy;
            }
            J[i].y = sumY / 3;
            // Exact wedge mean |J|^2 includes the variation in depth.
            joule[i] =
                ((dot(lo, lo) + dot(lo, hi) + dot(hi, hi)) / 3 + (squareY + sumY * sumY) / 12) /
                sigma[i];
            for (int a = 0; a < 6; a++) {
                int u = w.node[a];
                phi[i] += (potential[u] + dv[u]) / 6;
                for (int b = 0; b < a; b++) {
                    int v = w.node[b];
                    double q = -sigma[i] * m.volume(i) * stiffness(t, h, a, b) * drop(a, b);
                    if (terminal[u] >= 0)
                        I[terminal[u]] += q;
                    if (terminal[v] >= 0)
                        I[terminal[v]] -= q;
                    if (m.material[i] == 1 || m.material[i] == 6) {
                        if (body[u])
                            branch[body[u]] += q;
                        if (body[v])
                            branch[body[v]] -= q;
                    }
                }
            }
        }
        for (int j = 0; j < electric.n; j++)
            potential[j] += dv[j];
        conductance(I[1], I[0]);
    }
    // Integrate H0 through depth and project onto div(mu H) = 0.
    void induction() override {
        vector<V> base(nt);
        Array rhs(magnetic.n);
        for (int i = 0; i < n; i++) {
            int l = i % nt;
            auto &t = m.tri[l];
            double h = m.dy(i / nt);
            V c0 = normal(J0[i]) * (-circuit.U * h), c1 = normal(J1[i]) * (-circuit.U * h);
            V low = base[l] * .5 + c0 / 6 + (c1 - c0) / 24,
              high = base[l] * .5 + c0 / 3 + (c1 - c0) / 8;
            B[i] = low + high;
            base[l] += (c0 + c1) * .5;
            for (int a = 0; a < 6; a++) {
                int j = wedges[i].node[a];
                if (j >= nv)
                    rhs[j] +=
                        m.volume(i) * permeability(i) * dot(t.grad[a % 3], a < 3 ? low : high);
            }
        }
        if (m.angle != magneticAngle && m.angle >= .36)
            magnetic.factor();
        Array psi = magnetic.solve(rhs, m.angle >= .36, 1e-6);
        for (int i = 0; i < n; i++) {
            auto &t = m.tri[i % nt];
            auto &w = wedges[i];
            for (int a = 0; a < 3; a++) {
                double l = psi[w.node[a]], u = psi[w.node[a + 3]];
                B[i] -= t.grad[a] * ((l + u) * .5);
                B[i].y -= (u - l) / (3 * m.dy(i / nt));
            }
            B[i] = B[i] * (4 * pi * 1.e-7 * permeability(i));
        }
    }
};
} // namespace arc
