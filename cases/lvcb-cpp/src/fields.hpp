#pragma once
#include "sparse.hpp"
namespace arc {
struct Fields {
    Mesh &m;
    int nt, ne, nv, n;
    Sparse electric, magnetic;
    Array potential, sigma, joule, phi;
    vector<V> J, B, force;
    Circuit::Point circuit;
    double G = 0, currentError = 0, powerError = 0, electricTime = 0, magneticTime = 0;
    double magneticAngle = -1;
    int identicalOperators = 0, refinements = 0;
    std::array<double, 19> branch{}, plate{};
    Fields(Mesh &mesh, int np, int nh)
        : m(mesh), nt(m.n), ne(m.edges.size()), nv(m.points.size()), n(m.material.size()),
          electric(np), magnetic(nh), potential(np), sigma(n), joule(n), phi(n), J(n), B(n),
          force(n) {}
    virtual ~Fields() = default;
    virtual void conduction() = 0;
    virtual void induction() = 0;
    bool unchanged(const vector<Air::Row> &gas) const {
        if (m.angle != magneticAngle)
            return false;
        for (int i = 0; i < n; i++)
            if (m.material[i] == 1 && sigma[i] != gas[i].sigma)
                return false;
        return true;
    }
    void conductance(double high, double low) {
        double P = 0;
        for (int i = 0; i < n; i++)
            P += joule[i] * m.volume(i);
        G = m.weight() * P;
        currentError = std::abs(high + low) / P;
        powerError = std::abs(high - P) / P;
        check(G > 0 && std::isfinite(G), "invalid dissipation");
    }
    // Only the spatial solution is held between field updates.
    void rescale(double t, double dt) {
        double start = seconds();
        auto point = m.circuit.solve(t, dt, circuit.I, G);
        double ratio = point.U / circuit.U;
        for (double &v : branch)
            v *= ratio;
        for (double &v : plate)
            v *= ratio;
        for (int i = 0; i < n; i++) {
            phi[i] *= ratio;
            J[i] = J[i] * ratio;
            B[i] = B[i] * ratio;
            joule[i] *= sq(ratio);
            force[i] = force[i] * sq(ratio);
        }
        circuit = point;
        electricTime += seconds() - start;
    }
    void evaluate(const vector<Air::Row> &gas, double t, double dt, double old,
                  bool restoring = false) {
        double start = seconds();
        if (!restoring && dt > 0 && old == circuit.I && std::abs(circuit.U) > 1.e-3 &&
            unchanged(gas)) {
            ++identicalOperators;
            rescale(t, dt);
            return;
        }
        plate.fill(0);
        for (int i = 0; i < n; ++i)
            sigma[i] = m.material[i] == 1 ? gas[i].sigma : (m.material[i] == 6 ? 1. : 1.e6);
        // Reassemble from local potential differences on ill-conditioned cold restarts.
        for (int pass = 0;; pass++) {
            branch.fill(0);
            conduction();
            if (currentError < 1.e-8 && powerError < 1.e-8)
                break;
            check(pass < 2, "charge or power balance failed after refinement");
            ++refinements;
        }
        circuit = restoring ? Circuit::Point{old, old / G, 0} : m.circuit.solve(t, dt, old, G);
        for (double &v : branch)
            v *= m.weight() * circuit.U;
        for (int i = 0; i < n; i++) {
            J[i] = J[i] * circuit.U;
            phi[i] *= circuit.U;
            joule[i] *= sq(circuit.U);
            if (m.material[i] >= 10)
                plate[m.material[i]] += m.weight() * J[i].x * m.volume(i) / .001;
        }
        electricTime += seconds() - start;
        start = seconds();
        induction();
        magneticAngle = m.angle;
        for (int i = 0; i < n; i++)
            force[i] = cross(J[i], B[i]);
        magneticTime += seconds() - start;
    }
};
} // namespace arc
