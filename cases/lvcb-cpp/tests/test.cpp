#include "2d/planar.hpp"
#include "3d/volume.hpp"
#include "flow.hpp"
using namespace arc;

void near(double got, double expected, double limit) {
    if (!(std::abs(got - expected) <= limit))
        throw std::runtime_error(std::to_string(got) + " != " + std::to_string(expected));
}

void sparse(int width) {
    int n = width * 16;
    Sparse A(n);
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if ((i + j) % 7 == 1 || j == i + 1)
                A.link(i, j);
    A.symbolic(width);
    Array x(n), b(n);
    for (int pass = 0; pass < 4; ++pass) {
        A.zero();
        for (int i = 0; i < n; i++) {
            A.diag[i] = 1 + pass * .03;
            x[i] = std::sin(i + pass);
        }
        for (int i = 0; i < int(A.edges.size()); i++)
            A.resistor(i, .5 + .0003 * i);
        A.multiply(x, b);
        Array solution = A.solve(b, false, 1.e-12);
        for (int i = 0; i < n; i++)
            near(x[i], solution[i], 1.e-10);
    }
    check(A.factors < 4, "factor reuse");
}
template <class E> void transient() {
    Mesh m("inputs", E::volumeMesh);
    Flow g(m, "inputs");
    E e(m);
    e.evaluate(g.properties, 0, 0, 0);
    near(e.currentError, 0, 1.e-8);
    near(e.powerError, 0, 1.e-8);
    near(e.circuit.I, E::volumeMesh ? 1319.60923 : 1450.016, 0.02);
    near(e.circuit.kvl, 0, 1.e-7);
    double dt = 1e-9;
    Balance b;
    g.totals(b);
    Array oldVolume(e.n), swept(e.n);
    for (int i : g.cells)
        oldVolume[i] = m.volume(i);
    auto a = g.advance(e, dt, dt);
    for (auto &f : g.faces) {
        swept[f.i] += f.sweep * dt;
        if (f.j >= 0)
            swept[f.j] -= f.sweep * dt;
    }
    for (int i : g.cells)
        near(m.volume(i) - oldVolume[i], swept[i], 1.e-19);
    near(a.mass / b.mass, 1., 1.e-12);
    near(a.energy - b.energy, a.heat * dt, 1.e-11);
    near(length(a.momentum - b.momentum - a.impulse * dt), 0, 1.e-14);
    check(a.minP > 0 && a.cfl < .3, "gas positivity");
    double J = e.joule[0], U = e.circuit.U;
    e.rescale(dt, dt);
    near(e.joule[0], J * sq(e.circuit.U / U), 1e-10 * (1 + J));
    for (int k = 0; k <= 100; k++)
        m.move(2e-5 * k);
    m.move(.01);
    near(m.angle, .36, 1.e-14);
}
int main() {
    Air air("inputs/air.csv");
    for (double t = 251; t < 28000; t += 53)
        near(air.fromH(air.fromT(t).h).T, t, 1e-9);
    bool failed = false;
    try {
        air.fromT(0);
    } catch (const std::domain_error &) {
        failed = true;
    }
    check(failed, "out-of-table temperatures");
    sparse(1);
    sparse(7);
    transient<Planar>();
    transient<Volume>();
    std::cout << "Physics, geometry and sparse solves passed\n";
}
