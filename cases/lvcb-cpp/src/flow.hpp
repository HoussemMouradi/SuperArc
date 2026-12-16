#pragma once
#include "fields.hpp"
namespace arc {
struct Gas {
    double mass = 0;
    V velocity;
    Air::Row air{};
};
struct Face {
    int i, j, edge;
    V S{}, wall{};
    double distance = 0, sweep = 0, flux = 0, coeff = 0;
};
struct Balance {
    double energy = 0, heat = 0, joule = 0, rad = 0, electron = 0, wall = 0, cfl = 0, deltaT = 0,
           pressureResidual = 0, minP = 1e99, maxT = 0, speed = 0, mass = 0;
    V momentum, impulse, wallReaction;
};
struct Flow {
    Mesh &m;
    Air air;
    vector<Face> faces;
    // Only carry the internal faces and scalar weights through the CG loop.
    struct PressureLink {
        int i, j;
        double weight;
    };
    vector<PressureLink> laplacian;
    Array mass;
    vector<V> centers;
    bool stopped = false;
    vector<int> cells;
    vector<Gas> state, next;
    vector<Air::Row> properties;
    Gas side, trial;
    double sideVolume = 0, opening = .25, sideLength = 0, direct, pressureTime = 0;
    Array heat, p, storage, invDiag, delta, r, d, Ad, outgoing, advH, sideFlux, nodeVolume;
    vector<V> source, grad, advU, star, load;
    vector<bool> fixed;
    int nv, corners;
    Flow(Mesh &mesh, Path dir)
        : m(mesh), air(dir / "air.csv"), direct(m.layers > 1 ? .6 : 0), nv(m.points.size()),
          corners(m.layers > 1 ? 6 : 3) {
        int n = m.material.size(), nodes = nv * (m.layers > 1 ? m.layers + 1 : 1);
        state.resize(n);
        next.resize(n);
        properties.resize(n);
        for (auto a :
             {&heat, &p, &storage, &invDiag, &delta, &r, &d, &Ad, &outgoing, &advH, &sideFlux})
            a->resize(n);
        for (auto a : {&source, &grad, &advU, &star})
            a->resize(n);
        load.resize(nodes);
        nodeVolume.resize(nodes);
        fixed.resize(nodes);
        for (int u = 0; u < nodes; u++)
            fixed[u] = m.points[u % nv].exterior || u / nv == m.layers;
        for (int i = 0; i < n; i++) {
            if (m.layers == 1)
                sideVolume += m.tri[i].area * (.016 - m.depth);
            if (m.material[i] != 1) {
                for (int a = 0; a < corners; a++)
                    fixed[node(i, a)] = true;
                continue;
            }
            cells.push_back(i);
            auto x = m.center(i);
            auto &g = state[i];
            g.air =
                air.fromT(ambient + 14000 * std::exp(-sq((x.x - .024) / .0025) - sq(x.y / .002) -
                                                     sq((x.z - .027) / .0015)));
            g.mass = g.air.rho * m.volume(i);
            for (int idx : m.tri[i % m.n].edge) {
                auto e = m.edges[idx];
                int j = e.left == i % m.n ? e.right : e.left;
                if (j >= 0) {
                    j += i / m.n * m.n;
                    if (m.material[j] != 1)
                        j = -1;
                }
                if (j < 0 || j > i)
                    faces.push_back({i, j, idx});
            }
            if (m.layers > 1) {
                int j = i + m.n;
                faces.push_back({i, j < n && m.material[j] == 1 ? j : -1, -1});
                if (i < m.n)
                    faces.push_back({i, -1, -3});
                else if (m.material[i - m.n] != 1)
                    faces.push_back({i, -1, -2});
            }
        }
        for (const auto &f : faces)
            if (f.j >= 0)
                laplacian.push_back({f.i, f.j, 0});
        mass.resize(n);
        centers.resize(n);
        side.air = air.fromT(ambient);
        side.mass = side.air.rho * sideVolume;
        sync();
    }
    int node(int i, int a) const { return m.tri[i % m.n].v[a % 3] + nv * (i / m.n + a / 3); }
    void sync() {
        for (int i : cells) {
            properties[i] = state[i].air;
            mass[i] = state[i].mass;
            p[i] = p0 * state[i].mass / (properties[i].rho * m.volume(i));
        }
    }
    void geometry(double dt) {
        // The first stationary step clears the final nonzero mesh flux.
        if (stopped)
            return;
        stopped = m.angle >= .36 &&
                  std::all_of(m.points.begin(), m.points.end(),
                              [](const Vertex &v) { return v.x.x == v.old.x && v.x.z == v.old.z; });
        for (int i : cells)
            centers[i] = m.center(i);
        for (auto &f : faces) {
            int i = f.i, k = i / m.n;
            if (f.edge >= 0) {
                auto &e = m.edges[f.edge];
                auto &a = m.points[e.a];
                auto &b = m.points[e.b];
                double h = (e.left == i % m.n ? 1 : -1) * m.dy(k);
                f.S = normal(b.x - a.x) * h;
                V meanS = (f.S + normal(b.old - a.old) * h) * .5;
                f.wall = ((b.x - b.old) + (a.x - a.old)) / (2 * dt);
                f.sweep = dot(meanS, f.wall);
                V to = f.j < 0 ? (a.x + b.x) * .5 : centers[f.j];
                f.distance = dot(f.S, to - centers[i]) / length(f.S);
            } else {
                f.S = {0, (f.edge == -1 ? 1. : -1.) * m.tri[i % m.n].area, 0};
                f.distance = (m.dy(k) + (f.j >= 0 ? m.dy(k + 1) : 0)) * .5;
            }
            if (!(f.distance > 0))
                throw std::runtime_error("invalid face spacing");
        }
    }
    // Distribute the Lorentz load through the free velocity nodes. Walls take the constraint
    // reaction.
    void forces(const Fields &em, Balance &b) {
        std::fill(load.begin(), load.end(), V{});
        std::fill(nodeVolume.begin(), nodeVolume.end(), 0);
        for (int i : cells) {
            double w = m.volume(i) / corners;
            for (int a = 0; a < corners; a++) {
                int j = node(i, a);
                load[j] += em.force[i] * w;
                nodeVolume[j] += w;
            }
        }
        for (int j = 0; j < int(load.size()); j++)
            if (nodeVolume[j] > 0) {
                V free = fixed[j] ? V{} : load[j];
                if (j < nv)
                    free.y = 0;
                b.wallReaction += load[j] - free;
                load[j] = free / nodeVolume[j];
            }
        b.wallReaction = b.wallReaction * (1 - direct);
        for (int i : cells) {
            V s;
            for (int a = 0; a < corners; a++)
                s += load[node(i, a)];
            source[i] = (s * ((1 - direct) / corners) + em.force[i] * direct) * m.volume(i);
        }
    }
    void sources(const Fields &em, Balance &b) {
        forces(em, b);
        for (int i : cells) {
            auto &g = state[i];
            grad[i] = {};
            source[i].z -= 9.81 * g.mass;
            heat[i] = 0;
            if (g.air.T > 3000) {
                double q = em.joule[i] * m.volume(i), loss = 4 * pi * g.air.nec * m.volume(i);
                heat[i] = q - loss;
                b.joule += q;
                b.rad += loss;
            }
        }
        for (auto &f : faces) {
            int i = f.i, j = f.j;
            auto &a = state[i];
            double s = length(f.S);
            if (f.edge == -3) {
                source[i].y -= a.velocity.y * (s * a.air.mu / f.distance);
                continue;
            }
            if (j < 0) {
                double q = s * (ambient - a.air.T) / (1. / 600 + f.distance / a.air.k);
                heat[i] += q;
                b.wall += q;
                source[i] += (f.wall - a.velocity) * (s * a.air.mu / f.distance);
            } else {
                auto &g = state[j];
                double diff = g.air.T - a.air.T,
                       q = s * .5 * (a.air.k + g.air.k) * diff / f.distance;
                V drag = (g.velocity - a.velocity) * (s * .5 * (a.air.mu + g.air.mu) / f.distance);
                heat[i] += q;
                heat[j] -= q;
                source[i] += drag;
                source[j] -= drag;
                grad[i] += f.S * (.5 * diff);
                grad[j] += f.S * (.5 * diff);
            }
        }
        for (int i : cells) {
            if (state[i].air.T > 3000) {
                double q = 2.5 * 1.380649e-23 / 1.602176634e-19 * dot(grad[i], em.J[i]);
                heat[i] += q;
                b.electron += q;
            }
            b.heat += heat[i];
            b.impulse += source[i];
        }
    }
    void exchange(double dt, Balance &b) {
        if (!sideVolume)
            return;
        double rho = side.mass / sideVolume, ps = p0 * rho / side.air.rho, dm = 0, dh = 0;
        for (int i : cells) {
            auto &a = state[i];
            double ri = p[i] * a.air.rho / p0;
            double u = (p[i] - ps) / (std::sqrt(ri * p[i]) + std::sqrt(rho * ps));
            double flux = 2 * m.tri[i].area * opening * u * (u >= 0 ? ri : rho);
            sideFlux[i] = flux;
            dm += flux;
            double energy = flux * (u >= 0 ? a.air.h : side.air.h);
            // The unresolved thermal gradient spans an effective mixing length.
            if (sideLength > 0)
                energy += 2 * m.tri[i].area * (a.air.k + side.air.k) * .5 * (a.air.T - side.air.T) /
                          sideLength;
            dh += energy;
            heat[i] -= energy;
            V lost = a.velocity * std::max(0., flux);
            source[i] -= lost;
            b.impulse -= lost;
        }
        trial.mass = side.mass + dt * dm;
        trial.air = air.fromH((side.mass * side.air.h + dt * dh) / trial.mass);
    }
    // Solve for the pressure increment with positive compressibility and a face Laplacian.
    void pressure(double dt, Balance &b) {
        double begin = seconds();
        for (int i : cells) {
            invDiag[i] = storage[i] = m.volume(i) * next[i].air.rho / p0;
            r[i] = state[i].mass - storage[i] * p[i] - dt * sideFlux[i];
            delta[i] = 0;
        }
        int link = 0;
        for (auto &f : faces)
            if (f.j >= 0) {
                int i = f.i, j = f.j;
                double adv = dot(f.S, (star[i] + star[j]) * .5) - f.sweep;
                int up = adv >= 0 ? i : j;
                f.coeff = dt * length(f.S) / f.distance;
                f.flux = p[up] * next[up].air.rho / p0 * adv + f.coeff * (p[i] - p[j]);
                r[i] -= dt * f.flux;
                r[j] += dt * f.flux;
                laplacian[link++].weight = dt * f.coeff;
                invDiag[i] += dt * f.coeff;
                invDiag[j] += dt * f.coeff;
            }
        double rz = 0;
        for (int i : cells) {
            invDiag[i] = 1 / invDiag[i];
            d[i] = r[i] * invDiag[i];
            rz += d[i] * r[i];
        }
        for (int it = 0; rz > 0; it++) {
            if (it >= 200)
                throw std::domain_error("pressure iterations");
            for (int i : cells)
                Ad[i] = storage[i] * d[i];
            for (const auto &f : laplacian) {
                double v = f.weight * (d[f.i] - d[f.j]);
                Ad[f.i] += v;
                Ad[f.j] -= v;
            }
            double dd = 0;
            for (int i : cells)
                dd += Ad[i] * d[i];
            double alpha = rz / dd, error = 0, total = 0;
            for (int i : cells) {
                delta[i] += alpha * d[i];
                r[i] -= alpha * Ad[i];
                error = std::max(error, std::abs(r[i]) / mass[i]);
                total += r[i] * r[i] * invDiag[i];
            }
            if (error < 1.e-8) {
                b.pressureResidual = std::max(error, b.pressureResidual);
                break;
            }
            for (int i : cells)
                d[i] = invDiag[i] * r[i] + (total / rz) * d[i];
            rz = total;
        }
        for (auto &f : faces)
            if (f.j >= 0)
                f.flux += f.coeff * (delta[f.i] - delta[f.j]);
        pressureTime += seconds() - begin;
    }
    Balance advance(const Fields &em, double t, double dt) {
        m.move(t);
        geometry(dt);
        Balance b;
        sources(em, b);
        exchange(dt, b);
        for (int i : cells) {
            auto &a = state[i];
            next[i].air = air.fromH(a.air.h + dt * heat[i] / a.mass);
            star[i] = a.velocity + source[i] * (dt / a.mass);
        }
        for (int pass = 0; pass < 2; pass++) {
            pressure(dt, b);
            for (int i : cells) {
                next[i].mass = state[i].mass - dt * sideFlux[i];
                advH[i] = heat[i];
                advU[i] = source[i];
                outgoing[i] = dt * std::max(0., sideFlux[i]);
            }
            V reaction;
            for (auto &f : faces) {
                int i = f.i, j = f.j;
                double fp = p[i] + delta[i];
                if (j < 0) {
                    advU[i] -= f.S * fp;
                    reaction -= f.S * fp;
                    continue;
                }
                double dm = f.flux * dt;
                next[i].mass -= dm;
                next[j].mass += dm;
                int up = dm >= 0 ? i : j;
                outgoing[up] += std::abs(dm);
                double energy = f.flux * state[up].air.h;
                advH[i] -= energy;
                advH[j] += energy;
                V mom = state[up].velocity * f.flux + f.S * (.5 * (fp + p[j] + delta[j]));
                advU[i] -= mom;
                advU[j] += mom;
            }
            if (pass)
                b.impulse += reaction;
            for (int i : cells) {
                auto &g = next[i];
                auto &a = state[i];
                if (!(g.mass > 0))
                    throw std::domain_error("nonpositive mass");
                g.air = air.fromH((a.air.h * a.mass + dt * advH[i]) / g.mass);
                g.velocity = (a.velocity * a.mass + advU[i] * dt) / g.mass;
                b.cfl = std::max(b.cfl, outgoing[i] / a.mass);
                b.deltaT = std::max(b.deltaT, std::abs(g.air.T - a.air.T));
            }
        }
        if (!(b.cfl <= .30 && b.deltaT <= 300))
            throw std::domain_error("step limits");
        state.swap(next);
        side = trial;
        sync();
        totals(b);
        return b;
    }
    void totals(Balance &b) const {
        b.mass = side.mass;
        b.energy = side.mass * side.air.h;
        for (int i : cells) {
            auto &a = state[i];
            b.mass += a.mass;
            b.energy += a.mass * a.air.h;
            b.momentum += a.velocity * a.mass;
            b.minP = std::min(b.minP, p[i]);
            b.maxT = std::max(b.maxT, a.air.T);
            b.speed = std::max(b.speed, length(a.velocity));
        }
    }
};
} // namespace arc
