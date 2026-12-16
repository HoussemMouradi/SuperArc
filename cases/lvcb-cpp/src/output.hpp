#pragma once
#include "flow.hpp"
#include <cstdint>
#include <cstring>
namespace arc {
struct Snapshot {
    double time = 0, dt = 1.e-9, current = 0;
    static std::uint64_t fingerprint(Path dir, bool volume) {
        std::uint64_t h = 14695981039346656037ULL;
        for (auto f : {"air.csv", "planar.dat", "layers.dat"}) {
            if (!volume && std::string(f) == "layers.dat")
                continue;
            std::ifstream in(dir / f, std::ios::binary);
            char c;
            while (in.get(c))
                h = (h ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
        }
        return h;
    }
    void save(Path file, const Flow &g, std::uint64_t hash) const {
        Path tmp = file.string() + ".tmp";
        std::ofstream f(tmp);
        f << std::setprecision(17) << "arc1 " << hash << " " << time << " " << dt << " " << current
          << " " << g.cells.size() << "\n";
        auto put = [&](const Gas &a) {
            f << a.mass << " " << a.air.h << " " << a.velocity.x << " " << a.velocity.y << " "
              << a.velocity.z << "\n";
        };
        if (g.sideVolume)
            put(g.side);
        for (int i : g.cells)
            put(g.state[i]);
        f.close();
        check(bool(f), "checkpoint write");
        std::filesystem::rename(tmp, file);
    }
    void read(Path file, Flow &g, std::uint64_t hash) {
        std::ifstream f(file);
        std::string tag;
        std::uint64_t id;
        size_t n;
        check(bool(f >> tag >> id >> time >> dt >> current >> n) && tag == "arc1" && hash == id &&
                  n == g.cells.size() && dt > 0 && time >= 0,
              "checkpoint inputs mismatch");
        auto get = [&](Gas &a) {
            double h;
            check(bool(f >> a.mass >> h >> a.velocity.x >> a.velocity.y >> a.velocity.z) &&
                      a.mass > 0,
                  "bad checkpoint");
            a.air = g.air.fromH(h);
        };
        if (g.sideVolume)
            get(g.side);
        for (int i : g.cells)
            get(g.state[i]);
        g.m.move(time);
        g.sync();
    }
};
// ParaView legacy binary uses big-endian four-byte words.
struct Vtk {
    Path dir;
    vector<std::pair<std::string, double>> files;
    explicit Vtk(Path path) : dir(path) {}
    void write(const Flow &g, const Fields &e, double t) {
        auto &m = g.m;
        std::string file = "arc_" + std::to_string(std::llround(t * 1e9)) + ".vtk";
        std::ofstream f(dir / file, std::ios::binary);
        auto word = [&](std::uint32_t a) {
            char b[] = {char(a >> 24), char(a >> 16), char(a >> 8), char(a)};
            f.write(b, 4);
        };
        auto real = [&](float x) {
            std::uint32_t u;
            std::memcpy(&u, &x, 4);
            word(u);
        };
        auto vec = [&](V v) {
            real(v.x);
            real(v.y);
            real(v.z);
        };
        int count = e.n, layers = m.layers == 1 ? 1 : m.layers + 1;
        f << "# vtk DataFile Version 3.0\nSuperArc t=" << t
          << " s\nBINARY\nDATASET UNSTRUCTURED_GRID\nPOINTS " << e.nv * layers << " float\n";
        for (int k = 0; k < layers; k++)
            for (auto &a : m.points)
                vec({a.x.x, m.y[k], a.x.z});
        f << "\nCELLS " << count << " " << count * (g.corners + 1) << "\n";
        for (int i = 0; i < count; i++) {
            word(g.corners);
            for (int j = 0; j < g.corners; j += 3)
                for (int a : {0, 2, 1})
                    word(g.node(i, j + a));
        }
        f << "\nCELL_TYPES " << count << "\n";
        for (int i = 0; i < count; i++)
            word(layers == 1 ? 5 : 13);
        f << "\nCELL_DATA " << count;
        auto scalar = [&](std::string name, auto get) {
            f << "\nSCALARS " << name << " float 1\nLOOKUP_TABLE default\n";
            for (int i = 0; i < count; i++)
                real(get(i));
        };
        scalar("material", [&](int i) { return m.material[i]; });
        scalar("T_K", [&](int i) { return g.properties[i].T; });
        scalar("pressure_Pa", [&](int i) { return g.p[i]; });
        scalar("density_kg_m3", [&](int i) { return g.state[i].mass / m.volume(i); });
        scalar("sigma_S_m", [&](int i) { return e.sigma[i]; });
        scalar("potential_V", [&](int i) { return e.phi[i]; });
        scalar("joule_W_m3", [&](int i) { return e.joule[i]; });
        auto vectors = [&](std::string name, auto get) {
            f << "\nVECTORS " << name << " float\n";
            for (int i = 0; i < count; i++)
                vec(get(i));
        };
        vectors("U_m_s", [&](int i) { return g.state[i].velocity; });
        vectors("J_A_m2", [&](int i) { return e.J[i]; });
        vectors("B_T", [&](int i) { return e.B[i]; });
        vectors("Lorentz_N_m3", [&](int i) { return e.force[i]; });
        f << "\n";
        f.close();
        check(bool(f), "field write");
        files.emplace_back(file, t);
        std::ofstream out(dir / "arc.vtk.series");
        out << std::setprecision(17) << R"({"file-series-version":"1.0","files":[)";
        for (auto &[path, time] : files)
            out << (path == files.front().first ? "" : ",") << "\n{\"name\":\"" << path
                << "\",\"time\":" << time << "}";
        out << "\n]}\n";
    }
};
struct Trace {
    std::ofstream out;
    explicit Trace(Path dir) : out(dir / "trace.csv") {
        out << "time_s,dt_s,current_A,voltage_V,peak_K,min_p_Pa,max_U_m_s,gas_kg,gas_h_J,joule_W,"
               "rad_W,electron_W,wall_W,heat_error_J,momentum_error_N_s,mass_error_rel,current_"
               "error_rel,power_error_rel,kvl_V,lower_A,upper_A,moving_A,stem_A";
        for (int i = 1; i <= 9; i++)
            out << ",plate_" << i << "_A";
        out << ",CFL,delta_K,pressure_residual_rel,electric_factors,magnetic_factors,wall_Fx_N,"
               "wall_Fy_N,wall_Fz_N,field_age_s\n"
            << std::setprecision(16);
    }
    void log(double t, double dt, const Fields &e, const Balance &b, const Balance &old,
             double age) {
        double mult = e.m.weight();
        auto csv = [&](auto... values) { ((out << ',' << values), ...); };
        out << t;
        csv(dt, e.circuit.I, e.circuit.U, b.maxT, b.minP, b.speed, mult * b.mass, mult * b.energy,
            mult * b.joule, mult * b.rad, mult * b.electron, mult * b.wall,
            mult * (b.energy - old.energy - dt * b.heat),
            mult * length(b.momentum - old.momentum - b.impulse * dt),
            (b.mass - old.mass) / old.mass, e.currentError, e.powerError, e.circuit.kvl);
        for (int i = 2; i <= 5; i++)
            csv(e.branch[i]);
        for (int i = 10; i <= 18; i++)
            csv(e.plate[i]);
        csv(b.cfl, b.deltaT, b.pressureResidual, e.electric.factors, e.magnetic.factors,
            b.wallReaction.x, b.wallReaction.y, b.wallReaction.z, age);
        out << '\n';
    }
};
} // namespace arc
