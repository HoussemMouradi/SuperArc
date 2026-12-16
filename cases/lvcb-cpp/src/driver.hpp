#pragma once
#include "output.hpp"
namespace arc {
template <class E> int run(int argc, char **argv) try {
    constexpr bool volume = E::volumeMesh;
    double start = seconds(), stop = .01, write = 5e-5, maxDt = volume ? 4.e-7 : 3.e-7,
           interval = volume ? 3e-7 : 2e-7, direct = volume ? .6 : 0, opening = .25, sideLength = 0;
    Path input = "inputs", out, restart;
    for (int k = 1; k < argc; k += 2) {
        std::string key = argv[k];
        check(k + 1 < argc, "missing argument");
        const char *v = argv[k + 1];
        if (key == "--out")
            out = v;
        else if (key == "--inputs")
            input = v;
        else if (key == "--restart")
            restart = v;
        else if (key == "--end")
            stop = std::stod(v);
        else if (key == "--write")
            write = std::stod(v);
        else if (key == "--max-dt")
            maxDt = std::stod(v);
        else if (key == "--field-step")
            interval = std::stod(v);
        else if (key == "--cell-force")
            direct = std::stod(v);
        else if (key == "--opening" && !volume)
            opening = std::stod(v);
        else if (key == "--side-length" && !volume)
            sideLength = std::stod(v);
        else
            throw std::runtime_error("unknown option " + key);
    }
    check(!out.empty() && stop > 0 && write >= 1e-12 && maxDt > 0 && interval >= 0 && direct >= 0 &&
              direct <= 1 && opening >= 0 && opening <= 1 && sideLength >= 0,
          "specify --out NEW_PATH with valid options");
    Mesh m(input, volume);
    Flow g(m, input);
    g.direct = direct;
    g.opening = opening;
    g.sideLength = sideLength;
    Snapshot s;
    auto hash = s.fingerprint(input, volume);
    if (!restart.empty())
        s.read(restart, g, hash);
    check(stop > s.time + 1e-15, "--end must exceed restart time");
    check(std::filesystem::create_directories(out), "output already exists");
    E e(m);
    Vtk vtk(out);
    Trace trace(out);
    e.evaluate(g.properties, s.time, 0, s.current, !restart.empty());
    Balance b;
    g.totals(b);
    trace.log(s.time, 0, e, b, b, 0);
    vtk.write(g, e, s.time);
    std::ofstream(out / "initial.csv")
        << "time_s,current_A,voltage_V,peak_K,layers\n"
        << std::setprecision(17) << s.time << ',' << e.circuit.I << ',' << e.circuit.U << ','
        << b.maxT << ',' << m.layers << '\n';
    int steps = 0, retries = 0, updates = 1;
    double origin = s.time, last = origin, drift = 0;
    auto status = [&]() {
        std::cout << std::setprecision(7) << "us " << s.time * 1.e6 << " steps " << steps << " A "
                  << e.circuit.I << " V " << e.circuit.U << " K " << b.maxT << " dt " << s.dt
                  << " s " << seconds() - start << " E " << e.electricTime << " M "
                  << e.magneticTime << " P " << g.pressureTime << " factors " << e.electric.factors
                  << " " << e.magnetic.factors << " retries " << retries << std::endl;
    };
    status();
    for (int frame = 1; s.time < stop - 1.e-15; frame++) {
        double target = std::min(origin + frame * write, stop);
        while (s.time < target - 1.e-15) {
            double dt = std::min(
                {s.dt, s.time < .002 - 1.e-15 ? std::min(1.5e-7, maxDt) : maxDt, target - s.time});
            Balance old = b;
            try {
                b = g.advance(e, s.time + dt, dt);
            } catch (const std::domain_error &) {
                m.move(s.time);
                if (dt < 1e-13) {
                    status();
                    throw;
                }
                s.dt = dt * .5;
                ++retries;
                continue;
            }
            ++steps;
            s.time += dt;
            drift += b.deltaT;
            if (target - s.time < 1.e-15)
                s.time = target;
            if (s.time == target || s.time - last >= interval || drift >= 300 ||
                std::abs(e.circuit.U) < 1.e-3) {
                e.evaluate(g.properties, s.time, dt, e.circuit.I);
                last = s.time;
                drift = 0;
                ++updates;
            } else
                e.rescale(s.time, dt);
            s.current = e.circuit.I;
            trace.log(s.time, dt, e, b, old, s.time - last);
            s.dt = dt * std::min({1.2, 220 / b.deltaT, .24 / b.cfl});
            if (steps % 500 == 0)
                status();
        }
        trace.out.flush();
        check(bool(trace.out), "trace write");
        s.save(out / "restart.dat", g, hash);
        vtk.write(g, e, s.time);
        status();
    }
    std::ofstream(out / "timing.csv")
        << "seconds,steps,retries,field_calls,identical,refinements,electric_s,magnetic_s,pressure_"
           "s,electric_factor_s,magnetic_factor_s,electric_factors,magnetic_factors\n"
        << seconds() - start << ',' << steps << ',' << retries << ',' << updates << ','
        << e.identicalOperators << ',' << e.refinements << ',' << e.electricTime << ','
        << e.magneticTime << ',' << g.pressureTime << ',' << e.electric.factorTime << ','
        << e.magnetic.factorTime << ',' << e.electric.factors << ',' << e.magnetic.factors << '\n';
    return 0;
} catch (const std::exception &x) {
    std::cerr << "SuperArc error: " << x.what() << '\n';
    return 1;
}
} // namespace arc
