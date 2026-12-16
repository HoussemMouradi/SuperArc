# SuperArc standalone C++

This directory contains two independent switching-arc executables. Both use a shared gas, circuit and sparse linear algebra library built from these sources. Only a C++17 compiler and Make are needed for the simulations. No COMSOL, OpenFOAM, Elmer or preCICE process is used.

This is a reconstruction of the lost local work. The exact former sources and mesh were unavailable. [SOLVER.md](SOLVER.md) explains the equations, the approximations, the main loop and the responsibility of each source file.

## Inspect the completed runs

[Download the offline comparison](https://raw.githubusercontent.com/HoussemMouradi/SuperArc/main/cases/lvcb-cpp/results/compare.html) and open the saved HTML file in a browser with H.264 support. Both field animations and the reference curves are embedded. Use the slider, arrows, play control or either chart to move through the same physical times in both models.

| Selected case | Current error | Voltage error | Limit for each | Results |
| --- | ---: | ---: | ---: | --- |
| Planar | 3.091% | 2.900% | 7% | [Movie](results/2D/planar.mp4) · [PDF](results/2D/comparison.pdf) · [ParaView](https://github.com/HoussemMouradi/SuperArc/tree/standalone-results/2D) |
| Volume | 1.111% | 2.279% | 3% | [Movie](results/3D/volume.mp4) · [PDF](results/3D/comparison.pdf) · [ParaView](https://github.com/HoussemMouradi/SuperArc/tree/standalone-results/3D) |

The scores compare signed current and voltage over 0–10 ms. Both runs transfer late and overpredict the final peak temperature. The detailed event checks below matter for interpreting these numbers.

## Build and check

Run these commands from the repository root. Python 3.11 or newer with NumPy runs the comparison tests. The remaining packages support visualization and optional input regeneration.

```sh
cd cases/lvcb-cpp
make -j2
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
make test
```

The tests cover property inversion and bounds, changing sparse operators, circuit closure, both initial electrical solves, positive mesh areas, the geometric conservation law, mass, momentum, enthalpy, restart continuity, checkpoint rejection and signed benchmark scoring. The default compiler flags target the current CPU. For a portable build set `CXXFLAGS="-O3 -std=c++17 -Wall -Wextra -Wpedantic"` and use `make -B`.

## Run

Use fresh output paths. These short cases start the real solvers and exercise the file writers.

```sh
build/arc2d --out runs/tiny-2d --end 1e-8 --write 5e-9
build/arc3d --out runs/tiny-3d --end 1e-8 --write 5e-9
```

The full planar workflow includes two restart stages, a combined ParaView time series and the signed comparison. The optional plot and movie steps use Matplotlib, VTK and the system FFmpeg executable with libx264.

```sh
./run-2d.sh runs/planar
python3 tools/plot.py runs/planar/2D
python3 tools/render.py 2 runs/planar/2D runs/planar/2D/planar.mp4
```

| Option | Meaning |
| --- | --- |
| `--inputs DIR` | Directory containing air.csv and planar.dat, plus layers.dat for 3D. Defaults to inputs. |
| `--out DIR` | Required new directory. Existing output is preserved. |
| `--restart FILE` | Load the last saved frame of an earlier stage. Reapply its input paths and desired closure settings. |
| `--end S` | Absolute stop time in seconds. Default 0.01. |
| `--write S` | Time between field snapshots in seconds, starting at the stage origin. Default 50 µs. |
| `--max-dt S` | Upper bound in seconds. Motion also imposes a 150 ns ceiling. |
| `--field-step S` | Frequency control for spatial field solves. Zero requests every accepted step. |
| `--cell-force F` | Direct fraction of the force discretization, between 0 and 1. The rest is projected through velocity nodes. |
| `--opening F` | Fraction of the planar side area available for acoustic mass exchange. |
| `--side-length M` | Effective lateral conduction distance in metres in the planar case. Zero disables the lateral conductive term. |

The scripts pin the selected parameters. Bare executable defaults support sensitivity tests and may differ from the reported settings. A full run is CPU intensive, particularly the first few hundred microseconds in 3D. Each solver process is single threaded. The terminal shows simulated time in µs, accepted steps, A, V, peak K, proposed next step in seconds, elapsed seconds, electric, magnetic and pressure timings, factor counts and rejected trials.

## Inspect results

Open `ParaView/arc.vtk.series` in ParaView and apply the legacy VTK reader. Use **Surface** and select the cell data array **T_K**. Threshold **material** to 1 for gas only. A **Slice** normal to y near the symmetry plane reveals the moving arc. Use **Reflect** about y = 0 for the other half if needed, respecting the parity of vector components. Rescale the temperature range to 293–21,000 K and play the time series. The movie displays one frame per saved state, so use the timestamp for physical time.

The binary legacy files contain triangles or six-node wedges. Coordinates are metres. Each frame has 11 cell arrays. Zero temperature, density and pressure in solids indicate unavailable gas quantities.

| Arrays | Units or interpretation |
| --- | --- |
| material | 1 gas, 2 lower, 3 upper, 4 moving arm, 5 stem, 6 cap, 10–18 plates |
| T_K, pressure_Pa, density_kg_m3 | K, absolute Pa, kg/m³ |
| sigma_S_m, potential_V, joule_W_m3 | S/m, V, W/m³ before the gas source threshold |
| U_m_s, J_A_m2, B_T, Lorentz_N_m3 | Velocity, current density, magnetic flux density and raw force density |

The C++ output directory holds one trace row per accepted step, the initial state, field files, the current restart record and completion timings. The combined bundle retains one shared row at each restart boundary. Stage counters reset on restart. Total mass and energy include the reservoir in 2D and symmetry weighting in 3D. Wall force diagnostics are over the simulated domain. Plate current is the volume integral of the x current density divided by 1 mm and scaled by symmetry. It approximates through-current, including the effect of current entering through plate tips.

## Validation rules

The reference has 41 samples from 0 to 2 ms every 50 µs, 30 more to 5 ms every 100 µs and 25 more to 10 ms every 200 µs. [compare.py](tools/compare.py) interpolates the signed simulated values to those times. It rejects missing start or end times and discontinuous restart chains. Each waveform has its own error

$$
100\,\frac{\sqrt{\sum_{i=1}^{96}(x_i-r_i)^2/96}}{\max_i |r_i|}.
$$

Both errors must be at most 7% for the planar model and 3% for the volume model. No time shift, scale fit, absolute-value transformation or sample exclusion is used. Late negative voltage contributes heavily to the normalization. Inspect the early error plots and event timing as well as the global score.

The first sampled lower-runner transfer uses minus the lower current at least 95% of positive terminal current. Splitting requires all nine signed plate currents to reach 90%. Both require terminal current above 1 A. Interruption uses the first sample from which magnitude stays below 0.1 A through 10 ms. A first crossing can be temporary. The reference comparison points from the preceding analysis were transfer around 0.45–0.50 ms, splitting by 1.35 ms and interruption at 4.8 ms. The terminal CSV independently supports the interruption check. The transfer and splitting targets come from the earlier field analysis.

## Inputs and provenance

The two solvers read only the input files. [mesh.py](tools/mesh.py) can regenerate the triangulation with `python3 tools/mesh.py --size 2.15 --out runs/mesh`. Use the checked-in mesh for reproducibility across geometry library versions. The air table is sampled from the equilibrium-air interpolation data in the original model. See [material-provenance.json](inputs/material-provenance.json) and [the theory guide](SOLVER.md).

To reproduce the offline benchmark, obtain the solved model linked in the guide. The extractor checks its SHA-256 before reading any solution blocks.

```sh
python3 tools/reference.py /path/to/low_voltage_circuit_breaker.mph --out runs/recovered.csv
cmp reference/comsol.csv runs/recovered.csv
```

The archive decoder reads the terminal variables directly, retains the first copy of each remesh sample and checks continuity. The independent residual of the reference circuit stays below 0.001 V. The reference peak temperature is a diagnostic estimate based on candidate nodal values near a unit-valued auxiliary field. It is excluded from the pass calculation. The original MPH is not redistributed.

## Planar results

The [selected planar run](results/2D/metrics.json) has 3.091% current error and 2.900% voltage error over all 96 samples. Its 41,774 accepted steps include 121 saved states across two stages. The [sampled comparison](results/2D/matched.csv) and [printable plots](results/2D/comparison.pdf) include the discrepant events.

![Planar terminal and event comparison](results/2D/comparison.png)

The selected closure uses 6 mm effective gas thickness, 29% open area, 0.7 mm thermal mixing length and projected nodal forcing. The opening and length were varied using this benchmark. An earlier 32% opening with a 1 mm length gave 3.349% and 3.578% errors. Both pass the terminal limits. The selected case reaches sustained interruption at 4.8 ms. Its lower-runner transfer at 1.3 ms and the first nine-plate crossing at 2.1 ms are late. The 10 ms peak is 1,623 K versus the estimated 1,099 K reference. Local field accuracy remains unverified.

[Watch or download the 2D movie](results/2D/planar.mp4) · [Download field archives from the results branch](https://github.com/HoussemMouradi/SuperArc/tree/standalone-results/2D) · [VTK verification](results/2D/field-check.json)

The 2D solver took 252.4 seconds over the two stages on the shared machine, with other simulations running. There were 33,758 requests for spatial updates including stage initialization. The code skipped 13,320 identical operators. It performed 1,011 electric factorizations and six magnetic factorizations. Electric and magnetic timings include factor time. Pressure correction took 72.1 seconds.

## Downloading a saved run

The [results branch](https://github.com/HoussemMouradi/SuperArc/tree/standalone-results) keeps bulky fields separate from the source. Each numbered ZIP is an independent archive. Extract every numbered file for a dimension into the same directory. The first holds general files and restart states. The remainder hold the VTK time series. The checkpoints folder is for intermediate recovery only.

```sh
git clone --depth 1 --single-branch -b standalone-results https://github.com/HoussemMouradi/SuperArc.git runs/download
(cd runs/download && sha256sum -c SHA256SUMS)
for file in runs/download/2D/*.zip; do unzip -q "$file" -d runs/inspect; done
python3 tools/verify.py runs/inspect/2D
for file in runs/download/3D/*.zip; do unzip -q "$file" -d runs/inspect; done
python3 tools/verify.py runs/inspect/3D
python3 tools/report.py runs/inspect runs/compare.html
```

The verifier reconstructs the scores and checks the stored matched rows, timestamps, positive cell Jacobians, integration volume, gas mask, peak temperature and terminal power in each field frame.

## Volume workflow

```sh
./run-3d.sh runs/volume staged
python3 tools/verify.py runs/volume/3D
python3 tools/plot.py runs/volume/3D
python3 tools/render.py 3 runs/volume/3D runs/volume/3D/volume.mp4
```

The force discretization is a numerical modeling choice. The three tested profiles share the same circuit, source terms, geometry, materials and 0–0.25 ms opening with 60% cell force. This short first stage lets runs branch from the same state. The time-dependent blends are explicitly specified in the shell script. The simulator has no access to benchmark waveforms. These sensitivity runs use the benchmark to choose a discretization, which limits extrapolation to a different breaker.

| Profile | Direct cell fraction after 0.25 ms | Restart boundaries in ms |
| --- | --- | --- |
| baseline | 0.60 throughout | 0.25, 1, 2, 5 |
| direct | 0.90 throughout | 0.25, 1, 2, 5 |
| staged | 0.90 to 0.60 ms, fully projected to 1.20 ms, then 0.60 | 0.25, 0.60, 1.20, 2, 5 |

The corresponding projected fraction is one minus the direct fraction. A projected force distributes the load to free velocity nodes and diverts the constrained portion to the wall. It can materially change when the arc leaves the moving arm. A held electric field is also a numerical approximation. Record the command line, frame spacing, compiler and hardware when comparing repeats.

The volume workflow saves 96 unique frames. The 50, 100 and 200 µs intervals match the reference sampling. The extra digits in the 0.6 ms boundary preserve the floating-point timestamp of the original branch checkpoint.

### Replaying the original stage builds

The development run used GCC 14.2.0 on a Xeon Platinum 8573C. Standard runs compile the working tree. To use the exact historical source at each stage from a full Git clone, run `REPLAY=1 ./run-3d.sh runs/replay staged`. The script extracts only the Makefile and source under the output directory. It leaves the checkout unchanged.

The 0.25 ms checkpoint came from f2d3e40. Then 16c17bf added pressure and factor-address caching. The last build, 9ba799a, exposed the lateral heat exchange option in 2D. That build was used after 5 ms for the baseline and staged profiles, and after 2 ms for the direct profile. Even algebraically equivalent code can change floating-point rounding and the step controller. A repeat of the opening using the last build took 4,946 steps instead of 4,945. The maximum difference at the six saved times was 0.00118 V. The archived VTK series and traces retain the actual results used for scoring.

## Volume results

The selected 3D run uses the staged force blend. It had the lowest normalized RMS error in each waveform among the three complete profiles. The direct profile also met both 3% thresholds. The original baseline missed the voltage limit. See [matched samples](results/3D/matched.csv), [metrics](results/3D/metrics.json), [printable plots](results/3D/comparison.pdf) and [the field checks](results/3D/field-check.json).

| 3D profile | Current NRMSE | Voltage NRMSE | Transfer | Splitting | Interruption | Peak at 10 ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Baseline](results/sensitivity/baseline/metrics.json) | 2.113% | 3.367% | 0.60 ms | 1.10 ms | 5.00 ms | 2,264 K |
| [Direct](results/sensitivity/direct/metrics.json) | 1.489% | 2.671% | 0.70 ms | 1.10 ms | 4.90 ms | 2,600 K |
| [Staged](results/3D/metrics.json) | 1.111% | 2.279% | 0.75 ms | 1.25 ms | 5.00 ms | 2,080 K |
| COMSOL comparison | — | — | 0.45–0.50 ms | 1.35 ms | 4.80 ms | ~1,099 K |

![3D comparison](results/3D/comparison.png)

Terminal error and spatial agreement are separate. For example, the staged run still carries 27.49 A at 4.7 ms when the reference carries 2.12 A. Its maximum voltage discrepancy is 27.48 V at that point. The late current decay, early entry into the splitter stack and slower cooling are remaining model errors. Refining the plate tips and testing heat losses and force projection on another case would help isolate them.

### Performance of the selected 3D run

The six staged intervals took 2,278 seconds in total on this shared computer, measured by adding their individual elapsed times. This excludes the other trials, compiling, animation and packaging. The [stage table](results/3D/performance.csv) records the counters. The first two entries come from the progress log at the saved branch points. The remaining entries use stage timing files. Timings depend strongly on the number of simultaneous jobs.

| Quantity | Recorded result |
| --- | ---: |
| Accepted steps | 38,298 |
| Rejected trials | 4 |
| Electrical work including rescaling | 891 s |
| Magnetic work | 218 s |
| Pressure solution | 587 s |
| Remaining work including gas transport and output | 582 s |
| Electric numeric factorizations | 2,078 |
| Magnetic numeric factorizations | 8 |

Only two magnetic factorizations were needed from 2 to 10 ms, one at each restart. Electrical conductivity still changes as the channel cools. There were 587 electric numeric factorizations over those 20,995 steps. Once conductivity is unchanged on the stopped mesh, circuit rescaling can avoid both spatial solves. The maximum relative total gas mass drift in the selected run was below 4.4 × 10⁻¹⁴.
