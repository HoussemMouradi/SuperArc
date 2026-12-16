# Standalone SuperArc solver guide

## Scope

The reference is COMSOL 6.4, *Switching Arc Discharges in Low Voltage Circuit Breakers*. The [solved model](https://www.comsol.com/model/download/1483631/low_voltage_circuit_breaker.mph) supplies the circuit benchmark and equilibrium-air property data. This reconstruction implements a reduced arc model independently. Both executables use SI units internally and stop at an absolute time in seconds. The conducting channel is already seeded at the first step. Neither breakdown nor a contact bounce law is solved.

The observable of interest is the signed terminal current and voltage of the complete device. A waveform pass does not validate every field, the arc location, the timing of transfer, or thermal recovery. No measured current, voltage, split time, arc speed or extinction time is imposed on a simulation.

## Reading the code

| Source | Main responsibility |
| --- | --- |
| [2d/main.cpp](src/2d/main.cpp), [3d/main.cpp](src/3d/main.cpp) | Select the planar or volume specialization at compile time. |
| [driver.hpp](src/driver.hpp) | Parse the case, initialize or restore, control time steps and call gas, field and output routines. |
| [model.hpp](src/model.hpp) | Vector operations, R–L circuit, air interpolation, topology and contact motion. |
| [fields.hpp](src/fields.hpp) | Compute unit-voltage conductance, close the circuit, scale fields and track terminal balances. |
| [2d/planar.hpp](src/2d/planar.hpp) | Linear triangles and a finite-depth approximation to the transverse magnetic field. |
| [3d/volume.hpp](src/3d/volume.hpp) | Coupled wedge finite elements, depth current and magnetic projection. |
| [sparse.hpp](src/sparse.hpp) | Symmetric sparse assembly, ordering, block Cholesky and preconditioned conjugate gradients. |
| [flow.hpp](src/flow.hpp) | Moving-volume gas transport, energy and momentum exchange, pressure correction and step rejection. |
| [output.hpp](src/output.hpp) | Time histories, restart records and single-precision binary VTK with physical times. |

## One time step

```mermaid
flowchart TD
    A[Initial or accepted gas state] --> B[Air properties and conductivity]
    B --> C{Refresh spatial fields?}
    C -->|Yes| D[Unit-voltage electric solve]
    D --> E[Conductance and external circuit]
    E --> F[Magnetic solve and force]
    C -->|No| G[Update circuit and rescale held fields]
    F --> H[Advance contact and swept face volumes]
    G --> H
    H --> I[Joule power, losses, diffusion and momentum sources]
    I --> J[Predict enthalpy and velocity]
    J --> K[Two pressure and conservative transport passes]
    K --> L{Within CFL, temperature and material limits?}
    L -->|No| M[Restore geometry and halve time step]
    M --> H
    L -->|Yes| N[Accept mass, velocity and enthalpy]
    N --> A
    N --> O[Record balances and scheduled field frames]
```

In the actual loop the field update at the end of an accepted step prepares sources for the next step. The output at a scheduled time uses the refreshed fields. Power and loss columns in each trace row describe the step just taken.

## Geometry, materials and initialization

The active section lies in the x–z plane. [mesh.py](tools/mesh.py) constructs the runner offsets, the hinge and connection, plastic and nine separate 1 mm plates on a 3 mm pitch. It triangulates the boundaries and smooths two displacement modes on a spring graph. For a vertex with stored vectors **s** and **c**, the position is

$$
\mathbf{x}(t)=\mathbf{x}_0+\mathbf{s}\sin(\theta)+\mathbf{c}(\cos(\theta)-1),
\qquad \theta=\min(180t,0.36).
$$

The sign of rotation is built into the sine mode. The arm rotates about x = 0, z = 24 mm, with a flexible stem towards the fixed runner. The angular stop is at 2 ms. The solver checks signed area at every new angle. Keeping connectivity fixed lets it reuse sparse structures. The benchmark remeshes, so local interpolation and peak temperatures can differ.

The supplied section has 2,206 vertices, 4,312 triangles and 2,974 planar gas cells. The three-dimensional half chamber spans 0 to 8 mm, with planes at 0, 1, 2, 3, 4, 6 and 8 mm. Its 25,872 wedges include 20,412 gas cells. Six-node wedges share degrees of freedom across depth. Layer tags approximate the slope of the splitter cutouts by steps. The lower and upper terminals lie on x = 0 at z = 0–2.5 and 37.5–40 mm. The 3D terminal and total power integrals are doubled by symmetry.

| Material ID | Interpretation | Electrical conductivity in S/m | Relative permeability |
| --- | --- | --- | --- |
| 1 | Equilibrium air | Tabulated, floor 0.001 | 1 |
| 2, 3 | Lower and upper runners | 1,000,000 | 1 |
| 4, 5 | Moving arm and flexible stem | 1,000,000 | 1 |
| 6 | Cap | 1 | 1 |
| 10 through 18 | Splitter plates | 1,000,000 | 1,000 |

Initial pressure is 101,325 Pa. The gas starts at rest. For coordinates expressed in mm the seed is

$$
T_0=293.15+14000\exp[-((x-24)/2.5)^2-(y/2)^2-((z-27)/1.5)^2].
$$

The cell-center samples differ from a nodal maximum. The air table stores temperature, density at reference pressure, specific enthalpy, conductivity, thermal conductivity, viscosity, net emission coefficient and specific heat. Its [provenance]$inputs/material-provenance.json$ records interpolation, source limits and extrapolations. Runtime lookup is piecewise linear in temperature or enthalpy. The hottest rows extrapolate several properties beyond their original individual ranges. Thermodynamic pressure follows the approximation $p=p_0 m/[V\rho_0(T)]$. The code rejects unsupported enthalpies.

## Electrical and magnetic subproblems

For a unit voltage difference, minimize the resistive energy by solving

$$
\nabla\cdot(\sigma\nabla\phi)=0, \qquad
\mathbf{J}=-\sigma\nabla\phi, \qquad
q_J=|\mathbf J|^2/\sigma.
$$

The boundary outside the two terminals has zero normal current. Shared nodes provide continuous potential at the gas–metal interfaces. Floating plates have no prescribed voltage. Each element contributes $K_{ab}=\int \sigma\nabla N_a\cdot\nabla N_b\,dV$. Local potential differences yield the residual and terminal fluxes. This avoids subtracting two large assembled currents across nearly equipotential metal. Both relative terminal imbalance and power disagreement must be below $10^{-8}$, with up to two refinement passes.

In the planar model the shape gradients are constant in a triangle. The volume model uses a product of triangular barycentric functions and two linear depth functions. Integrating the depth shape products gives 1/3 on the same plane and 1/6 across planes. Triangular products for the depth derivative give 1/6 on the same vertex and 1/12 on distinct vertices. The code integrates the mean square of each current component before forming Joule power. Squaring the mean alone loses the power in through-depth variations.

The unit-voltage dissipation summed over the complete device gives conductance $G$. With $V_s=220\sqrt2\cos(2\pi 50t)$ V, $R=0.2\,\Omega$ and $L=100\,\mu H$, backward Euler gives

$$
I_{n+1}=\frac{V_s(t_{n+1})+(L/\Delta t)I_n}{R+L/\Delta t+1/G},
\qquad U_{n+1}=I_{n+1}/G.
$$

The initial closure sets the derivative to zero. Circuit current is restored on restart. The electric and magnetic fields scale linearly with signed terminal voltage. Power and Lorentz load scale quadratically.

In 3D the code integrates the in-plane current in depth from the symmetry plane. The particular field satisfies $\partial_y H_{0x}=-J_z$ and $\partial_y H_{0z}=J_x$. A scalar correction enforces magnetic flux continuity weakly,

$$
\int \mu\nabla\psi\cdot\nabla v\,dV=\int \mu\mathbf H_0\cdot\nabla v\,dV,\qquad
\mathbf B=\mu(\mathbf H_0-\nabla\psi).
$$

The correction vanishes on the symmetry plane. The natural condition on other exterior faces excludes normal magnetic flux. This is a finite-domain magnetostatic approximation. The planar model instead solves a screened transverse-field equation with a zero exterior value. The screening coefficient is $12/D^2$ for enclosure depth $D=16$ mm. A parabolic depth profile gives the drive multiplier $r(3-r^2)/2$ for planar thickness ratio $r=d/D$. This assumption replaces the unresolved return field.

## Gas update

Each face has an oriented area vector, distance along the face normal and mesh volume sweep. The in-plane sweep is the mean of old and new face vectors dotted with mean vertex velocity. Opposite cells share exactly one flux. The tests check the swept volume against cell-volume change.

The electromagnetic force density is $\mathbf J\times\mathbf B$. Free velocity nodes receive volume-weighted cell contributions. Velocity constraints transfer the corresponding portion to the wall. The cell source blends this projected force with a selectable fraction of direct cell force. Gravity acts along negative z. Diffusion uses centered conductivity and viscosity on internal faces. Walls use relative wall velocity and thermal resistance $1/600+\ell/k$ in SI units. The midplane constrains the normal velocity.

Above 3,000 K the gas receives the following additional volumetric heat source,

$$
q=q_J-4\pi\,\mathrm{NEC}+\frac{5k_B}{2e}\mathbf J\cdot\nabla T.
$$

The gradient uses a face sum. The source threshold prevents the background conductivity floor from acting as a cold ignition model. Solids carry current but have no evolved solid enthalpy equation.

Planar flow can exchange mass and upstream enthalpy with a well-mixed volume representing the remaining chamber depth. Its effective area per cell is twice the triangle area times the opening fraction. The approximate normal speed is the local pressure difference divided by the sum of the two acoustic impedances $\sqrt{\rho p}$. The reservoir receives outgoing mass and energy and absorbs outgoing in-plane momentum. Its thermal state and pressure evolve. With a positive side length, the reservoir also receives Fourier heat over both side faces. The heat flux uses the mean of the local and reservoir conductivities times their temperature difference divided by the specified mixing length. This effective distance approximates a thermal boundary layer and is a calibration parameter. The volume code resolves the transverse fluxes directly.

The pressure predictor combines relative advective volume flux with a pressure-difference term. Define $c_f=\Delta t |S_f|/\ell_f$ and storage $s_i=V_i\rho_0(T_i)/p_0$. The correction matrix contains diagonal storage plus a graph Laplacian with edge weights $\Delta t c_f$. The right side measures the discrepancy between old mass, predicted thermodynamic mass and outgoing transported mass. A Jacobi-preconditioned conjugate gradient solve reduces the maximum cell residual relative to mass below $10^{-8}$. Two passes correct fluxes, rebuild conserved mass, momentum and enthalpy from the original state and update properties. Face transport is first-order upwind. Pressure tractions act on internal faces and walls.

The code rejects a step above 0.30 outgoing mass fraction, above 300 K change, at nonpositive mass, or after a pressure or property failure. It rolls the mesh back and halves the step. Accepted growth is at most 20% with targets 0.24 and 220 K. The initial step is 1 ns, capped at 150 ns during motion, then 300 ns in 2D and 400 ns in 3D by default.

## Cost and accuracy controls

* Sparse graph ordering occurs once. Each projected vertex represents an entire depth column. The seven-component blocks have a padded lane for AVX-512 on supported builds, with portable scalar loops otherwise.
* The factor layout stores only the upper triangle and its fill. Coalesced links retain their block addresses. Numeric Cholesky factors precondition up to eight conjugate gradient iterations. A failed iteration budget triggers fresh factorization. The residual targets relative to the right-hand-side norm are $10^{-7}$ for electricity and $10^{-6}$ for magnetics. Charge and power receive separate checks.
* After contact motion stops the magnetic matrix is constant. Its final factor is reused directly. When every conductivity and the angle are unchanged, the spatial solution can also be reused exactly up to circuit rescaling.
* During a field hold, spatial fields are approximate and circuit evolution continues at every gas step. The default refresh interval is 200 ns in 2D and 300 ns in 3D. A cumulative sum of stepwise maximum temperature changes of 300 K, a scheduled frame, or a voltage magnitude below 1 mV requests an earlier update. Setting `--field-step 0` requests every step. A changed output cadence can change the trajectory.
* Pressure iterations use an internal-face list without wall or geometry data. Stationary geometry skips vertex and face recomputation once wall motion clears.
* The restart record stores gas mass, enthalpy and velocity, reservoir state, circuit current, time, proposed step and an input fingerprint. It reconstructs solver caches. Restart boundaries and floating-point hardware can produce small differences that grow during transfer. Supply the same run options again.

## Limits of interpretation

These closures omit electrode sheath drops, detailed ionization kinetics, ablation, ferromagnetic saturation, eddy-current transients, pressure-work and viscous heating terms in the enthalpy equation, and radiative transport beyond the emission table. The first-order transport and coarse mesh can broaden the channel. Force projection and the side reservoir affect transfer timing. The recorded energy error tests the implemented gas enthalpy balance. It is not a whole-device thermodynamic balance. The benchmark is a single numerical case used for model selection. Independent experimental validation and mesh convergence are still needed.
