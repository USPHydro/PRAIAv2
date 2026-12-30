```
#######################################################################################
///////////////////////////////////////////////////////////////////////////////////////
//                                                                                   //
// 8 888888888o   8 888888888o.            .8.           8 8888          .8.         //
// 8 8888    `88. 8 8888    `88.          .888.          8 8888         .888.        //
// 8 8888     `88 8 8888     `88         :88888.         8 8888        :88888.       //
// 8 8888     ,88 8 8888     ,88        . `88888.        8 8888       . `88888.      //
// 8 8888.   ,88' 8 8888.   ,88'       .8. `88888.       8 8888      .8. `88888.     //
// 8 888888888P'  8 888888888P'       .8`8. `88888.      8 8888     .8`8. `88888.    //
// 8 8888         8 8888`8b          .8' `8. `88888.     8 8888    .8' `8. `88888.   //
// 8 8888         8 8888 `8b.       .8'   `8. `88888.    8 8888   .8'   `8. `88888.  //
// 8 8888         8 8888   `8b.    .888888888. `88888.   8 8888  .888888888. `88888. //
// 8 8888         8 8888     `88. .8'       `8. `88888.  8 8888 .8'       `8. `88888.//
//                                                                                   //
///////////////////////////////////////////////////////////////////////////////////////
#######################################################################################

                 /%#
                ###//                             
               %###//#
               ####//(/      /%(####%.                       
               &###////  /*#####///(
               .####*//%####(////(
  .%#&####&#####(###/(##%#(/////
%//////////**#%####/###%###%###&###%                   @@@
     #%/%///(//###&##(##//////*/%#%#%&(         @ @@@@(@@(/@ @@@ 
            (%###%/// (*/%(/(//(///////%(          @@@@@@@@@@@
          /%%##(//*,   /*//                  @@@@@@@@@@@@(/(((((@@(((@@
         %####////#     (/(*            @@/@@((@@@@@@(@%((/(@((((/((@@@((%@
        .###/*/(#        (/*/         %@((@((((@@@/@/((@@(((/((@@/((((((/@((@((@@
        .##//(           .///      @@#@/((//@/(/@@(/(/(/(/(/((/@@/(((/((/(@/(/@@@@@
         &,               #((/     @@((((((@/(((@//((@@(((((/(((@@((((@/((((((((@@@@
                          ////*        @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
                           (//*       @@..@@@@@&....%@,..@@@@@@@@@........%@
                          .*((/      @@.../@@@@..........@@@@@@@@@.........@@
                          /////      @@....@@@&..........@@@@@@@@@.........@@
                          (//*       @@....@@@@..........@@@@@@@@@,........@@
                         ///*/       @@@@@@@@@@(......../@@@@@@@@@&,.......@@
***************************************************************************************
***************************************************************************************
********* ..... .............          ....  ......*************************.....   ...
.....................................//*//#######....///////......******.........    ..
.#..,*,.#./*...............*//(.*./.../,.(((%%#  (#.((#/....   .          .      ......
.//////////*##.###(##(#./// ,...../...(%%((%%####/%%/#####(.,//...      ........,,*#///
*##/..######.....*/////././././/,/.//,//%%%#%%%%%%(###(%((*###((######.#((#.(*.#*  #///
.##########///..//./././,//////..///(////%%%#######%#%%%%(%%%%(%**##(####(##(#*.((/(,,(
#######################################################################################
                    VISCOUS RESISTIVE MAGNETOHYDRODYNAMIC SIMULATOR
#######################################################################################

                                          *P*raia is a viscous
                                          *R*esistive
                                         m*A*gneto
                                hydrodynam*I*c
                                     simul*A*tor
```

PRAIA solves the equations of relativistic viscous hydrodynamics coupled to Maxwell's equations in (3+1) dimensions, using the Smoothed Particle Hydrodynamics (SPH) method in Milne coordinates. It is written in C++17 and parallelized with OpenMP, and it is designed for simulations of relativistic heavy-ion collisions.

> **Project status:** PRAIA is research code under active development. Interfaces and file formats may change, and the documentation is being expanded.

## Features

- Relativistic viscous hydrodynamics with shear and bulk viscosity
- Electromagnetic fields evolved together with the fluid, with optional backreaction
- External fields from spectator nucleons
- Diffusion of baryon and electric charge: relaxation-type currents driven by κ_XY ∇(μ_Y/T) and by the electric and magnetic fields, with coupling between B and Q through κ_BQ
- Constant or kinetic κ_BB, and an optional causal floor on the relaxation time τ_V
- Axial charge density, with optional anomalous currents (CME, CSE and the E·B source, not validated) and an initial condition from the gluon fields before the hydrodynamics (glasma or flux tubes)
- Ideal-gas and tabulated equations of state, including tables at finite baryon density and at finite baryon, electric and axial density
- Event-by-event initial conditions from [AMPTGenesis](https://github.com/USPHydro/AMPTGenesis)
- Switching hypersurface at constant temperature or constant energy density, with the thermal and kinematic vorticity, the charge currents and the diffusion coefficients at freeze-out
- Bjorken and Gubser tests with electromagnetic fields

Some options are still experimental. See [Current limitations](#current-limitations).

## Requirements

- A C++17 compiler
- CMake 3.16 or newer
- OpenMP

No other external library is needed.

## Build

```bash
git clone https://github.com/USPHydro/PRAIAv2.git
cd PRAIAv2
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

This creates two executables:

| Executable | Purpose |
|---|---|
| `build/PRAIA` | Main hydrodynamic code |
| `build/gubser_ico` | Generator of Gubser-flow initial conditions and reference solutions |

`-DCMAKE_BUILD_TYPE=Release` turns on compiler optimization. Without it, the code runs much more slowly.

## Quick start: Gubser flow with electromagnetic fields

Run these commands from the project root.

**1. Generate the initial condition and the reference solution:**

```bash
./build/gubser_ico
```

The snapshots are written to `ico_gubser/`, one every 0.1 fm. `ico_gubser/0.csv` is the initial condition at τ = 1 fm.

**2. Run a short evolution, up to τ = 1.1 fm:**

```bash
OMP_NUM_THREADS=4 ./build/PRAIA configs/gubser.cfg \
    --ic_path ./ico_gubser/0.csv \
    --data_path ./data_gubser \
    --final_time 1.1 \
    --electric_diffusion_mode 0 \
    --backreaction 0
```

This takes about one to two minutes on two cores. Diffusion and backreaction are switched off so that the result can be compared directly with the reference solution.

**3. Compare with the reference.** The last output file in `data_gubser/` corresponds to `ico_gubser/1.csv`. For r < 3 fm, the energy density, transverse velocity and electric charge density should agree with the reference to better than 1%.

Energy densities are in fm⁻⁴ in the `ico_gubser/` files and in GeV/fm³ in the PRAIA output. Multiply the former by ħc = 0.19733 GeV fm before comparing.

## Usage

```bash
./build/PRAIA <config_file.cfg> [--option value ...]
```

Command-line options override the values in the configuration file. For the full list:

```bash
./build/PRAIA --help
```

### Main options

| Option | Values |
|---|---|
| `hydrodynamic_mode` | `0` hydrodynamic tests, `1` AMPTGenesis initial conditions |
| `shear_viscosity_mode`, `bulk_viscosity_mode` | `0` off, `1` on, `2` on with initial values set to zero |
| `baryon_density_mode`, `electric_density_mode`, `strangeness_density_mode`, `axial_density_mode` | `0` off, `1` on, `2` on with initial values set to zero |
| `electric_diffusion_mode`, `baryon_diffusion_mode` | `0` off, `1` on. See [Charge diffusion](#charge-diffusion) |
| `electromagnetic_field_mode` | `0` off, `1` on, `2` on with external field |
| `backreaction` | `0` off, `1` on |
| `eos` | `0` ideal gas, `1` one-dimensional table, `2` two-dimensional table at finite baryon density, `3` table in e, n_B, n_Q and n_5, `4` massless quarks and gluons with the three charges. See [Equation of state with all charges](#equation-of-state-with-all-charges) |
| `integrator` | `1` second-order Runge-Kutta, `2` fourth-order Runge-Kutta |
| `switching` | `0` off, `1` constant temperature (`tsw`), `2` constant energy density (`esw`) |
| `surface_format` | `1` 75 columns (default), `0` only the 54 original columns. See [Freeze-out surface](#freeze-out-surface) |

### Equation of state with all charges

With `eos = 3`, `eos_path` is the table written by `EoS_Q5`, in the branch `BEST_EOS_Q5` of [BEST_EOS](https://github.com/USPHydro/BEST_EOS):

```bash
./EoS_Q5 q5/param_q5.cfg table EOS_Q5.bin
```

It gives p, T, s, c_s², μ_B, μ_Q and μ_5 from e, n_B, n_Q and n_5, with the derivatives of p, T and μ in the four variables. The three charges are treated in the same way:

- **Pressure:** Dp = (∂p/∂e) De + Σ_X (∂p/∂n_X) Dn_X, with X = B, Q and 5. In `eos = 2` only n_B enters, and in `eos = 0` and `1` none does.
- **Diffusion:** μ_X/T and its derivatives come from the table for the three charges. `charge_eos_mode` must be 0, all `kappa` options work, also with the axial charge, and Dn_5 enters the gradient of μ_B/T and μ_Q/T.
- **Anomalous currents and freeze-out:** they use the μ_Q and μ_5 of the table. With `eos` ≤ 2 they still use massless quarks.
- **Initial condition:** n_Q and n_5 change p at the same energy density. The initial bulk pressure is corrected, so that p + Π is that of the initial condition file.

The table ends at |μ_B| = 600 MeV, |μ_Q| = 1.5 T and |μ_5| = 1.8 T with the default options of `EoS_Q5`, and n_5/s is then at most 0.06 to 0.12 between 130 and 200 MeV. Where the densities of a particle do not fit, the state is that of reduced densities: n_5 is reduced first, down to the largest value that fits, and n_B and n_Q only if they do not fit with n_5 = 0. The densities themselves are not changed. `eos_domain.dat` gives the amount of fluid above freeze-out in this situation. Check this file first when n_5 or n_B is large.

`eos = 4` is a gas of massless gluons and u, d and s quarks with the three charges. It has p = e/3 and exists for tests.

### Charge diffusion

With `system_dynamics_mode = 0` or `1`, the diffusion currents of B and Q relax towards

κ_XY ∇^μ(μ_Y/T) + σ^E_X E^μ + σ^B_X B^μ

with relaxation time τ_X = C_X/T. All coefficients are dimensionless:

| Option | Default | Meaning |
|---|---|---|
| `kappa_bb`, `kappa_bq`, `kappa_qq` | 0 | κ_XY/T², symmetric and positive semidefinite |
| `kappa_b_mode` | 0 | `0` κ_BB from `kappa_bb`, `1` kinetic κ_BB, see below |
| `kappa_b_coeff` | `tauvt_b` | C_B of the kinetic κ_BB |
| `tauvt` | 1 | Default for the three options below |
| `tauvt_b`, `tauvt_q`, `tauvt_5` | `tauvt` | C_X in τ_X = C_X/T, for B, Q and the axial charge |
| `vd2_max` | 0 | Causal floor of τ_X: `0` off, or the largest v_d² allowed, between 0 and 1 (exclusive) |
| `conductivity_mode` | 0 | `0` free σ^E, `1` σ^E_X = κ_XQ/T, as required by equilibrium |
| `sigmat`, `sigmat_b` | 1, 0 | σ^E/T for Q and B, used with `conductivity_mode = 0` |
| `sigmab`, `sigmab_b` | 0, 0 | σ^B/T for Q and B |
| `charge_eos_mode` | 0 | `0` μ only from the equation of state, `1` linear closure for the charges without μ |
| `chi_b`, `chi_q` | 1/3, 2/3 | χ_X/T² of the linear closure, μ_X/T = n_X/(χ_X T) |

- `eos = 2` only provides μ_B, and `eos = 0` and `1` provide no μ. `kappa_qq` and `kappa_bq` therefore need `eos` ≥ 3 or `charge_eos_mode = 1`, and `kappa_bb` needs `eos` ≥ 2 or `charge_eos_mode = 1`.
- With `kappa_b_mode = 1`, κ_BB = (C_B/T) |n_B| max(0, coth(|μ_B|/T)/3 − |n_B|T/(e+P)). For |μ_B|/T < 0.01 the finite limit (C_B/T)/(3 ∂(μ_B/T)/∂n_B) is used. It needs μ_B, `kappa_bb = kappa_bq = kappa_qq = 0` and, with `eos = 2`, no axial charge. With `conductivity_mode = 1` it gives σ^E_B = 0.
- **Causality:** the diffusion signal speed v_d² is the largest eigenvalue of (κ/τ)·∂(μ/T)/∂n. PRAIA requires v_d² < 1 whatever the fluid velocity. If v_d² ≥ 1, or if the local problem is singular, it stops when this happens in particles above freeze-out and only warns for colder ones. With the linear closure and one charge, v_d² = κ̂/(C χ̂), where the hats are the values given in the options.
- With `eos = 2`, ∂(μ_B/T)/∂n_B grows quickly at low temperature and large μ_B/T. A constant `kappa_bb` that is safe in the plasma can be acausal near freeze-out. The kinetic κ_BB with `kappa_b_coeff = tauvt_b` gives v_d² = 1/3 at small μ_B/T, but in the table `HRG_Holo_CP1000` it passes 1 at μ_B/T ≈ 3 (≈ 4–5 below 0.1 GeV/fm³).
- With `vd2_max > 0`, τ_X of the diffusing charges is multiplied, in each particle, by max(1, v_d²/`vd2_max`). κ does not change. The larger τ_X is used everywhere, including in δ_VV and in the field terms.
- Where ∂(μ_X/T)/∂n_X ≤ 0, κ_XY and κ_YX are set to zero for every Y, and the whole matrix is set to zero if κ·∂(μ/T)/∂n still has a negative eigenvalue. This happens in the regions of a table filled outside its physical domain (μ_B = 0 with n_B ≠ 0, or μ_B capped). `diffusion.dat` counts these particles. Particles that reach these regions, or cold acausal ones, can still spoil their neighbours.
- Keep `time_step` below half of the smallest τ_X.
- **Change of behavior:** `sigmab` used to be read and ignored, with default 1. It is now active, with default 0. Configurations that set it explicitly, such as `configs/ampt_em.cfg`, will use it when the electric diffusion is on.

### Axial charge and anomalous currents

These options need `axial_density_mode` ≥ 1. The axial sector is not validated, see [Current limitations](#current-limitations).

| Option | Default | Meaning |
|---|---|---|
| `axial_initial_mode` | 0 | `0` n_5 = `n5_over_s` · s, `1` and `2` flux tubes, `3` glasma (recommended), see below |
| `n5_over_s` | 0 | Initial axial charge density, n_5 = `n5_over_s` · s, mode 0 |
| `axial_seed` | 1 | Seed of the signs, modes 1 to 3. Change it to repeat the same event with other signs |
| `axial_alpha_s` | 0.3 | Strong coupling of the glasma, mode 3 |
| `axial_tube_radius` | 1 | Radius ρ of the tubes (fm) |
| `axial_tube_time` | 0.6 | Duration of the color fields (fm), mode 2 |
| `axial_qs2` | 0 | Q_s² (GeV²), modes 1 and 2. `0`: 1.25 (√s_NN/200 GeV)^0.3 |
| `sigma_nn` | 0 | Inelastic nucleon-nucleon cross section (mb). `0`: from √s_NN |
| `anomalous_current_mode` | 0 | `0` off, `1` CME, CSE and the axial source, independent of `sigmab` and `sigmab_b` |

With C = N_c Σq_f²/(2π²) and massless u, d and s quarks, `anomalous_current_mode = 1` adds:

- **Axial source:** ∂_μ J_5^μ = C E·B.
- **Chiral magnetic effect (CME):** C μ_5 max(0, 1 − μ_Q n_Q/(e+P)) B^μ in the electric diffusion current, with `electric_diffusion_mode = 1`.
- **Chiral separation effect (CSE):** C μ_Q max(0, 1 − μ_5 n_5/(e+P)) B^μ in the axial diffusion current, with `axial_diffusion_mode = 1`.

Here B^μ is the physical magnetic field, which has the opposite sign to the B^μ stored in the code. With `eos` ≤ 2, μ_Q and μ_5 come from n_Q, n_5 and T for massless quarks, without the μ_5 μ_Q² term in n_5, and they do not change the pressure. With `eos` ≥ 3 they come from the equation of state.

**Glasma** (`axial_initial_mode = 3`, with `hydrodynamic_mode = 1`). J_5^τ is a Gaussian random field with zero mean and the correlation of T. Lappi and S. Schlichting, [arXiv:1708.08625](https://arxiv.org/abs/1708.08625) (Eq. 5.3):

⟨dN_5(x) dN_5(y)⟩ = 3 (α_s N_f)²/[8π²(N_c² − 1)] e_g(x) e_g(y) t⁴ F(Q_s|x − y|), F(z) = [(1 − e^{−az²})/(az²)]⁴, a = 9/16

- The sign changes over a distance of about 1/Q_s, 0.3 to 0.6 fm, instead of the 1 fm of the tubes.
- Q_s comes from the energy density of the fluid at each point, through e_g = N_c² Q_s⁴/(C_F g²). Nothing else depends on √s_NN, K or `initial_time`.
- Two assumptions: the charge is made up to t = min(1/Q_s, τ_0), and e τ is constant from t to τ_0. The typical value is then J_5^τ = 0.062 e(τ_0) t for α_s = 0.3.
- The field is white noise on a lattice of 0.1 fm smoothed by a kernel, so the same `axial_seed` gives the same field for any number of particles or threads.
- The log gives the mean Q_s, the rms of n_5/s and the charge that does not fit in the equation of state. In the initial states of 160 AMPT events, 95% of n_5 fits at 7.7 GeV and about 99% or more above, against 59% to 95% for mode 1 and 34% to 53% for mode 2.
- The model is made for high energies. At 7.7 GeV it is an extrapolation.

**Flux tubes** (`axial_initial_mode = 1` or `2`, with `hydrodynamic_mode = 1`). The gluon fields create axial charge before the hydrodynamics, with a random sign in each nucleon-nucleon collision. The code reads the participants in `spec_path`, takes as a collision each pair with transverse distance below √(σ_NN/π), and gives each one a tube at the middle point, with the sign drawn from `axial_seed`:

dN_5/dη = ± 3 πρ² Q_s⁴/(8π²) ∫₀^τ₀ dτ τ f(τ)

- `1`: f = exp(−Q_s τ), color fields that last 1/Q_s. This is the lower estimate.
- `2`: f = 1 up to `axial_tube_time`. This is the estimate of [arXiv:1711.02496](https://arxiv.org/abs/1711.02496) (Eq. 23), per flavor and summed over u, d and s.

The transverse profile is a Gaussian of width ρ/2, and the tubes go from one beam rapidity to the other. The log gives the number of collisions, the charge of a tube and the rms of n_5/s above freeze-out. `axial_tubes.dat` has the position and the sign of each tube. With `eos = 3`, an n_5 that does not fit in the equation of state is cut to the largest value that does, and the log gives the charge removed. The value of Q_s² below 200 GeV is an assumption. The tubes overlap: at mid-rapidity 11 to 33 of them add up at each point, which makes n_5 large.

These are models of the initial condition. They are in `src/axial_glasma.cpp` and `src/axial_tubes.cpp`, apart from the rest, so that they can move to the generator of the initial conditions.

`configs/diffusion_test.cfg` is a commented example, and `tests/README.md` describes the tests.

### Initial electromagnetic field

With `hydrodynamic_mode = 1` and `electromagnetic_field_mode >= 1`, the initial field and electric current come from the participant protons, integrated over their rapidity. Widths are in fm, except `field_smearing_eta`, and must be positive.

| Option | Default | Meaning |
|---|---|---|
| `participant_field_mode` | 1 | `0` point proton, with the field smoothed over the SPH particles, `1` Gaussian proton |
| `proton_sigma` | 0.485 | Width of the Gaussian proton per axis, in its rest frame: 0.84/√3, from the charge radius. Mode 1 |
| `field_smearing_t` | 0.8 | h of the smoothing spline in x and y. Mode 0 |
| `field_smearing_eta` | 0.8 | h of the smoothing spline in η, dimensionless. Mode 0 |

- In mode 1 the field and the current are those of the same charge distribution, so Gauss's law holds up to the resolution of the particles. J^η ≠ 0 is expected: it is the current of a proton of finite size seen in Milne coordinates.
- In mode 0 Gauss's law fails by about 10%, because a nearly singular field is sampled at few particles.
- Mode 1 also uses the Gaussian proton for the spectators (`nucleon_field_mode = 1`). The spectator field only changes within about 4 `proton_sigma` of a spectator, measured in its rest frame.
- With `electric_diffusion_mode = 0`, n_Q = J^0/u^0, so that the total charge does not depend on the initial velocity. With diffusion, n_Q = u_μ J^μ and the rest of the current goes to V^μ.
- The code prints the initial electric charge in the fluid next to the number of participant protons. They differ, because part of the charge is outside the fluid.
- **Change of behavior:** earlier versions smoothed the field with a truncated kernel of fixed width 0.8. `participant_field_mode = 0` uses the complete kernel and does not reproduce them exactly.

### Electromagnetic field: derivatives and vacuum particles

| Option | Default | Meaning |
|---|---|---|
| `field_gradient_mode` | 1 | `0` symmetric SPH form in both Maxwell equations, `1` energy-conserving form |
| `vacuum_field_mode` | 1 with `hydrodynamic_mode = 1`, `participant_field_mode = 1` and `field_gradient_mode = 1`, otherwise 0 | `1` field-only particles around the fluid |
| `vacuum_radius` | 0 | Transverse radius of the vacuum in fm. `0`: fluid radius + `final_time` - `initial_time` + 1 fm |
| `vacuum_absorb_width` | 3 | Width in fm of the outer layer that absorbs the field |
| `vacuum_absorb_rate` | 4 | Absorption rate at the outer boundary, in 1/fm |

- **Why:** particles at the edge of the fluid have neighbors on one side only. With `field_gradient_mode = 0` the sums behave as if the field dropped to zero there, which creates a false wave that travels inwards and makes the field at the center grow at late times.
- **Derivatives:** in mode 1 the curl of B is symmetric, the curl of E uses differences, and the velocity term is half of each. The field energy is then conserved by the sums, for any arrangement of the particles.
- **Vacuum particles** carry the field only: no current, no energy, no pressure. The hydrodynamic equations do not see them, and they are not written to the output. They start on the lattice of the fluid particles (one per site up to 2h from the fluid, one per 2x2x2 sites beyond), and are pushed by the fluid.
- The vacuum covers the transverse plane, not the two ends in η.
- `field_gradient_mode = 0` with `vacuum_field_mode = 0` reproduces the earlier versions. The vacuum is not allowed with `field_gradient_mode = 0`, because the field then grows without limit outside the fluid.
- `hydrodynamic_mode = 0` (Gubser, Bjorken) has no vacuum, since the field outside the initial condition file is not known.

### Example configurations

| File | Description |
|---|---|
| `configs/gubser.cfg` | Gubser flow with electric charge and electromagnetic fields |
| `configs/bjorken.cfg` | Bjorken flow with electric charge and electromagnetic fields |
| `configs/diffusion_test.cfg` | Diffusion of an electric charge mode in a fluid at rest |
| `configs/ampt.cfg` | AMPTGenesis event with a tabulated equation of state |
| `configs/ampt_em.cfg` | As above, with the charge, diffusion and field options listed |
| `configs/ampt_q5.cfg` | AMPTGenesis event with fields, `eos = 3`, axial charge of the glasma and the anomalous currents |

The AMPT configurations contain paths from the original computing environment. Set `ic_path`, `spec_path` and `eos_path` to your own files before running.

## Output

With `save_evolution = 1`, PRAIA writes to `data_path`:

- `<step>.dat`: fluid, charge and field values for each SPH particle
- `evolution.dat`: global quantities as a function of time
- `evolution_regions.dat`: integrated quantities per step, for `all` particles, the `active` ones (not frozen) and the `emitted` ones (active at the initial time; after freezing, each keeps the values interpolated at its crossing), over all η and for |η| < 0.5 (`_mid`). The header gives column, name and unit. An empty region is `nan`; without switching only `all` is written. The last line is the state in which the last particles froze, one step after the last line of `evolution.dat`
- `diffusion.dat`: only when κ is on, one line per step with the state of the diffusion. The header describes the columns: number of particles, fraction with the causal floor active, largest τ_X factor, largest v_d² before and after the floor, and number of particles with κ set to zero, separately above and below freeze-out, and the largest |V_X|/|n_X| above freeze-out
- `eos_domain.dat`: only with `eos = 3`, one line per step, for the particles above freeze-out: how many have an n_B or n_Q that does not fit in the table, their fraction of the energy and the smallest fraction of n_B and n_Q that fits, and the same for n_5, with the fraction of the sum of |n_5| that does not fit
- `axial_tubes.dat`: only with `axial_initial_mode` = 1 or 2, position and sign of each flux tube

The first columns of `<step>.dat`, counting from 0, are:

| Column | Quantity |
|---|---|
| 0–3 | τ, x, y, η |
| 4–6 | u^x, u^y, u^η |
| 7, 8 | Energy density and pressure (GeV/fm³) |
| 9 | Temperature (GeV) |
| 11 | Bulk pressure (GeV/fm³) |
| 12 | Baryon density |
| 16 | Electric charge density |
| 20–25 | Shear-stress components |

The complete list is in `Simulation::exportData`, in `src/simulation.cpp`. The switching hypersurface is written to `surface_path`, inside `data_path`.

### Freeze-out surface

One line per SPH particle that crosses the surface, with every quantity interpolated to the crossing. Columns are counted from 1. Vector and tensor components are in Milne coordinates, 0 = τ, 1 = x, 2 = y, 3 = η, with signature (+,−,−,−). Upper indices are contravariant and lower indices covariant.

| Column | Quantity | Unit |
|---|---|---|
| 1–4 | τ, x, y, η | fm, fm, fm, 1 |
| 5–7 | u^x, u^y, u^η | 1, 1, fm⁻¹ |
| 8–11 | dΣ_1, dΣ_2, dΣ_3, dΣ_0 (note the order) | fm³ |
| 12, 13, 14 | e, P, T | GeV/fm³, GeV/fm³, GeV |
| 15 | Entropy density | fm⁻³ |
| 16 | Bulk pressure | GeV/fm³ |
| 17–22 | π^11, π^21, π^22, π^31, π^32, π^33 | GeV/fm³ |
| 23–28 | B: μ, n, V^0, V^1, V^2, V^3 | GeV, fm⁻³ |
| 29–34 | Q: the same | |
| 35–40 | S: the same, always zero | |
| 41–46 | Axial charge: the same | |
| 47–50 | E^0, E^1, E^2, E^3, with the spectator field | fm⁻² |
| 51–54 | B^0, B^1, B^2, B^3, with the spectator field | fm⁻² |
| 55–60 | Thermal vorticity ϖ_01, ϖ_02, ϖ_03, ϖ_12, ϖ_13, ϖ_23 | 1 |
| 61–66 | Kinematic vorticity ω_01, ω_02, ω_03, ω_12, ω_13, ω_23 | fm⁻¹ |
| 67–70 | Vorticity vector ω^0, ω^1, ω^2, ω^3 | fm⁻¹ |
| 71–73 | κ_BB, κ_BQ, κ_QQ | fm⁻² |
| 74, 75 | τ_V of B and of Q, with the causal floor | fm |

- The units are those of components without an η index. Each lower index 3 adds a factor of fm and each upper index 3 a factor of fm⁻¹, because x³ = η is dimensionless and g_33 = −τ². For example, ϖ_13/τ is dimensionless.
- ϖ_μν = −½(∂_μ β_ν − ∂_ν β_μ), with β_μ = u_μ/T.
- ω_μν = ½(∇_μ u_ν − ∇_ν u_μ), with ∇_μ = ∂_μ − u_μ u^α∂_α (covariant derivatives), so ω_μν u^ν = 0. Note that ϖ has the opposite overall sign: without acceleration and temperature gradients, ϖ_μν = −ω_μν/T.
- ω^μ = ½ ε^{μναβ} u_ν ω_αβ, with ε^{0123} = −1/τ.
- Without the axial charge, μ_Q is written only with the linear closure (`charge_eos_mode = 1`), as n_Q/(χ_Q T²), and is zero otherwise. The same expression gives μ_B when it comes from the closure. With `axial_density_mode` ≥ 1, μ_Q and μ_5 are those of massless quarks, see [Axial charge and anomalous currents](#axial-charge-and-anomalous-currents). Without it, μ_5 is zero. With `eos` ≥ 3, the three potentials are always those of the equation of state.
- κ and τ_V are zero for a charge without diffusion.
- Gradients at the edge of the initial grid are not reliable, and neither are the vorticities there.

`surface_format = 0` writes only columns 1–54, for programs that read the old format.

## Current limitations

- Strangeness is not evolved, and `system_dynamics_mode = 2` and `3`, which are experimental, do not support charge diffusion.
- AMPT events at 11.5 GeV with a tabulated equation of state do not reach the end yet. The evolution becomes unstable at about 12 fm without diffusion, and at about 5 fm with the kinetic κ_BB and `vd2_max = 0.9`. The instability without diffusion is older than the diffusion implementation.
- In unphysical regions of the table, where ∂(μ/T)/∂n ≤ 0, κ is set to zero.
- **The anomalous currents are not validated.** The E·B source, the CME and the CSE of `anomalous_current_mode` are not covered by the tests. Do not use their results in physics analyses. The evolution of n_5 and its effect on the pressure are tested, see `tests/README.md`.
- n_5 has no loss term. In QCD the gluons remove it, with a relaxation time that is not well known.
- The terms along the vorticity (chiral vortical effect) are not included. The second law requires them together with the CME and the CSE ([arXiv:0906.5044](https://arxiv.org/abs/0906.5044)). They are not small: with the average vorticity, B and μ_Q of an event at 39 GeV at 0.8 fm, the electric current 2C μ_Q μ_5 ω would be about half of the CME. The baryon current also lacks the term that comes from the Landau frame, which is smaller than the CME by a factor μ_Q n_B/(e+P), at most 0.02 in an event at 39 GeV.
- The axial charge has no κ term. With `eos` ≤ 2, κ cannot be used together with `axial_density_mode`.
- `eos = 3` uses μ_S = 0 unless the table was made with `strangeness_neutral = 1`. The strange quarks still count in μ_5.
- The linear closure (`charge_eos_mode = 1`) does not add the corresponding correction to the pressure or to the other equation-of-state quantities.
- PRAIA does not compute the diffusion correction δf to the particle distributions. The freeze-out surface provides the data needed for it.
- `configs/landau.cfg` and `configs/holo3d.cfg` use option names from an earlier version and need to be updated.

## Citation

If you use PRAIA, please cite:

- V. S. Franção, J. de O. Sola, K. P. Pala, F. Grassi, A. V. Giannini and G. S. Denicol, *Relativistic Viscous Hydrodynamics coupled to Electromagnetic Fields: Analytical Solutions and Numerical Benchmarks*, [arXiv:2612.07631](https://arxiv.org/abs/2612.07631) (2026).

For the hybrid simulation chain with AMPT initial conditions, please also cite:

- V. S. Franção, K. P. Pala, A. V. Giannini and F. Grassi, *Pion Femtoscopy in Hybrid Simulations for the Beam Energy Scan and the QCD Critical Point*, [arXiv:2612.25598](https://arxiv.org/abs/2612.25598) (2026).

## Contact

Vinícius Silva Franção, Institute of Physics, University of São Paulo: vinifrancao@usp.br

Questions and bug reports are welcome through [GitHub Issues](https://github.com/USPHydro/PRAIAv2/issues).

## Third-party code

PRAIA includes [cxxopts](https://github.com/jarro2783/cxxopts), distributed under the MIT License. Its license text is in `include/cxxopts.h`.
