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
                     RELATIVISTIC VISCOUS HYDR0DYNAMICS SIMULATOR
#######################################################################################
```
```
          *P*raia is a viscous 
          *R*esisitive 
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
- Baryon and electric charge densities with coupled relaxation-type diffusion, driven by gradients of μ/T (matrix κ_BB, κ_BQ, κ_QQ) and by the electric and magnetic fields
- Axial charge density, with a diffusion mode under development
- Ideal-gas and tabulated equations of state, including tables at finite baryon density
- Event-by-event initial conditions from [AMPTGenesis](https://github.com/USPHydro/AMPTGenesis)
- Switching hypersurface at constant temperature or constant energy density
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
| `eos` | `0` ideal gas, `1` one-dimensional table, `2` two-dimensional table at finite baryon density |
| `integrator` | `1` second-order Runge-Kutta, `2` fourth-order Runge-Kutta |
| `switching` | `0` off, `1` constant temperature (`tsw`), `2` constant energy density (`esw`) |

### Charge diffusion

With `system_dynamics_mode = 0` or `1`, the diffusion currents of B and Q relax towards

κ_XY ∇^μ(μ_Y/T) + σ^E_X E^μ + σ^B_X B^μ

with relaxation time τ_X = C_X/T. All coefficients are dimensionless:

| Option | Default | Meaning |
|---|---|---|
| `kappa_bb`, `kappa_bq`, `kappa_qq` | 0 | κ_XY/T², symmetric and positive semidefinite |
| `tauvt` | 1 | Default for the three options below |
| `tauvt_b`, `tauvt_q`, `tauvt_5` | `tauvt` | C_X in τ_X = C_X/T, for B, Q and the axial charge |
| `conductivity_mode` | 0 | `0` free σ^E, `1` σ^E_X = κ_XQ/T, as required by equilibrium |
| `sigmat`, `sigmat_b` | 1, 0 | σ^E/T for Q and B, used with `conductivity_mode = 0` |
| `sigmab`, `sigmab_b` | 0, 0 | σ^B/T for Q and B |
| `charge_eos_mode` | 0 | `0` μ only from the equation of state, `1` linear closure for the charges without μ |
| `chi_b`, `chi_q` | 1/3, 2/3 | χ_X/T² of the linear closure, μ_X/T = n_X/(χ_X T) |

- Only `eos = 2` provides μ_B, and no equation of state provides μ_Q. `kappa_qq` and `kappa_bq` therefore need `charge_eos_mode = 1`, and so does `kappa_bb` with `eos = 0` or `1`.
- With the linear closure and one charge, the diffusion signal speed is v_d² = κ̂/(C χ̂), where the hats are the values given in the options. It must be below 1. PRAIA stops with an error when the local problem becomes acausal in particles above freeze-out, and only warns for colder ones.
- With `eos = 2`, v_d² = (κ_BB/τ_B) ∂(μ_B/T)/∂n_B grows quickly at low temperature, where the baryon susceptibility is small. A constant `kappa_bb` that is safe in the plasma can be acausal near freeze-out. Particles below freeze-out are still evolved, so an acausal cold region can also spoil its neighbours. Check the `[DIFFUSION WARNING]` messages.
- Keep `time_step` below half of the smallest τ_X.
- **Change of behavior:** `sigmab` used to be read and ignored, with default 1. It is now active, with default 0. Configurations that set it explicitly, such as `configs/ampt_em.cfg`, will use it when the electric diffusion is on.

`configs/diffusion_test.cfg` is a commented example, and `tests/README.md` describes the tests.

### Example configurations

| File | Description |
|---|---|
| `configs/gubser.cfg` | Gubser flow with electric charge and electromagnetic fields |
| `configs/bjorken.cfg` | Bjorken flow with electric charge and electromagnetic fields |
| `configs/diffusion_test.cfg` | Diffusion of an electric charge mode in a fluid at rest |
| `configs/ampt.cfg` | AMPTGenesis event with a tabulated equation of state |
| `configs/ampt_em.cfg` | As above, with the charge, diffusion and field options listed |

The AMPT configurations contain paths from the original computing environment. Set `ic_path`, `spec_path` and `eos_path` to your own files before running.

## Output

With `save_evolution = 1`, PRAIA writes to `data_path`:

- `<step>.dat`: fluid, charge and field values for each SPH particle
- `evolution.dat`: global quantities as a function of time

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

The complete list is in `Simulation::exportData`, in `src/simulation.cpp`. The switching hypersurface is written to `surface_path`.

## Current limitations

- Strangeness is not evolved with `system_dynamics_mode = 1`, so it has no diffusion.
- The gradient (κ) term is not available for the axial charge, nor together with `axial_density_mode`.
- `system_dynamics_mode = 2` and `3` are experimental implementations and do not support charge diffusion.
- The linear closure (`charge_eos_mode = 1`) does not add the corresponding correction to the pressure or to the other equation-of-state quantities.
- The particlization output does not include diffusion (δf) corrections.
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
