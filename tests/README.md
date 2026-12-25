# Tests

Local algebra of the coupled charge/diffusion elimination, of the vorticity and of the Gaussian proton (no input files):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPRAIA_BUILD_TESTS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

The Python scripts need NumPy, and `compare_reference.py` also needs SciPy.

| Script | Purpose |
|---|---|
| `diffusion_modes.py A` | Damped `cos(kx)` mode of n_Q in a fluid at rest, against the linear solution |
| `diffusion_modes.py B` | The same mode in a fluid moving with v = 0.6. Sensitive to the matrix R and to the `u^i Dalpha` term |
| `diffusion_modes.py eta` | Mode along η, sensitive to `g^{ηη}` |
| `diffusion_modes.py mixed` | B and Q coupled by `kappa_bq` |
| `diffusion_modes.py uniform` | Uniform μ/T must give V = 0 |
| `check_initial_em.py` | Initial field and current of the participants: J^μ, Gauss's law and total charge on a synthetic event, for each `participant_field_mode` |
| `compare_reference.py` | Maximum error of a Gubser or Bjorken run against the reference solution |
| `compare_runs.py` | Step-by-step comparison of two runs, to the printed precision |
| `eos_vd2_table` (C++, built with the tests) | v_d² of the kinetic κ_BB over a tabulated equation of state, and the ratio of its two expressions at \|μ_B\|/T = 0.01 |

```bash
python3 tests/diffusion_modes.py A ./build/PRAIA ./data_modes --hx 0.2 0.1 0.05
```

`diffusion_modes.py` writes its initial conditions and outputs to the given folder and prints the
errors for every resolution. The errors should fall by about four when `hx` is halved.

`check_initial_em.py` runs from the project root and takes one to two minutes:

```bash
python3 tests/check_initial_em.py ./build/PRAIA /tmp/check_em
```

Expected Gauss errors are 1.1e-01 and 1.3e-01 in mode 0, and 9.3e-03 and 6.8e-04 in mode 1, for dx = 0.4 and 0.2.
The charge must be 20.707 in mode 0 and 22.332 in mode 1, with or without diffusion and for both velocities.

`--kappa` and `--vd2-max` test the causal floor. With κ̂ = 0.4 the case is acausal (v_d² = 1.2). With
the floor at 0.5 it must follow the solution with τ = 0.8 fm and v_d² = 0.5:

```bash
python3 tests/diffusion_modes.py B ./build/PRAIA ./data_modes --kappa 0.4 --vd2-max 0.5
./build/eos_vd2_table /path/to/EOS_ vd2.txt
```
