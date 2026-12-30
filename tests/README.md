# Tests

Local algebra of the coupled charge/diffusion elimination, of the vorticity and of the Gaussian proton, the equation of state with all charges, and the random field of the initial axial charge (no input files, about 20 s):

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
| `charges.py gubser` | Viscous Gubser flow with n_B, n_Q and n_5 ([arXiv:2503.20021](https://arxiv.org/abs/2503.20021)), against the exact solution. `eos = 4` |
| `charges.py fields` | Ideal Gubser flow with the electromagnetic fields of [arXiv:2612.07631](https://arxiv.org/abs/2612.07631), with n_Q in the equation of state, without and with the Lorentz force |
| `charges.py sound` | Speed of a sound wave with n_B, n_Q and n_5, sensitive to ∂p/∂n_B, ∂p/∂n_Q and ∂p/∂n_5. `eos = 3` |
| `test_eos_charges` (C++, built with the tests) | T, μ and derivatives of `eos = 4`, and of a table for `eos = 3` if given |
| `test_axial_glasma` (C++, built with the tests) | `axial_initial_mode = 3`: Q_s, variance, correlation and net charge of the random field, against [arXiv:1708.08625](https://arxiv.org/abs/1708.08625) |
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

`charges.py` needs SciPy. The Gubser test takes about 4 minutes for `--dx 0.05` with 2 cores, and the sound wave 15 seconds:

```bash
python3 tests/charges.py gubser ./build/PRAIA ./data_gubser_charges --dx 0.1 0.05
python3 tests/charges.py fields ./build/PRAIA ./data_gubser_fields --dx 0.05
python3 tests/charges.py sound ./build/PRAIA ./data_sound EOS_Q5.bin
./build/test_eos_charges EOS_Q5.bin
```

Expected errors:

- **Sound wave:** 1.6% to 1.8% in c_s² for `--dx 0.05`, and 0.3% to 0.5% for `--dx 0.025`. Without the derivatives in the densities the error would be 19% to 36%.
- **Gubser, `--dx 0.05`, up to 1.8 fm:** below 1.1% in e, 0.8% in the densities, 0.3% in T and in the three μ, and 4.2% in the shear stress, as fractions of the largest value for r < 2.5 fm. They are about twice as large for `--dx 0.1`. At 2 fm there are few particles left at the center, and the error in e grows to 2.2%.
- **Gubser with fields, `--dx 0.05`, h = 0.15 fm, up to 2 fm:** below 1.2% in e, 1.1% in n_Q, 0.3% in T and 0.4% in the three μ, 2.9% in E and 5.1% in B without the Lorentz force. With the force and a = 6/5: 1.6% in e, 0.5% in u, 1.8% in n_Q and 2.2% in E, where the force changes them by 18%, 14%, 22% and 7%. It takes about 15 minutes with 2 cores.

The fields need more neighbors than the fluid. With h = 2 dx (`--h 2`) part of the error in E and B follows the axes of the initial lattice (cos 4φ) and does not decrease with dx: it is 1.7% of B for both dx = 0.1 and 0.05. With h = 3 dx it is 0.5%, and the rest is the smoothing by the kernel, which decreases as h². `field_gradient_mode = 0` gives similar errors here (`--gradient 0`).

The charge of the article, a = 6/5, cannot be used with `eos = 4`. Gauss's law gives n_Q = 26 fm^-3 at the center, and massless u, d and s quarks hold at most 0.48 e^{3/4} = 7.7 fm^-3 at 8 GeV/fm^3.
