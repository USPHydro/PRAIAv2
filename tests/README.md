# Tests

Local algebra of the coupled charge/diffusion elimination (no input files):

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
| `compare_reference.py` | Maximum error of a Gubser or Bjorken run against the reference solution |
| `compare_runs.py` | Step-by-step comparison of two runs, to the printed precision |

```bash
python3 tests/diffusion_modes.py A ./build/PRAIA ./data_modes --hx 0.2 0.1 0.05
```

`diffusion_modes.py` writes its initial conditions and outputs to the given folder and prints the
errors for every resolution. The errors should fall by about four when `hx` is halved.
