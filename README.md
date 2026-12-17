# PC-2444 · Radial nonlinear instability of Einstein–Vlasov equilibria

[Theorem 1 and proof](PROOF.md) establish finite-time departure from every regular isotropic star in the stated class with a spherical growing mode in the energy space. The initial data are nonnegative, radial, constraint-compatible and arbitrarily close to the star in the uniform norm. One compact support region and one positive lower bound on the energy-weighted $L^1$ distance work for all initial tolerances at that star.

The proof compares a transported energy shift with the linear flow on fixed time intervals. A moving exterior integral of the radial current controls the pressure along characteristics. A cone estimate then amplifies the unstable projection until the weighted distance is bounded below.

## Reproduce the checks

Run the commands from this directory. The recorded run used Python 3.12.13, SymPy 1.14.0, NumPy 2.5.5, Lean 4.35.0 and Mathlib v4.35.0. Install the Python packages in an active virtual environment.

```sh
python -m pip install sympy==1.14.0 numpy==2.5.5
```

For a fresh checkout with Elan and Lake available, populate the project cache first. The files `lean-toolchain`, `lakefile.toml` and `lake-manifest.json` specify the Lean and Mathlib versions.

```sh
lake exe cache get
```

If you already have compiled dependencies for these versions, set `MATHLIB_CACHE` to the corresponding `.lake` directory and skip the download. The default is `.lake` in this directory. The checker reads `packages/*/.lake/build/lib/lean` and `build/lib/lean` under that cache. Set `LEAN_BIN` to select a specific Lean executable.

```sh
python -I -B verify_pc2444.py
```

To regenerate [the recorded output](outputs/verification_output.txt), use

```sh
python -I -B verify_pc2444.py > outputs/verification_output.txt
```

Keep `SKIP_LEAN` unset for the complete run. Use `SKIP_LEAN=1 python -I -B verify_pc2444.py` for the Python checks alone, or `sh check_lean.sh` to compile the Lean file and print the axiom lists.

## Verification results

| Check | Recorded result |
| --- | --- |
| Exact SymPy scalar identities | 68 passed |
| Noncommutative matrix identity | 1 passed |
| Numerical quadrature diagnostics | 11 passed, maximum residual `5.54e-13` against `1e-9` |
| Lean reduction theorems | 11 passed, each with `[propext, Classical.choice, Quot.sound]` |

[verify_pc2444.py](verify_pc2444.py) checks curvature and geodesics, both transport formulations, moment and moving-boundary identities, weak weights, operator symmetries and scalar estimates. It runs [check_lean.sh](check_lean.sh) and validates the Lean version, theorem inventory and axiom lists. The numerical diagnostics use four momentum integrals, three moving endpoints and four weighted matrix tests with a fixed random seed.

[PC2444.lean](PC2444.lean) formalizes the algebraic, analytic, path-integration and cone-bootstrap reductions. [Section 7 of the manuscript](PROOF.md#7-verification-scope) maps those declarations to the proof. The application to regular Einstein–Vlasov solutions, including the use of the Rein–Rendall and Hadžić–Lin–Rein theorems, is given in the manuscript.
