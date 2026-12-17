# AI Trajectory — PC-2444 (Rigorous Nonlinear Instability of Spherically Symmetric Einstein–Vlasov Equilibria with an Exponentially Growing Linear Mode)

Date: 2026-12-17 UTC
Model: GPT-6 series (xhigh)
Full redacted session record: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (506 chronological events across discovery session `2026-12-17T14:48:38.468Z`–`2026-12-17T15:19:50.918Z` and manuscript finalization session `2026-12-17T15:44:22.748Z`–`2026-12-17T15:55:31.814Z`, carrying original per-event millisecond UTC wall-clock timestamps recovered from local session logs)

## Chronological Summary of Working Sessions

1. **Literature inspection and cutoff analysis (`2026-12-17T14:48:38.468Z` – Stage 1)**:
   - Downloaded and inspected Rein (`arXiv:2305.02098`), Hadžić–Lin–Rein (`arXiv:1810.00809`), Straub–Wolfschmidt (`arXiv:2310.08253`), Andréasson (`arXiv:1006.2248`), and December 2026 preprints (`arXiv:2612.26846`, `arXiv:2612.20737`), verifying that nonlinear radial instability of isotropic Einstein–Vlasov equilibria possessing an exponentially growing linear mode remained open.
   - Established that simultaneous right-$C^1([0, \infty))$ regularity and $\Phi(\eta) \ge c_1 \eta^k$ force $1 \le k < 3/2$ (including the non-$C^2$ corner at $k = 1$), and constructed smoothed energy-shifted initial data $f_0 = F_\delta(z + \delta\xi)$ that are radial, nonnegative, $C^1_c(\mathbb R^6)$, supported in a fixed compact phase-space region $K$, and constraint-compatible.
2. **Transported log-energy label, compact weak comparison, and moving-boundary momentum integration (`Stage 2`)**:
   - Transported the frozen-star logarithmic energy perturbation $u$ ($D_f(z + u) = 0$) and proved first-order weak agreement with the linearized group $U(t)$ on norm-compact test families in $X = L^2_{\mathrm{sph}}(\Omega, e^{\lambda_*} q^{-1}\,dx\,dv)$ via integration by parts without differentiating $u$ or crossing the cutoff corner.
   - Resolved the pointwise pressure trace along particle trajectories by integrating the exact subtracted radial momentum balance $\partial_t j + \partial_r(a p_h) = g_f$ outside the moving trajectory radius $r_{\mathrm{traj}}(t)$ and integrating by parts once in time along characteristics, obtaining block estimates with leading constants independent of block duration $T$ and closing a fixed-block cone-amplification iteration to finite-time weighted $L^1$ exit.
3. **Lean 4.35.0 formalization, 68-identity SymPy + numerical verification, and manuscript finalization (`2026-12-17T15:44:22.748Z`–`2026-12-17T15:55:31.814Z` – Stage 3)**:
   - Formalized all 11 core algebraic, analytic, path-integration, and cone-bootstrap reduction theorems in `PC2444.lean` (Lean 4.35.0, standard axioms only), verified 68 exact SymPy identities, one noncommutative operator-adjoint identity, and 11 numerical quadrature diagnostics in `verify_pc2444.py`, and finalized `PROOF.md` and `README.md`.
