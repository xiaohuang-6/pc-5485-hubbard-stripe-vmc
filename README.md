# PC-5485 — Bug-Fixed VMC/SR Partial Result

Machine-verified **partial result** for Physics Commons **`PC-5485`** (*Ground-state stripe filling fraction and period dependence of d-wave pairing in the strong-coupling t-t' square-lattice Hubbard model*):

- **All three defects in the original `PC-5485` solver (`solve.cpp`) were fixed and re-run from scratch** (`solve_fixed_v1`, serial `libsci_gnu` LAPACK + 32 OpenMP Markov chains):
  1. `pairDD()` triplet-vs-singlet sign bug (`- - +` → all `+` signs + twist-covariant bond phases), verified against an independent Jordan-Wigner Fock-space operator (`3.053e-15` on `bc=(1,0)`, `3.197e-14` on `bc=(0,1)`; old triplet diff `4.335e+00`).
  2. APBC/PBC mismatch between `build_F()` and `Eloc()` (fixed with one matched `(bc_x, bc_y)` across `build_F`, `Eloc`, `pairDD`, and tests, plus `lu_solve_rm`/`dsyevd` guards), verified by `10/10` exact $U=0$ closed-shell checks (`max_slater_err = 1.465e-14`) and exact small-cluster enumeration (`4×3` `<H>` at `1.26σ`, `6×3` `<P_d(3,0)>` at `0.48σ`).
  3. Statistical hygiene: `32` independent Markov chains per run, independent-chain SEMs, per-distance $P_d^{\parallel}(r_y)$ and $P_d^{\perp}(r_x)$ SEMs, time-block rebinning, $\tau_{\text{int}}$, and $E_{\text{kin}}+E_{\text{pot}}$ decomposition.
- **`32` 100% completed (`status: "complete"`, `sr_rejected_steps: 0`) VMC/SR runs** at $U/t = 8, t'/t = -0.2, n = 7/8$: `23` primary matched-BC runs (`8×8`, `16×8`, `20×8`, `24×8`, `28×8`, `32×8`, `20×12`, `24×12`, including independent-seed replicates on `16×8` and `24×8 λ_c=4`) plus `9` boundary-twist (`bc_y`) ablation runs.
- **Headline findings (within this bare Gutzwiller–Jastrow-BdG ansatz):**
  - On `24×8, bc=(0,1)`, half-filled stripe `λ_c=4 (f=0.5)` wins (`-0.696535 ± 0.000094 t/site`, seed 2 `-0.696532 ± 0.000109`), suppressing singlet $P_d^{\text{long}}(y)$ by `9.6×` (`0.00234` vs `0.02252` for paramagnetic $d$-wave).
  - On `16×8, bc=(1,1)`, `λ_c=4` wins (`-0.696724 ± 0.000087`, seed 2 `-0.696729 ± 0.000110`) over `λ_c=0`, `λ_c=8`, and paramagnetic $d$-wave.
  - **`bc_y` `4n`/`4n+2` river shell-filling discovery:** Half-filled `λ_c=4` rivers have $N_h/\text{river} = 0.5 L_y$: on `16×8` (`4n`), `bc_y=1` (`-0.696724`) is **`0.016366 t/site` lower** than `bc_y=0` (`-0.680357`); on `24×12` (`4n+2`), `bc_y=0` (`-0.693073`) is **`0.006791 t/site` lower** than `bc_y=1` (`-0.686282`), placing `λ_c=4` below `20×12 λ_c=5` (`-0.690685`).
- **Variational-gap transparency:** Bare Gutzwiller–Jastrow-BdG lies `~0.050 t/site` above the `24×24` NN-GPEPS benchmark (`-0.746578(9) t`, Chen et al. `arXiv:2610.30321`); thermodynamic limit and long-range SC order are **not** resolved.
- See [`proof.md`](proof.md) for the full bug audit, exact self-tests, primary & ablation tables, Welch CIs, literature comparison, and scope limits.
- Reproduce verification: `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (pure Python 3 stdlib, `check_output.txt` SHA-256 `704471747653d648760796a44affce02e163a5bbcd0ed035b014fda4126acff6`, byte-identical across 2 runs, `8/8` fail-closed tamper tests rejected).
