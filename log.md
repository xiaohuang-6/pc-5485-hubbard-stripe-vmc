# Work Log — PC-5485 (Bug-Fixed Partial Result)

- Audited original `PC-5485` solver (`solve.cpp`) and confirmed three defects:
  1. `pairDD()` triplet-vs-singlet sign bug (`- - +` -> all `+` signs + twist-covariant bond phases).
  2. APBC/PBC mismatch between `build_F()` and `Eloc()` (plus redundant BC loop inside site loop and unguarded `lu_solve_rm` return in `build_F`).
  3. Missing per-distance `P_d(r)` / profile SEMs and correlated block-only energy errors.
- Implemented `solve_fixed_v1` (`data/solve_fixed.cpp.gz`), linked with serial `libsci_gnu` LAPACK `dsyevd_` (eliminating multi-threaded barrier thrashing inside `libsci_gnu_mp` for ~6×–50× speedup), and passed all self-tests (`data/test_output.txt.gz`, exit `0`): exact Jordan-Wigner singlet `pairDD` (`3.053e-15` on `bc=(1,0)`, `3.197e-14` on `bc=(0,1)`), `10/10` exact `U=0` closed-shell checks (`max_slater_err = 1.465e-14`, `max_bdg_1e-5_err = 6.712e-09`), and exact small-cluster enumeration (`4×3` `<H>` `1.26σ`, `6×3` `<P_d(3,0)>` `0.48σ`).
- Executed `32` fresh, 100% completed (`status: "complete"`, `sr_rejected_steps: 0`) VMC/SR runs (`23` primary matched-BC + `9` `bc_y` ablation) at `U/t = 8, t'/t = -0.2, n = 7/8` with `32` independent Markov chains per run.
- Discovered and quantified the `bc_y` `4n`/`4n+2` river shell-filling shift on half-filled `λ_c = 4` stripes (`16×8`: `bc_y=1` beats `bc_y=0` by `0.0164 t/site`; `24×12`: `bc_y=0` beats `bc_y=1` by `0.0068 t/site`).
- Verified primary literature directly from arXiv (`1701.00054`, `1712.05490`, `1905.02658`, `1910.08931`, `2111.04623`, `2303.08376`, `2511.07566`, `2610.30321`, `2611.16430`).
- Losslessly archived all `35` data/source/audit files with deterministic `gzip -9 -n` (`mtime=0`) in `data/manifest.json`.
- Ran `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` twice: byte-identical `check_output.txt` (SHA-256 `704471747653d648760796a44affce02e163a5bbcd0ed035b014fda4126acff6`), `8/8` fail-closed tamper tests rejected.
- Completed packaging at `2026-12-25T07:35:14Z`.
