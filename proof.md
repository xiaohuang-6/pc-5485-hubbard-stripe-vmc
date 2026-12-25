# PC-5485 — Bug-Fixed VMC/SR Study of Stripe-Period Competition, River Shell-Filling BCs, and Singlet d-Wave Pairing in the t-t'-U Hubbard Model

**Problem:** `PC-5485` — *Ground-state stripe filling fraction and period dependence of d-wave pairing in the strong-coupling t-t' square-lattice Hubbard model* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-5485`).
**Claim:** Partial result — **lower-accuracy variational cross-check** whose new content is the bug-fixed 32-run VMC/SR dataset and the explicit boundary-twist (`bc_y`) comparison. The preference for half-filled $\lambda_c = 4$ stripes at $U/t = 8, t'/t = -0.2, \delta = 1/8$ was already reported with more accurate methods (Shang & Yang [`arXiv:2611.16430`](https://arxiv.org/abs/2611.16430); Gu et al. [`arXiv:2507.02644`](https://arxiv.org/abs/2507.02644); Chen et al. [`arXiv:2610.30321`](https://arxiv.org/abs/2610.30321)). Twist-averaged period ordering, thermodynamic limit, and exact ground-state phase are **not** resolved.

## 1. Model and Variational Ansatz

We study the 2D square-lattice $t\text{-}t'\text{-}U$ Hubbard model at $U/t = 8$, $t'/t = -0.2$, and filling $n = 7/8$ (hole doping $\delta = 1/8$, $N_\uparrow = N_\downarrow = N_e/2$):

$$H_{\text{BC}} = -t \sum_{\langle i,j \rangle,\sigma} s_{ij} c^\dagger_{i\sigma} c_{j\sigma} - t' \sum_{\langle\langle i,j \rangle\rangle,\sigma} s_{ij} c^\dagger_{i\sigma} c_{j\sigma} + U \sum_i n_{i\uparrow} n_{i\downarrow},$$

where $s_{ij} \in \{+1, -1\}$ implements **one consistent boundary condition** $(\text{bc}_x, \text{bc}_y)$ across both the physical Hamiltonian $H_{\text{BC}}$, the BdG pairing Hamiltonian, and the gauge-covariant singlet pairing operator $\Delta^\dagger_i$.

The trial wave function is a Gutzwiller–density-Jastrow projected site-centered BdG state,

$$|\Psi\rangle = \exp\!\left(-g \sum_i n_{i\uparrow} n_{i\downarrow} + \sum_{i<j} v_{d(i,j)} n_i n_j\right) \mathcal{P}_N \exp\!\left(\sum_{i,j} F_{ij} c^\dagger_{i\uparrow} c^\dagger_{j\downarrow}\right)|0\rangle,$$

optimized via stochastic reconfiguration (SR). Charge period $\lambda_c > 0$ enforces a site-centered antiphase spin stripe $m_i = m(-1)^{x+y}\sin(\pi x / \lambda_c)$ (spin period $2\lambda_c$, stripe filling $f = \lambda_c / 8$) and charge modulation $\rho\cos(2\pi x / \lambda_c)$; $\lambda_c = 0$ is uniform AF+$d$-wave; $\lambda_c = -1$ is uniform paramagnetic $d$-wave.

## 2. Provenance: Bugs Found and Fixed in the Original Solver

A forensic audit of the original `PC-5485` solver (`solve.cpp`) uncovered **three** defects that invalidated the initial run (`status: "measuring"`, $E/\text{site} \approx -0.549$ to $-0.566\,t$ on $L_y=8$ and $P_d^{\text{long}} \sim 10^{-5}$). All three are fixed in [`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz) (`code_version: "solve_fixed_v1"`), and this submission uses **only** newly generated, 100% completed (`status: "complete"`, `sr_rejected_steps: 0`) runs:

1. **Triplet-vs-singlet sign bug in `pairDD()` (`solve.cpp:362`).** The original code computed `term(i,j,ip,jp) - term(i,jp,ip,j) - term(ip,j,i,jp) + term(ip,jp,i,j)`, which corresponds to the $S_z = 0$ **triplet** pair operator $(c^\dagger_{i\uparrow} c^\dagger_{i'\downarrow} + c^\dagger_{i\downarrow} c^\dagger_{i'\uparrow})/\sqrt{2}$. Expanding the spin-singlet product $\Delta^\dagger_i \Delta_j$ yields **all four `+` signs** (plus twist-covariant bond phases $s(i,d_1)s(j,d_2)$). Against an independent Jordan-Wigner Fock-space operator in `test1`, the old triplet pattern differs from the true singlet by up to **`4.335e+00`** on a single configuration.
2. **APBC-vs-PBC boundary-condition mismatch (`solve.cpp:132-164` vs `Eloc()`).** The original `build_F()` applied APBC (inside the `for (int i = 0; i < L; i++)` site loop) while `Eloc()` and exact-enumeration tests used PBC, flipping the kinetic hopping sign on every seam bond ($1/L_y$ of all vertical bonds, shifting $E/\text{site}$ upward by $\sim +0.12\,t$ on $L_y=8$ and $\sim +0.05\,t$ on $L_y=12$). Fixed by choosing **one** `(g_bcx, g_bcy)` once in `setup_lattice()` (with explicit `--bcx/--bcy` flags so uniform and stripe states share identical BCs at each lattice size), applying `nbsgn[i][d]` identically to `build_F()`, `Eloc()` (including $t'$ diagonal seam bonds), `pairDD()`, and exact checks, and adding `lu_solve_rm()` / `dsyevd_()` failure guards.
3. **Statistical hygiene & solver performance.** Each of the `32` OpenMP threads runs an independent Markov chain with its own seed. `solve_fixed_v1` reports **independent-chain SEMs** across the `32` chains for $E/\text{site}$, $E_{\text{kin}}/\text{site}$, $E_{\text{pot}}/\text{site}$, double occupancy $D$, charge/spin profiles, and **per-distance** $P_d^{\parallel}(r_y)$ and $P_d^{\perp}(r_x)$, plus time-block rebinning curves, $\tau_{\text{int}}$, and exact final-25% SR parameter averaging. Linking serial `libsci_gnu` instead of multi-threaded `libsci_gnu_mp` eliminated nested thread barrier thrashing in `dsyevd_` (~6×–50× wall-time speedup).

### Original Buggy vs. Fixed Impact (Overlapping Configurations)

| Lattice, $\lambda_c$ | Buggy $E/\text{site}$ (status) | Fixed $E/\text{site}$ (`complete`) | $\Delta E_{\text{fix-bug}}$ | Buggy triplet $P_d^{\text{long}}$ | Fixed singlet $P_d^{\text{long}}$ |
|---|---:|---:|---:|---:|---:|
| `20×8` `λ=5` | `-0.563201` (`measuring`) | `-0.688981 ± 0.000098` | `-0.125780` | `1.179e-04` | `7.287e-03` (`62×`) |
| `24×8` `λ=-1` | `-0.549477` (`measuring`) | `-0.671177 ± 0.000098` | `-0.121700` | `1.084e-05` | `2.252e-02` (`2078×`) |
| `24×8` `λ=0` | `-0.552952` (`measuring`) | `-0.677878 ± 0.000115` | `-0.124926` | `1.008e-05` | `4.897e-03` (`486×`) |
| `24×8` `λ=3` | `-0.549481` (`measuring`) | `-0.675508 ± 0.000093` | `-0.126027` | `9.381e-07` | `2.313e-03` (`2465×`) |
| `24×8` `λ=4` | `-0.564434` (`measuring`) | `-0.696535 ± 0.000094` | `-0.132101` | `1.459e-04` | `2.338e-03` (`16×`) |
| `24×8` `λ=6` | `-0.564611` (`measuring`) | `-0.683894 ± 0.000113` | `-0.119283` | `1.299e-04` | `9.415e-03` (`72×`) |
| `28×8` `λ=7` | `-0.565434` (`measuring`) | `-0.680552 ± 0.000115` | `-0.115118` | `9.868e-05` | `1.037e-02` (`105×`) |
| `32×8` `λ=8` | `-0.566288` (`measuring`) | `-0.682892 ± 0.000122` | `-0.116604` | `4.905e-05` | `2.942e-03` (`60×`) |
| `20×12` `λ=5` | `-0.606496` (`measuring`) | `-0.690685 ± 0.000188` | `-0.084189` | `1.104e-04` | `1.657e-03` (`15×`) |
| `24×12` `λ=-1` | `-0.629027` (`measuring`) | `-0.669780 ± 0.000161` | `-0.040752` | `5.757e-06` | `2.061e-02` (`3580×`) |
| `24×12` `λ=4` | `-0.601472` (`measuring`) | `-0.686282 ± 0.000132` | `-0.084810` | `5.741e-05` | `1.239e-03` (`22×`) |

*(Full sanitized snapshot of the original buggy outputs is archived in [`data/original_bug_audit.json.gz`](data/original_bug_audit.json.gz) solely for provenance; no claim relies on them.)*

## 3. Exact Solver Self-Tests (`./solve_fixed_ser --test`)

All tests pass with exit code `0` (archived verbatim in [`data/test_output.txt.gz`](data/test_output.txt.gz)):

```text
[test1 bc=(0,0)] pair-term=6.371e-11 (28) Eloc_err=4.441e-13 singlet_pairDD_err=8.549e-12 (828 pairs) triplet_bug_diff=2.889e+00
[test1 bc=(0,1)] pair-term=3.905e-13 (17) Eloc_err=1.350e-13 singlet_pairDD_err=3.197e-14 (828 pairs) triplet_bug_diff=4.335e+00
[test1 bc=(1,0)] pair-term=1.808e-13 (26) Eloc_err=3.553e-14 singlet_pairDD_err=3.053e-15 (828 pairs) triplet_bug_diff=9.761e-01
[test1 bc=(1,1)] pair-term=1.300e-10 (22) Eloc_err=5.933e-13 singlet_pairDD_err=8.413e-12 (828 pairs) triplet_bug_diff=1.341e+00
[test1 summary] max_term_rel=1.300e-10 (93 terms) max_Eloc_abs=5.933e-13 max_singlet_pairDD_abs=8.549e-12 (3312 pairs) max_triplet_bug_diff=4.335e+00 logder_rel=2.110e-08
[test2 U=0]  4x4  bc=(0,0) Nup=  5 tp= 0.00 gap=2.000 E_ex/site=-1.50000000000000 slater_err=1.776e-15 bdg(1e-5)_err=skip(node)
[test2 U=0]  6x6  bc=(0,0) Nup= 13 tp=-0.20 gap=0.600 E_ex/site=-1.46666666666667 slater_err=1.998e-15 bdg(1e-5)_err=skip(node)
[test2 U=0]  6x6  bc=(0,1) Nup= 12 tp=-0.20 gap=0.078 E_ex/site=-1.32971485720187 slater_err=1.776e-15 bdg(1e-5)_err=1.087e-09
[test2 U=0]  6x6  bc=(1,0) Nup= 12 tp=-0.20 gap=0.078 E_ex/site=-1.32971485720187 slater_err=2.665e-15 bdg(1e-5)_err=3.066e-09
[test2 U=0]  6x6  bc=(1,1) Nup= 12 tp=-0.20 gap=1.132 E_ex/site=-1.40626738450567 slater_err=5.329e-15 bdg(1e-5)_err=skip(node)
[test2 U=0]  8x8  bc=(0,1) Nup= 28 tp=-0.20 gap=0.100 E_ex/site=-1.54646303997674 slater_err=2.442e-15 bdg(1e-5)_err=5.370e-10
[test2 U=0]  8x8  bc=(1,0) Nup= 28 tp=-0.20 gap=0.100 E_ex/site=-1.54646303997674 slater_err=2.665e-15 bdg(1e-5)_err=1.065e-09
[test2 U=0] 24x8  bc=(0,1) Nup= 84 tp=-0.20 gap=0.010 E_ex/site=-1.56147520270039 slater_err=4.441e-15 bdg(1e-5)_err=6.712e-09
[test2 U=0] 24x8  bc=(1,0) Nup= 86 tp=-0.20 gap=0.144 E_ex/site=-1.58108002484598 slater_err=3.109e-15 bdg(1e-5)_err=1.035e-09
[test2 U=0] 24x12 bc=(1,1) Nup=124 tp=-0.20 gap=0.046 E_ex/site=-1.55320759916108 slater_err=1.465e-14 bdg(1e-5)_err=1.309e-09
[test2 summary] max_slater_err=1.465e-14 max_bdg_1e-5_err=6.712e-09
[test3a 4x3 bc=(0,1)] exact <H>=-7.804486 VMC=-7.812373 +- 0.006250 (1.26 sigma); exact <D>=0.43275 VMC=0.43031 +- 0.00118
[test3b 6x3 bc=(1,0)] exact <Pd(3,0)>=0.0022987 VMC=0.0023385 +- 0.0000825 (0.48 sigma)
ALL TESTS PASSED
```

- **Exact singlet `pairDD` (independent Jordan-Wigner Fock-space operator, no `term()` reuse):** max abs error `3.197e-14` (`bc=(0,1)`) and `3.053e-15` (`bc=(1,0)`) over `828` disjoint pairs each on `6×6`; `8.549e-12` (`(0,0)`) and `8.413e-12` (`(1,1)`) on nodal BCs (vs old triplet-bug difference `4.335e+00`).
- **Exact $U=0$ free-fermion energies (PBC `(0,0)` and APBC `(0,1), (1,0), (1,1)`):** all `10/10` closed-shell cases agree to `max_slater_err = 1.465e-14` via direct Slater matrix $F = \Phi_{\text{occ}} \Phi_{\text{occ}}^T$, and all `7/7` nodeless cases agree to `max_bdg_1e-5_err = 6.712e-09` through the production `build_F()` path at $\Delta_d = 10^{-5}$. `verify.py` independently recomputes all 10 exact $U=0$ eigenvalues in pure Python stdlib.
- **Exact small-cluster enumeration:** `4×3` (`λ=2, N_up=N_dn=4, bc=(0,1)`) matches `<H>` within `1.26σ` (`-7.804486` exact vs `-7.812373 ± 0.006250` VMC); `6×3` (`λ=3, N_up=N_dn=2, bc=(1,0)`) matches exact `<P_d(3,0)>` within `0.48σ` (`0.0022987` exact vs `0.0023385 ± 0.0000825` VMC).

## 4. Primary Matched-BC VMC/SR Results (`23` Runs, `U/t = 8, t'/t = -0.2, n = 7/8`)

Every run uses `32` independent Markov chains, explicit forced BCs shared identically within each `(Lx, Ly)` group, `sr_rejected_steps: 0`, and finishes with `status: "complete"`. All `±` uncertainties are independent-chain SEMs across the `32` chains.

| Lattice | `bc` | $\lambda_c$ ($f$) | Seed | $E/\text{site} \pm \text{SE}_{\text{chain}}$ | Naive blk SE ($\tau_{\text{int}}$) | $E_{\text{kin}}/\text{site}$ | $E_{\text{pot}}/\text{site}$ | $D$ | $P_d^{\text{long}}(y) \pm \text{SE}$ | $\Delta n_x$ | $\max|m_s(x)|$ | $\Delta_d$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `8×8` | `(0,1)` | `-1` (paramag d) | `548601` | `-0.664291 ± 0.000143` | `0.000143` (`τ=0.50`) | `-1.00658` | `0.34229` | `0.04279` | `2.58325e-02 ± 9.77e-05` | `0.0005` | `0.0032` | `0.1674` |
| `8×8` | `(0,1)` | `0` (unif AF+d) | `548602` | `-0.668266 ± 0.000118` | `0.000144` (`τ=0.58`) | `-1.01980` | `0.35153` | `0.04394` | `1.54572e-02 ± 1.39e-04` | `0.0009` | `0.2259` | `0.0849` |
| `8×8` | `(0,1)` | `4` (0.500) | `548603` | `-0.698245 ± 0.000174` | `0.000142` (`τ=0.50`) | `-1.04061` | `0.34237` | `0.04280` | `3.09065e-03 ± 9.42e-05` | `0.0683` | `0.3736` | `0.0317` |
| `16×8` | `(1,1)` | `-1` (paramag d) | `548681` | `-0.672683 ± 0.000107` | `0.000102` (`τ=0.58`) | `-1.02586` | `0.35318` | `0.04415` | `2.17679e-02 ± 8.32e-05` | `0.0008` | `0.0018` | `0.1584` |
| `16×8` | `(1,1)` | `0` (unif AF+d) | `548682` | `-0.680167 ± 0.000099` | `0.000102` (`τ=0.70`) | `-1.05014` | `0.36997` | `0.04625` | `4.05981e-03 ± 5.62e-05` | `0.0005` | `0.2235` | `0.0462` |
| `16×8` | `(1,1)` | `4` (0.500) | `548663` | `-0.696724 ± 0.000087` | `0.000105` (`τ=0.58`) | `-1.04184` | `0.34512` | `0.04314` | `2.58436e-03 ± 9.91e-05` | `0.0667` | `0.3740` | `0.0324` |
| `16×8` | `(1,1)` | `4` (0.500) | `548684` | `-0.696729 ± 0.000110` | `0.000106` (`τ=1.12`) | `-1.04152` | `0.34479` | `0.04310` | `2.54284e-03 ± 9.36e-05` | `0.0678` | `0.3746` | `0.0354` |
| `16×8` | `(1,1)` | `8` (1.000) | `548683` | `-0.679958 ± 0.000093` | `0.000104` (`τ=0.53`) | `-1.04306` | `0.36310` | `0.04539` | `1.06418e-02 ± 7.94e-05` | `0.0492` | `0.3133` | `0.0606` |
| `20×8` | `(0,1)` | `-1` (paramag d) | `548631` | `-0.670929 ± 0.000118` | `0.000102` (`τ=0.50`) | `-1.02451` | `0.35358` | `0.04420` | `2.22195e-02 ± 9.64e-05` | `0.0007` | `0.0024` | `0.1563` |
| `20×8` | `(0,1)` | `5` (0.625) | `548632` | `-0.688981 ± 0.000098` | `0.000107` (`τ=0.63`) | `-1.04201` | `0.35303` | `0.04413` | `7.28730e-03 ± 6.57e-05` | `0.0625` | `0.3498` | `0.0445` |
| `24×8` | `(0,1)` | `-1` (paramag d) | `548621` | `-0.671177 ± 0.000098` | `0.000094` (`τ=0.50`) | `-1.02437` | `0.35319` | `0.04415` | `2.25224e-02 ± 9.37e-05` | `0.0010` | `0.0029` | `0.1608` |
| `24×8` | `(0,1)` | `0` (unif AF+d) | `548622` | `-0.677878 ± 0.000115` | `0.000096` (`τ=0.74`) | `-1.04611` | `0.36823` | `0.04603` | `4.89666e-03 ± 8.80e-05` | `0.0008` | `0.2310` | `0.0423` |
| `24×8` | `(0,1)` | `3` (0.375) | `548623` | `-0.675508 ± 0.000093` | `0.000102` (`τ=0.58`) | `-1.01956` | `0.34405` | `0.04301` | `2.31291e-03 ± 6.84e-05` | `0.0354` | `0.3222` | `0.0196` |
| `24×8` | `(0,1)` | `4` (0.500) | `548624` | `-0.696535 ± 0.000094` | `0.000097` (`τ=0.53`) | `-1.04100` | `0.34446` | `0.04306` | `2.33800e-03 ± 8.23e-05` | `0.0689` | `0.3777` | `0.0308` |
| `24×8` | `(0,1)` | `4` (0.500) | `548699` | `-0.696532 ± 0.000109` | `0.000099` (`τ=0.50`) | `-1.04093` | `0.34440` | `0.04305` | `2.52067e-03 ± 2.55e-04` | `0.0671` | `0.3743` | `0.0295` |
| `24×8` | `(0,1)` | `6` (0.750) | `548625` | `-0.683894 ± 0.000113` | `0.000097` (`τ=0.50`) | `-1.04103` | `0.35714` | `0.04464` | `9.41506e-03 ± 7.77e-05` | `0.0719` | `0.3565` | `0.0551` |
| `28×8` | `(0,1)` | `7` (0.875) | `548633` | `-0.680552 ± 0.000115` | `0.000117` (`τ=0.50`) | `-1.03994` | `0.35939` | `0.04492` | `1.03685e-02 ± 9.70e-05` | `0.0598` | `0.3331` | `0.0570` |
| `32×8` | `(1,0)` | `-1` (paramag d) | `548641` | `-0.670370 ± 0.000120` | `0.000128` (`τ=0.50`) | `-1.02292` | `0.35255` | `0.04407` | `2.20495e-02 ± 1.27e-04` | `0.0015` | `0.0036` | `0.1619` |
| `32×8` | `(1,0)` | `8` (1.000) | `548642` | `-0.682892 ± 0.000122` | `0.000132` (`τ=0.50`) | `-1.04670` | `0.36381` | `0.04548` | `2.94160e-03 ± 1.27e-04` | `0.0728` | `0.3468` | `0.0306` |
| `20×12` | `(0,1)` | `-1` (paramag d) | `548687` | `-0.670863 ± 0.000173` | `0.000150` (`τ=0.50`) | `-1.02390` | `0.35304` | `0.04413` | `1.98515e-02 ± 1.40e-04` | `0.0013` | `0.0038` | `0.1630` |
| `20×12` | `(0,1)` | `5` (0.625) | `548674` | `-0.690685 ± 0.000188` | `0.000161` (`τ=0.83`) | `-1.04583` | `0.35514` | `0.04439` | `1.65716e-03 ± 6.81e-05` | `0.0702` | `0.3601` | `0.0170` |
| `24×12` | `(1,1)` | `-1` (paramag d) | `548651` | `-0.669780 ± 0.000161` | `0.000137` (`τ=0.50`) | `-1.02432` | `0.35454` | `0.04432` | `2.06110e-02 ± 1.11e-04` | `0.0011` | `0.0024` | `0.1637` |
| `24×12` | `(1,1)` | `4` (0.500) | `548652` | `-0.686282 ± 0.000132` | `0.000148` (`τ=0.50`) | `-1.02840` | `0.34212` | `0.04277` | `1.23853e-03 ± 5.21e-05` | `0.0676` | `0.3786` | `-0.0098` |

## 5. Fixed-Lattice Energy Rankings and Welch 95% Confidence Intervals

| Comparison | Lattice `bc` | $\Delta E = E_a - E_b$ (`t/site`) | 95% Welch CI | Significance |
|---|---|---:|---:|---:|
| 24x8 lam=4 vs paramag d-wave | `24x8` `(0,1)` | `-0.025358 ± 0.000136` | `[-0.025631, -0.025086]` | `186.3σ` |
| 24x8 lam=4 vs uniform AF+d | `24x8` `(0,1)` | `-0.018657 ± 0.000149` | `[-0.018961, -0.018353]` | `125.5σ` |
| 24x8 lam=4 vs lam=3 | `24x8` `(0,1)` | `-0.021027 ± 0.000133` | `[-0.021293, -0.020762]` | `158.4σ` |
| 24x8 lam=4 vs lam=6 | `24x8` `(0,1)` | `-0.012642 ± 0.000147` | `[-0.012936, -0.012348]` | `86.0σ` |
| 24x8 lam=4 seed1 vs seed2 | `24x8` `(0,1)` | `-0.000004 ± 0.000144` | `[-0.000293, +0.000285]` | `0.0σ` |
| 16x8 lam=4 vs paramag d-wave | `16x8` `(1,1)` | `-0.024041 ± 0.000138` | `[-0.024323, -0.023758]` | `173.9σ` |
| 16x8 lam=4 vs uniform AF+d | `16x8` `(1,1)` | `-0.016557 ± 0.000132` | `[-0.016821, -0.016293]` | `125.4σ` |
| 16x8 lam=4 vs lam=8 | `16x8` `(1,1)` | `-0.016766 ± 0.000128` | `[-0.017021, -0.016510]` | `131.4σ` |
| 16x8 lam=4 seed1 vs seed2 | `16x8` `(1,1)` | `+0.000005 ± 0.000140` | `[-0.000281, +0.000291]` | `0.0σ` |
| 8x8 lam=4 vs paramag d-wave | `8x8` `(0,1)` | `-0.033955 ± 0.000225` | `[-0.034414, -0.033496]` | `151.0σ` |
| 8x8 lam=4 vs uniform AF+d | `8x8` `(0,1)` | `-0.029980 ± 0.000210` | `[-0.030408, -0.029551]` | `142.9σ` |
| 20x8 lam=5 vs paramag d-wave | `20x8` `(0,1)` | `-0.018052 ± 0.000153` | `[-0.018358, -0.017746]` | `117.9σ` |
| 32x8 lam=8 vs paramag d-wave | `32x8` `(1,0)` | `-0.012522 ± 0.000171` | `[-0.012864, -0.012180]` | `73.2σ` |
| 20x12 lam=5 vs paramag d-wave | `20x12` `(0,1)` | `-0.019822 ± 0.000255` | `[-0.020332, -0.019312]` | `77.7σ` |
| 24x12 lam=4 vs paramag d-wave (both bc=1,1 open-shell for lam=4) | `24x12` `(1,1)` | `-0.016502 ± 0.000209` | `[-0.016928, -0.016076]` | `79.1σ` |

## 6. Boundary-Twist (`bc_y`) River Shell-Filling Sensitivity (`9` Ablation Runs)

A half-filled $\lambda_c = 4$ ($f = 0.5$) stripe creates 1D metallic hole rivers running along $y$ with $N_h/\text{river} = 0.5 L_y$ holes per river. Within the single-river 1D fermion shell-filling picture (`4n` -> APBC `bc_y=1` closed-shell; `4n+2` -> PBC `bc_y=0` closed-shell), the choice of `bc_y` shifts the variational energy by **several to sixteen milli-$t$ per site**:

- **On `L_y = 8` ($N_h/\text{river} = 4 = 4n$ for `λ_c=4`):** APBC along $y$ (`bc_y = 1`) is closed-shell for `λ_c = 4`. On `16×8 λ_c=4`, both `bc=(0,1)` (`-0.696743 ± 0.000131`) and `bc=(1,1)` (`-0.696724 ± 0.000087`, seed 2 `-0.696729 ± 0.000110`) agree closely, whereas PBC along $y$ (`bc=(1,0)`) incurs a **`+0.016366 t/site`** open-shell penalty (`-0.680357`, warm hole-centered start `-0.681022`). By contrast, for `λ_c = 6` on `L_y = 8` ($N_h/\text{river} = 6 = 4n+2$), the same rule makes **`bc_y = 0`** (not `bc_y = 1`) closed-shell, and `bc_y = 0` was not run for `λ_c = 6` (nor for `16×8 λ_c = 8` in this archived dataset).
- **On `L_y = 12` ($N_h/\text{river} = 6 = 4n+2$ for `λ_c=4`):** PBC along $y$ (`bc_y = 0`) is closed-shell for `λ_c = 4`. Switching `24×12 λ_c=4` from `bc_y=1` (`bc=(1,1)`: `-0.686282 ± 0.000132`) to `bc_y=0` (`bc=(0,0)`: **`-0.693073 ± 0.000138`**) lowers $E/\text{site}$ by **`-0.006791 t/site`** (same lattice and same period; note `24×12 bc=(0,0)` cannot be used as a nodeless uniform $d$-wave reference without $s$-wave or twist averaging). **We do not treat `24×12 λ_c=4 bc=(0,0)` vs `20×12 λ_c=5 bc=(0,1)` (`-0.690685 ± 0.000188`) as evidence on period ordering**, because it compares the lowest of several `λ_c=4` twists against a single `λ_c=5` twist at a different $L_x$; indeed, at the shared boundary `bc=(0,1)`, our own data give the **opposite** order (`24×12 λ_c=4`: `-0.686306 ± 0.000170` vs `20×12 λ_c=5`: `-0.690685 ± 0.000188`, still at distinct $L_x$).
- **Filled `λ_c = 8` stripes on `32×8`** show the opposite `bc_y` preference (`bc=(1,0)`: `-0.682892 ± 0.000122` vs `bc=(1,1)`: `-0.678687 ± 0.000121`, a `+0.004205 t/site` shift), underscoring that the naive single-river `4n/4n+2` rule does not determine the preferred twist for filled stripes and that twist averaging is needed for twist-independent period ordering. Consistent with this, in review (`#7316`, comment `8066143466`) a short independent check using this solver on `16×8 λ_c=8` at `bc=(1,0)` obtained `-0.6836(2) t/site`, below our `16×8 λ_c=4` value at `bc=(1,0)` (`-0.681022` warm / `-0.680357` cold), directly demonstrating that the `16×8` period order depends on `bc_y`. (Our archived 32-run dataset does not contain a completed `16×8 λ_c=8 bc=(1,0)` run.)

| Lattice | `bc` | $\lambda_c$ ($f$) | Seed | $E/\text{site} \pm \text{SE}_{\text{chain}}$ | Naive blk SE ($\tau_{\text{int}}$) | $E_{\text{kin}}/\text{site}$ | $E_{\text{pot}}/\text{site}$ | $D$ | $P_d^{\text{long}}(y) \pm \text{SE}$ | $\Delta n_x$ | $\max|m_s(x)|$ | $\Delta_d$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16×8` | `(1,0)` | `-1` (paramag d) | `548611` | `-0.671767 ± 0.000100` | `0.000101` (`τ=0.50`) | `-1.02308` | `0.35131` | `0.04391` | `2.26056e-02 ± 1.63e-04` | `0.0007` | `0.0021` | `0.1681` |
| `16×8` | `(1,0)` | `0` (unif AF+d) | `548612` | `-0.675404 ± 0.000091` | `0.000099` (`τ=0.50`) | `-1.03748` | `0.36208` | `0.04526` | `1.45013e-02 ± 8.93e-05` | `0.0007` | `0.1986` | `0.0921` |
| `16×8` | `(1,0)` | `4` (0.500) | `548613` | `-0.680357 ± 0.000104` | `0.000112` (`τ=0.50`) | `-1.02388` | `0.34353` | `0.04294` | `5.44512e-03 ± 2.00e-04` | `0.0605` | `0.3717` | `0.0377` |
| `16×8` | `(1,0)` | `4` (0.500) | `548662` | `-0.681022 ± 0.000105` | `0.000112` (`τ=0.60`) | `-1.02253` | `0.34151` | `0.04269` | `2.83176e-03 ± 5.90e-05` | `0.0663` | `0.3792` | `0.0232` |
| `16×8` | `(0,1)` | `4` (0.500) | `548664` | `-0.696743 ± 0.000131` | `0.000105` (`τ=0.59`) | `-1.04291` | `0.34617` | `0.04327` | `2.81890e-03 ± 1.50e-04` | `0.0676` | `0.3724` | `0.0346` |
| `24×12` | `(0,1)` | `4` (0.500) | `548672` | `-0.686306 ± 0.000170` | `0.000154` (`τ=0.69`) | `-1.02911` | `0.34281` | `0.04285` | `1.33292e-03 ± 1.38e-04` | `0.0683` | `0.3828` | `0.0168` |
| `24×12` | `(1,1)` | `4` (0.500) | `548671` | `-0.686667 ± 0.000134` | `0.000152` (`τ=0.50`) | `-1.02810` | `0.34143` | `0.04268` | `9.34413e-04 ± 5.55e-05` | `0.0687` | `0.3838` | `0.0063` |
| `24×12` | `(0,0)` | `4` (0.500) | `548686` | `-0.693073 ± 0.000138` | `0.000153` (`τ=0.50`) | `-1.03708` | `0.34401` | `0.04300` | `1.38837e-03 ± 5.21e-05` | `0.0675` | `0.3780` | `0.0184` |
| `32×8` | `(1,1)` | `8` (1.000) | `548688` | `-0.678687 ± 0.000121` | `0.000128` (`τ=0.60`) | `-1.04049` | `0.36181` | `0.04523` | `8.26594e-03 ± 8.39e-05` | `0.0611` | `0.3321` | `0.0466` |

| Ablation comparison | Lattice `λ` | BCs | $\Delta E = E_a - E_b$ (`t/site`) | 95% Welch CI | Significance |
|---|---|---|---:|---:|---:|
| 16x8 lam=4: bc=(1,1) vs bc=(0,1) [both bc_y=1] | `16x8` `λ=4` | `(1,1)` vs `(0,1)` | `+0.000019 ± 0.000157` | `[-0.000302, +0.000340]` | `0.1σ` |
| 16x8 lam=4: bc=(1,0) [bc_y=0] vs bc=(1,1) [bc_y=1] | `16x8` `λ=4` | `(1,0)` vs `(1,1)` | `+0.016366 ± 0.000136` | `[+0.016095, +0.016638]` | `120.6σ` |
| 16x8 lam=4: bc=(1,0) warm [bc_y=0] vs bc=(1,1) [bc_y=1] | `16x8` `λ=4` | `(1,0)` vs `(1,1)` | `+0.015702 ± 0.000136` | `[+0.015423, +0.015980]` | `115.2σ` |
| 24x12 lam=4: bc=(0,0) [bc_y=0] vs bc=(1,1) [bc_y=1] | `24x12` `λ=4` | `(0,0)` vs `(1,1)` | `-0.006791 ± 0.000191` | `[-0.007172, -0.006409]` | `35.6σ` |
| 24x12 lam=4: bc=(0,1) vs bc=(1,1) [both bc_y=1] | `24x12` `λ=4` | `(0,1)` vs `(1,1)` | `-0.000024 ± 0.000215` | `[-0.000463, +0.000415]` | `0.1σ` |
| 32x8 lam=8: bc=(1,1) [bc_y=1] vs bc=(1,0) [bc_y=0] | `32x8` `λ=8` | `(1,1)` vs `(1,0)` | `+0.004205 ± 0.000172` | `[+0.003862, +0.004549]` | `24.5σ` |

## 7. Key Findings (Restricted to Tested `(lattice, bc)` Pairs) and Per-Distance Singlet $P_d(r)$

- **Period ranking strictly at the two `(lattice, bc)` pairs where competing stripe periods were actually run (both at `bc_y = 1`):**
  - `16×8, bc=(1,1)`: `λ_c=4` (`-0.696724 ± 0.000087`; seed 2 `-0.696729 ± 0.000110`) lies below `λ_c=0` (`-0.680167 ± 0.000099`), `λ_c=8` (`-0.679958 ± 0.000093`), and paramagnetic $d$-wave (`-0.672683 ± 0.000107`).
  - `24×8, bc=(0,1)`: `λ_c=4` (`-0.696535 ± 0.000094`; seed 2 `-0.696532 ± 0.000109`) lies below `λ_c=6` (`-0.683894 ± 0.000113`), `λ_c=0` (`-0.677878 ± 0.000115`), `λ_c=3` (`-0.675508 ± 0.000093`), and paramagnetic $d$-wave (`-0.671177 ± 0.000098`).
  - **No broader period-ranking claim is made:** both rankings use `bc_y = 1` (closed-shell for `λ_c=4` on `L_y=8`, but **not** for `λ_c=6` under the `4n/4n+2` rule), competing periods were not run at `bc_y = 0` in this dataset, `32×8 λ_c=8` prefers `bc_y = 0` (`-0.682892` vs `-0.678687`), and the reviewer's short check on `16×8 λ_c=8 bc=(1,0)` (`-0.6836(2)`) falls below our `16×8 λ_c=4 bc=(1,0)` values (`-0.681022` warm / `-0.680357` cold), so the order depends on the twist. On `8×8`, `20×8`, `28×8`, `32×8`, `20×12`, and `24×12`, only a single stripe period was simulated at each `(Lx, Ly, bc)`, so those sizes compare that stripe solely against uniform reference state(s) and not against other stripe periods. In particular, `24×12 λ_c=4` (`bc=(0,0)`: `-0.693073`) vs `20×12 λ_c=5` (`bc=(0,1)`: `-0.690685`) is **not** evidence on period ordering (different `L_x` and `bc`; at shared `bc=(0,1)`, `24×12 λ_c=4` is `-0.686306`, above `20×12 λ_c=5`).
- **Strong suppression of singlet $d$-wave pairing by stripes (at tested `(lattice, bc)`):** On `24×8, bc=(0,1)`, `λ_c=4` suppresses $P_d^{\text{long}}(y)$ to `0.00234 ± 0.00008` — a **`9.6×` drop** relative to the uniform paramagnetic $d$-wave reference (`0.02252 ± 0.00009`).

### Per-Distance Singlet Pair Correlations $P_d(r) \pm \text{SE}_{\text{chain}}$ (Primary Runs)

| Lattice `bc` `λ` | $P_d^{\parallel}(r_y)$ ($r_y = 3..L_y/2$) | $P_d^{\perp}(r_x)$ ($r_x = 3..\min(8, L_x/2)$) |
|---|---|---|
| `8×8` `(0,1)` `λ=-1` | r=3: 2.69460e-02±1.07e-04, r=4: 2.47190e-02±1.43e-04 | r=3: 2.6327e-02±1.7e-04, r=4: 2.4373e-02±1.4e-04 |
| `8×8` `(0,1)` `λ=0` | r=3: 1.66748e-02±1.68e-04, r=4: 1.42396e-02±1.42e-04 | r=3: 1.5253e-02±1.3e-04, r=4: 1.4045e-02±1.2e-04 |
| `8×8` `(0,1)` `λ=4` | r=3: 4.94995e-03±1.21e-04, r=4: 1.23134e-03±8.85e-05 | r=3: 2.1671e-03±1.6e-04, r=4: 2.0614e-03±1.3e-04 |
| `16×8` `(1,1)` `λ=-1` | r=3: 2.29219e-02±9.24e-05, r=4: 2.06140e-02±9.08e-05 | r=3: 2.2855e-02±1.1e-04, r=4: 2.0151e-02±8.8e-05, r=5: 1.8938e-02±8.9e-05, r=6: 1.8250e-02±1.0e-04, r=7: 1.8030e-02±1.2e-04, r=8: 1.7822e-02±1.2e-04 |
| `16×8` `(1,1)` `λ=0` | r=3: 5.24357e-03±7.00e-05, r=4: 2.87605e-03±7.91e-05 | r=3: 5.1470e-03±7.7e-05, r=4: 3.2100e-03±8.5e-05, r=5: 3.2512e-03±9.4e-05, r=6: 2.9169e-03±1.2e-04, r=7: 2.9582e-03±6.3e-05, r=8: 2.7740e-03±8.7e-05 |
| `16×8` `(1,1)` `λ=4` | r=3: 4.23223e-03±8.46e-05, r=4: 9.36480e-04±1.49e-04 | r=3: 2.2224e-03±1.0e-04, r=4: 1.5195e-03±1.1e-04, r=5: 1.1911e-03±7.8e-05, r=6: 1.0075e-03±6.7e-05, r=7: 1.1595e-03±5.4e-05, r=8: 1.0512e-03±5.2e-05 |
| `16×8` `(1,1)` `λ=8` | r=3: 1.14891e-02±8.94e-05, r=4: 9.79449e-03±8.75e-05 | r=3: 1.0396e-02±8.3e-05, r=4: 8.9404e-03±9.4e-05, r=5: 8.6017e-03±7.8e-05, r=6: 8.8190e-03±6.4e-05, r=7: 8.9806e-03±8.0e-05, r=8: 9.2292e-03±7.6e-05 |
| `20×8` `(0,1)` `λ=-1` | r=3: 2.34446e-02±9.78e-05, r=4: 2.09944e-02±1.11e-04 | r=3: 2.3282e-02±1.1e-04, r=4: 2.0461e-02±9.8e-05, r=5: 1.9467e-02±1.0e-04, r=6: 1.8639e-02±1.0e-04, r=7: 1.7941e-02±8.5e-05, r=8: 1.7507e-02±9.7e-05 |
| `20×8` `(0,1)` `λ=5` | r=3: 8.39285e-03±7.48e-05, r=4: 6.18176e-03±7.89e-05 | r=3: 6.4060e-03±1.1e-04, r=4: 6.0944e-03±1.1e-04, r=5: 6.1929e-03±8.5e-05, r=6: 5.6851e-03±7.3e-05, r=7: 5.2867e-03±9.6e-05, r=8: 5.0931e-03±7.5e-05 |
| `24×8` `(0,1)` `λ=-1` | r=3: 2.36940e-02±1.05e-04, r=4: 2.13509e-02±9.97e-05 | r=3: 2.3353e-02±9.4e-05, r=4: 2.0633e-02±1.0e-04, r=5: 1.9306e-02±1.0e-04, r=6: 1.8344e-02±1.0e-04, r=7: 1.7783e-02±1.1e-04, r=8: 1.7150e-02±9.4e-05 |
| `24×8` `(0,1)` `λ=0` | r=3: 6.10243e-03±9.37e-05, r=4: 3.69089e-03±1.04e-04 | r=3: 5.1680e-03±9.5e-05, r=4: 3.5455e-03±5.9e-05, r=5: 3.8113e-03±6.6e-05, r=6: 3.5325e-03±7.9e-05, r=7: 3.4859e-03±7.0e-05, r=8: 3.5341e-03±1.0e-04 |
| `24×8` `(0,1)` `λ=3` | r=3: 3.79668e-03±6.78e-05, r=4: 8.29148e-04±8.71e-05 | r=3: 1.7919e-03±7.8e-05, r=4: 1.1432e-03±8.2e-05, r=5: 1.0761e-03±8.9e-05, r=6: 9.3938e-04±8.5e-05, r=7: 1.0472e-03±7.1e-05, r=8: 1.0767e-03±1.3e-04 |
| `24×8` `(0,1)` `λ=4` | r=3: 3.96835e-03±8.61e-05, r=4: 7.07654e-04±1.02e-04 | r=3: 1.7617e-03±8.6e-05, r=4: 1.2090e-03±6.8e-05, r=5: 1.0578e-03±1.0e-04, r=6: 1.0762e-03±1.1e-04, r=7: 8.4659e-04±7.4e-05, r=8: 7.2284e-04±7.0e-05 |
| `24×8` `(0,1)` `λ=6` | r=3: 9.94329e-03±8.78e-05, r=4: 8.88682e-03±8.27e-05 | r=3: 8.2415e-03±8.7e-05, r=4: 7.7132e-03±7.7e-05, r=5: 8.1235e-03±6.7e-05, r=6: 8.2497e-03±7.4e-05, r=7: 7.7988e-03±8.5e-05, r=8: 7.3457e-03±1.5e-04 |
| `28×8` `(0,1)` `λ=7` | r=3: 1.10015e-02±1.16e-04, r=4: 9.73557e-03±1.10e-04 | r=3: 9.4726e-03±1.2e-04, r=4: 8.4316e-03±9.3e-05, r=5: 8.5196e-03±8.0e-05, r=6: 8.6818e-03±8.9e-05, r=7: 8.5827e-03±8.8e-05, r=8: 8.2989e-03±9.1e-05 |
| `32×8` `(1,0)` `λ=-1` | r=3: 2.31471e-02±1.34e-04, r=4: 2.09518e-02±1.49e-04 | r=3: 2.3294e-02±1.1e-04, r=4: 2.0402e-02±1.4e-04, r=5: 1.9132e-02±1.7e-04, r=6: 1.8091e-02±1.5e-04, r=7: 1.7387e-02±1.2e-04, r=8: 1.7092e-02±1.4e-04 |
| `32×8` `(1,0)` `λ=8` | r=3: 3.60544e-03±2.07e-04, r=4: 2.27776e-03±1.32e-04 | r=3: 2.6243e-03±8.9e-05, r=4: 1.3691e-03±9.1e-05, r=5: 1.4376e-03±1.2e-04, r=6: 1.2226e-03±8.4e-05, r=7: 1.2076e-03±7.9e-05, r=8: 1.1964e-03±1.4e-04 |
| `20×12` `(0,1)` `λ=-1` | r=3: 2.27574e-02±1.83e-04, r=4: 1.98590e-02±2.01e-04, r=5: 1.86027e-02±2.09e-04, r=6: 1.81868e-02±1.79e-04 | r=3: 2.2994e-02±1.4e-04, r=4: 1.9894e-02±1.2e-04, r=5: 1.8914e-02±1.5e-04, r=6: 1.8503e-02±1.9e-04, r=7: 1.8205e-02±1.9e-04, r=8: 1.7714e-02±1.4e-04 |
| `20×12` `(0,1)` `λ=5` | r=3: 3.60948e-03±7.42e-05, r=4: 1.43415e-03±8.97e-05, r=5: 9.98591e-04±1.67e-04, r=6: 5.86402e-04±7.00e-05 | r=3: 1.2843e-03±1.0e-04, r=4: 9.8069e-04±8.7e-05, r=5: 8.9720e-04±1.0e-04, r=6: 7.9863e-04±7.3e-05, r=7: 5.7085e-04±1.0e-04, r=8: 5.5587e-04±1.1e-04 |
| `24×12` `(1,1)` `λ=-1` | r=3: 2.34371e-02±1.63e-04, r=4: 2.05475e-02±1.52e-04, r=5: 1.95122e-02±1.95e-04, r=6: 1.89471e-02±1.52e-04 | r=3: 2.3308e-02±1.4e-04, r=4: 2.0224e-02±1.2e-04, r=5: 1.9270e-02±1.6e-04, r=6: 1.8547e-02±1.5e-04, r=7: 1.7905e-02±1.4e-04, r=8: 1.7759e-02±1.9e-04 |
| `24×12` `(1,1)` `λ=4` | r=3: 2.68730e-03±8.33e-05, r=4: 7.68590e-04±7.84e-05, r=5: 7.76201e-04±1.44e-04, r=6: 7.22045e-04±6.21e-05 | r=3: 1.5794e-03±7.0e-05, r=4: 1.2012e-03±9.1e-05, r=5: 8.9994e-04±7.7e-05, r=6: 4.9416e-04±1.4e-04, r=7: 7.6181e-04±1.9e-04, r=8: 8.4171e-04±6.9e-05 |

## 8. Literature Context and Honest Variational-Gap Assessment

All references below were opened and verified directly from primary arXiv pages/HTML:

- **Zheng et al., *Science* 358, 1155 (2017), [`arXiv:1701.00054`](https://arxiv.org/abs/1701.00054):** At $U/t=8, t'=0, \delta=1/8$, multi-method ground-state energies (DMRG/AFQMC/DMET/iPEPS) lie in $-0.767 \pm 0.004\,t$/site, favoring filled $\lambda_c=8$ stripes.
- **Ido, Ohgoe, Imada, *PRB* 97, 045138 (2018), [`arXiv:1712.05490`](https://arxiv.org/abs/1712.05490):** VMC with 1st Lanczos step lowers bare VMC energies by $\sim 0.015\text{-}0.024\,t$/site (Table I, $t'=0$ benchmarks).
- **Tocchio, Montorsi, Becca, *SciPost Phys.* 7, 021 (2019), [`arXiv:1905.02658`](https://arxiv.org/abs/1905.02658):** At $U/t=8, t'=0, \delta=1/8$ (with backflow), $E_{\text{stripe}}(\lambda=8) = -0.7483(1)\,t$ vs $E_{\text{uniform}} = -0.7436(1)\,t$ ($\Delta E = -0.0047(1)\,t$).
- **Qin et al., *PRX* 10, 031016 (2020), [`arXiv:1910.08931`](https://arxiv.org/abs/1910.08931):** Static stripes and absence of long-range superconductivity in the pure ($t'=0$) 2D Hubbard model at strong coupling.
- **Marino, Becca, Tocchio, *SciPost Phys.* 12, 180 (2022), [`arXiv:2111.04623`](https://arxiv.org/abs/2111.04623):** With backflow + bond-centered stripes + modulated pairing, Table 1 reproduces $U/t=8, t'=0$ ($L_x \times 6$, $-0.7486$ to $-0.7482\,t$ vs uniform $-0.7439$ to $-0.7435\,t$); at $U/t=8, t'/t=-0.2, \delta=1/8$, negative $t'$ shortens the optimal period from $\lambda=8$ to $\lambda=6$ and strongly suppresses pair correlations relative to the uniform state.
- **Xu et al., *Science* 384, eadh7691 (2024), [`arXiv:2303.08376`](https://arxiv.org/abs/2303.08376):** Combining CP-AFQMC and DMRG at $U/t=8, t'/t=-0.2$, finds partially filled stripes ($f \approx 0.6\text{-}0.8$) coexisting with superconductivity on hole-doped cylinders ($L_y = 4\text{-}12$).
- **Gu et al. (2025), [`arXiv:2507.02644`](https://arxiv.org/abs/2507.02644):** Transformer-based NQS with the MARCH optimizer establishes half-filled $\lambda = 4$ horizontal stripes under PBC at $U/t=8, t'/t=-0.2, \delta=1/8$ (e.g., on `16×12` and `32×8` lattices), confirming that negative $t'$ switches the ground state from filled $\lambda = 8$ to half-filled $\lambda = 4$ stripes.
- **Roth, Chen, Sengupta, Georges (2025), [`arXiv:2511.07566`](https://arxiv.org/abs/2511.07566):** Pfaffian NQS study finding filled non-superconducting stripes at $t'=0$ and superconductivity coexisting with partially filled stripes for negative $t'$.
- **Chen, Chi, Gray, Du, Chan (2026), [`arXiv:2610.30321`](https://arxiv.org/abs/2610.30321):** At $U/t=8, t'/t=-0.2, \delta=1/8$ on periodic $24 \times 24$ (Sec. IX / Fig. S28 table), reports NN-GPEPS $E/N = -0.746578(9)\,t$ for the lower-energy $L=8n$ ($\lambda_c=4, \lambda_s=8, q/\pi=1/4$) branch with $10^3 \Delta_{\text{SC}}^2 = 0.233(17)$, vs $-0.745005(11)\,t$ for $L=6n$ ($\lambda_c=6, q/\pi=1/6$) with $10^3 \Delta_{\text{SC}}^2 = 0.750(23)$; Pfaffian backflow reaches $-0.745849(9)\,t$ and BCS backflow reaches $-0.743970(10)\,t$.
- **Shang & Yang (2026), [`arXiv:2611.16430`](https://arxiv.org/abs/2611.16430):** Multi-reference nVAFQMC at $U/t=8, t'/t=-0.2, \delta=1/8$ compares candidate charge periods $\lambda_c \in \{2, 4, 6, 8, \infty\}$ (uniform) on a periodic `16×4` torus (and reaches lattices up to `32×32`), finding that half-filled $\lambda_c = 4$ ($f = 1/2$) is the variational minimum — $(41.0 \pm 1.1)\,\mathrm{m}t$/site below $\lambda_c = 8$ and well below $\lambda_c = 2, 6$, and the uniform state — with strong local pairing on the walls and unresolved coherence across stripes.

**Honest positioning and variational-gap comparison:** The preference for half-filled $\lambda_c = 4$ stripes at $U/t=8, t'/t=-0.2, \delta=1/8$ was **already established by more accurate methods**, including Gu et al. (`arXiv:2507.02644`), Chen et al. (`arXiv:2610.30321`), and Shang & Yang (`arXiv:2611.16430`, which directly compares $\lambda_c = 2, 4, 6, 8$ and uniform states). Our bare Gutzwiller–Jastrow projected site-centered BdG energy at `24×8, λ_c=4` (`-0.6965 t/site`) lies **`~0.050 t/site` above** the $24\times 24$ NN-GPEPS benchmark (`-0.746578(9) t`) and **`~0.047 t/site` above** BCS backflow (`-0.743970(10) t`) of Chen et al. (`arXiv:2610.30321`), reflecting the absence of backflow, neural/tensor-network correlators, Lanczos projection, bond-centered walls, and modulated $d$-wave pairing. This submission is therefore a **lower-accuracy variational cross-check** whose new content is the bug-fixed, verified 32-run dataset and the explicit boundary-twist (`bc_y`) comparison.

## 9. Scope Limits

1. Bare Gutzwiller–Jastrow projected site-centered BdG with uniform $\Delta_d$ (no backflow, no bond-centered stripes, no modulated/PDW pairing, no multi-reference superposition, no Lanczos step); `~0.050 t/site` above NN-GPEPS.
2. Finite lattice widths ($L_y = 8, 12$) and discrete BCs (no full twist averaging); inter-period rankings in our dataset exist only at `16×8 bc=(1,1)` and `24×8 bc=(0,1)` (both `bc_y=1`), and twist dependence is present. Twist-independent ordering, thermodynamic-limit ($L_x, L_y \to \infty$) stripe selection, and long-range superconducting order are **not** resolved.
3. Because `20×8`, `28×8`, `32×8`, and `20×12` differ in `Lx` from `24×8`/`24×12`, only same-`(Lx, Ly, bc)` comparisons are free of finite-size and boundary-twist shifts.
