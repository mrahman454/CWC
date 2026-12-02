# Verified results

## 1-round single-block collision, Thunder-512 (fixed IV)

A differential collision characteristic for **1 round**, single message block, real
(fixed) IV.  Independently verified (`L(Din)=U`, input capacity = 0, output digest
lanes = 0, all S-box transitions DDT-valid).

- active S-boxes: **6**, differential weight **20** (probability 2⁻²⁰)
- message (rate) difference: 12 active bits in rate lane 11
- input capacity difference: 0 (valid single-block message pair)

Trail (round 1 ψ columns, din→dout per 5-bit column):

| column (x,z) | din | dout | weight |
|---|---|---|---|
| (2,34) | 17 | 4  | 3 |
| (2,51) | 17 | 12 | 3 |
| (3,34) | 12 | 16 | 4 |
| (3,55) | 12 | 16 | 4 |
| (4,51) | 3  | 24 | 3 |
| (4,55) | 3  | 12 | 3 |

Since 2⁻²⁰ ≪ 2²⁵⁶ (collision bound) and the rate gives 1024 bits of freedom, a
conforming message pair exists — a valid 1-round collision (1 round only; no
security implication for the 12-round hash).

## Status of higher rounds

- **R≥2 single-block (fixed IV):** no low-weight collision found by direct bitwise
  search (CP cp-sat/Chuffed, or SAT/CryptoMiniSat), consistent with the designers'
  §4.4.3 argument that insufficient degrees of freedom remain for a fixed-IV
  collision.  Not proven infeasible.
- **R=2 permutation trail (controllable IV, no collision constraint):** the
  psi-boundary model (`thunder_col_v2.mzn`) reaches **22 active** — the spec's
  out-of-kernel 2-round optimum (Table 9).  The in-kernel optimum (12) needs the
  kernel restriction.

The efficient path to higher rounds is a **two-stage truncated→bitwise** search
(minimise active S-boxes at the column/activity level first, then instantiate the
bitwise differences on the found pattern); this is not yet implemented for
Thunder's twin-column-parity θ.

## Two-stage kernel search (attempted)

`thunder_stage1.mzn` is the kernel-restricted activity-only stage-1 (relax ψ to
activity, force θ-kernel P=Q=0).  It does **not** converge to the sparse optimum:
R=2 min-active streams down only to ~109 (KERNEL=1) / ~112 (KERNEL=2) and
at-most-12 is UNKNOWN in the time tried.  The same convergence wall appears across
every approach attempted (bitwise v1, L⁻¹-boundary v2, SAT/CryptoMiniSat,
truncated-S-box, and this kernel two-stage): **finding the sparse in-kernel optimum
(12 active for R=2) is the hard part, and off-the-shelf CP/SAT solvers with these
encodings do not reach it.**  v2 reaches the out-of-kernel 22, not the global 12.

This matches the known difficulty of Keccak-style trail search, where the sparse
in-kernel (column-parity-kernel) trails are enumerated by *dedicated* combinatorial
algorithms, not generic MILP/SAT optimisation.  Reproducing the designers' R≥2
counts (12/106/401/…) needs that specialised kernel enumeration or their own tuned
tooling — not achieved here.

## RESOLVED: kernel-core trail search works

The earlier convergence wall was two mistakes, now fixed:
1. The in-kernel trail has the **second** θ in the kernel, not the first
   (verified: `θ(ρ(b1)) == ρ(b1)`, P=Q=0 exactly) — I had been forcing the wrong round.
2. The **dense input must not be modeled**.  A 2-round trail's weight is
   `min_rev(b1) + min_dir(a2)` with `a2 = π(ρ(b1))` when the second θ is in the
   kernel, so the search is only over the sparse round-1 output `b1` in the
   θ-kernel subspace (dim 975), with per-column weight lookups.

`thunder_2round.mzn` / `thunder_kernel.mzn` (+ `gen_kernel_data.py`) implement this.

**Validated result (reproduces the spec exactly):**

| rounds | this model | spec (Table 9, in-kernel) |
|---|---|---|
| R=2 | **weight 14.316, 12 active S-boxes** | 2⁻¹⁴·³¹, 12 |

`thunder_kernel.mzn` generalises to R rounds (chain sparse in-kernel ψ-outputs
`b₁…b_{R−1}`, exact DDT on the middle rounds, `min_rev`/`min_dir` on the ends).
R≥3 are larger optima (spec: 106 at R=3) and run as longer background searches.
