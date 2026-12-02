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
