# Thunder collision / differential-trail search (MiniZinc CP)

A parameterised constraint model that searches for **differential collision trails**
on the Thunder sponge-with-feed-forward hash (see `../source/hash-33-spec.pdf`),
and for plain differential trails on the `Thunder-p` permutation.

Parameterised by **number of message blocks** and **number of rounds**, as well as
the hash instance, the IV model, the objective, and search restrictions.

## Files
| file | role |
|------|------|
| `gen_thunder_data.py` | emits instance data (`.dzn`): the linear layer `L = π∘θ∘ρ` wiring (`RHOsrc`, `PIsrc`), the ψ DDT with per-transition weights, and `(nc,nd)`. Self-validates `L` against a direct ρ/θ/π reference and checks `L` is invertible. |
| `thunder_collision.mzn` | the CP model (see below). |
| `data_inst{512,768,1024}.dzn` | generated instance data. |
| `run_search.sh` | run one search; configured by env vars. |
| `run_batch.sh` | sequential sweep of searches; designed to run detached. |
| `results/` | per-job logs (git-ignored). |

Regenerate data: `python3 -I gen_thunder_data.py --inst 512 --out data_inst512.dzn`

## The model

Collisions are found as a differential characteristic through the `NB` permutation
calls. `ι` (round constants) is dropped — it does not affect differences — so one
round in the difference domain is `ψ ∘ L`, with `L = π∘θ∘ρ` expressed explicitly via
the column-parity planes `P,Q` and corrections `E,F` (needed for the θ-kernel option
and for propagation). `ψ` is constrained per 5-bit column by a `table` over the DDT,
carrying the scaled differential weight `−log2(DP)`.

**Sponge-forward coupling** (this is what makes it a *collision* model):
- block-1 capacity input difference = 0 in the real (`fixed`) IV setting;
- between calls the capacity is fed forward, `Δcap_in[b] = Δcap_out[b-1] ⊕ Δcap_in[b-1]`;
- the rate difference injected at each block is free (attacker-chosen message diff);
- **collision**: the `nd` digest lanes of the final-state capacity difference are 0,
  i.e. `(Δout[NB] ⊕ Δin[NB])|digest = 0`.

Objective: minimise the number of active S-boxes, or the exact scaled trail weight.

### Parameters (env vars for `run_search.sh`, or `-D` for MiniZinc)
`INST` 512|768|1024 · `NB` blocks · `R` rounds · `MODE` fixed|ctrl ·
`OBJ` active|weight · `OPT` true|false · `KERNEL` k (force θ-kernel in rounds 1..k) ·
`ZSYM` z-symmetry break · `FORCE_FIRST` · `MAXACT`/`MAXW` bounds ·
`SOLVER` cp-sat|chuffed|… · `PAR` threads · `TLIMIT` seconds · `TAG`.

### Examples
```bash
# single-block collision, Thunder-512, 2 rounds, minimise active S-boxes
TAG=col1 NB=1 R=2 MODE=fixed OBJ=active TLIMIT=1800 bash run_search.sh

# two-block collision, 2 rounds
TAG=col2 NB=2 R=2 MODE=fixed OBJ=active FORCE_FIRST=true bash run_search.sh

# direct MiniZinc (controllable-IV 2-round trail, exact weight)
minizinc --solver cp-sat -p 8 thunder_collision.mzn data_inst512.dzn \
  -D "NB=1;R=2;FIXED_IV=false;OBJMODE=1;OPT=true;KERNEL=0;FORCE_FIRST=false;ZSYM=true;MAXACT=640;MAXW=2560000;"
```

## Correctness — verified
- `L = π∘θ∘ρ` reproduces a direct ρ/θ/π reference on random states; `L` is invertible
  (rank 1600). The layered `P/Q/E/F/AT/U` formulas also reproduce the reference.
- The ψ DDT matches an independent S-box computation (differential uniformity 14,
  transitions in {2,4,6,8,14}).
- The spec's optimal 2-round trail (Table 21) satisfies the model: the round-to-round
  linear coupling `L(V1)=U2` holds, both ψ transitions are DDT-valid, and the required
  input `v0 = L⁻¹(U1)` exists.

## Status / known limitation — read this
The model is **correct**, and it solves **feasibility** and **1-round** cases. But
**minimum-weight optimisation converges slowly** with off-the-shelf CP/SAT backends
(cp-sat, Chuffed): minimal-S-box trails correspond to *dense* permutation inputs
(the Table-21 optimum needs a 786-bit input spanning all 25 lanes), which these
solvers explore poorly. Multi-round optima do not close in minutes here. This is the
same hardness the Thunder authors engineered around; closing it needs more than a
direct encoding.

### To make it practical (next steps)
1. **Eliminate the dense input variable.** Model the trail only at the ψ boundaries
   `U[i],V[i]` with `U[i+1]=L(V[i])`; derive the sponge input as `v0=L⁻¹(U[1])` and
   push the capacity/digest constraints through `L⁻¹` (precompute `L⁻¹` rows in the
   generator). Branch on `U[1]`/activity, not on the dense input.
2. **SAT/CNF encoding** with CryptoMiniSat: native XOR clauses for `L`, DDT clauses
   for ψ, sequential-counter cardinality for the weight bound; then binary-search the
   bound. Usually far stronger than CP minimisation for this problem.
3. **Chuffed with the authors' search** (activity-pattern branching + the kernel
   restriction used in spec §4.3.2), and report best-effort incumbents.
4. Add the **structural lower bound** (`active ≥ 12·⌊R/2⌋` from branch number 12) to
   speed optimality proofs once an incumbent reaches it.

## Running detached (survives logout)
```bash
cd attacks
setsid nohup bash run_batch.sh > results/batch_master.log 2>&1 < /dev/null &
# watch progress:
tail -f results/batch_master.log
```
