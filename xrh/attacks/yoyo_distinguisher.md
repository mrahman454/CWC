# A yoyo distinguisher on round-reduced XRH-p

**Result.** The first two rounds of `XRH-p` form a 2-round **mega S-box** on each
16-column *super-super-unit* (320 bits), so 5-round `XRH-p` is an `S ∘ L ∘ S`
structure on 4 parallel 320-bit S-boxes. This yields a **deterministic yoyo
distinguisher** that costs **4 adaptive chosen-plaintext/ciphertext queries** and
extends to **6 rounds** by stripping the public trailing linear layer.

This is a reduced-round, permutation-level structural distinguisher (6 of 18
rounds; `XRH-1` is 9+9). It is **not a break** — a ~5-round yoyo is expected for
any AES-like wide-trail design (cf. the 5-round AES yoyo of Rønjom–Bardeh–Helleseth,
ASIACRYPT 2017) — but it pins the structural margin.

## 1. The 2-round mega S-box

Each `XRH-p` round is `RC ∘ M′ ∘ S′` with `S′` the Super S-box (per column,
intra-column) and `M′ = SR⁻¹ ∘ MDS ∘ SR` the Super Mixcolumn. The shift-row scope
grows with the round index `r mod 3`:

| SR | scope | crosses 16-col super-super-unit? |
|----|-------|---------------------------------|
| `SR_X` (r≡0) | 4-col super-unit  | no |
| `SR_Y` (r≡1) | 16-col super-super-unit | no (mixes the 4 super-units inside) |
| `SR_Z` (r≡2) | all 64 columns    | **yes** |

Since `S′` and `MDS` are intra-column and `SR_X, SR_Y` stay inside the 16-column
block, **rounds 0–1 (`SR_X, SR_Y`) keep each super-super-unit independent**. So
rounds 0–1 are **4 parallel 320-bit permutations** — the 2-round mega S-box.
Verified two ways (`xrh_ref.py` / `verify` below): dependency propagation
(max blocks touched = 1) and an empirical bit-flip-confinement test.

## 2. 5-round `XRH-p` = S ∘ L ∘ S

Round 2's `S′` is intra-column, so it can be **absorbed into the first mega
S-box** without breaking independence. Round 2's `M′_Z` (`SR_Z`) is the only
block-crossing operation, and its 4×4 MDS (branch number 5) mixes all four
super-super-units. Rounds 3–4 (`SR_X, SR_Y`) are a second mega S-box. Hence

```
E5  =   S2  ∘   L   ∘   S1
     (rd3,4) (rd2 M'_Z) (rd0,1 + rd2 S')
```

with `S1, S2` = 4 parallel 320-bit bijections and `L` an MDS mix of the 4 words.
The period-3 schedule `X,Y,Z,X,Y,…` places the block-crossing `SR_Z` exactly in
the middle, so the same window recurs around every `Z` round (2, 5, 8, …).

## 3. The yoyo distinguisher

For `E = S2 ∘ L ∘ S1` with per-word bijections `S1,S2` and linear `L`, swapping
ciphertext words and decrypting preserves the **word-level zero-difference pattern
of the plaintext pair**, deterministically:

> swap words `Q` between `c0,c1` ⇒ the difference after `L` is unchanged ⇒
> (by linearity) the difference after `S1` is unchanged ⇒ `S1⁻¹` is per-word, so
> `ν(p0'⊕p1') = ν(S1(p0)⊕S1(p1)) = ν(p0⊕p1)`.

Distinguisher: pick `p0`, and `p1` differing only in one super-super-unit
(`ν = (active, 0, 0, 0)`); encrypt, swap a proper non-empty subset of ciphertext
words, decrypt; check the new plaintext pair is still zero in the other three
words. Deterministic for `XRH`, probability `~2⁻⁹⁶⁰` for a random permutation.

**6 rounds:** the last round ends in the linear `M′_Z`; strip it (it is public)
and the remainder is again `S ∘ L ∘ S`.

### Measured (`yoyo.py`, 200 random structures each)

| rounds | structure | preserved |
|---|---|---|
| 5 | direct `S∘L∘S` | **200/200** |
| 6 | strip trailing `M′` | **200/200** |
| 7 | 3 S-layers | 0/200 |
| 8 | — | 0/200 |

Cost per structure: 2 encryptions + 2 decryptions = **4 queries**, deterministic;
advantage ≈ 1. Round constants are irrelevant (affine, cancel), so the test uses
`RC = 0`.

## 4. Scope and open directions
- Permutation-level, **6 of 18 rounds**; does not threaten `XRH-1`.
- Translating to the SPONGE-EDM hash needs more (the permutation is public there).
- The simple 2-generation yoyo stops at 6 rounds (7 has 3 S-layers). A
  **multi-generation / impossible-difference yoyo** (as pushed AES to 6 rounds in
  the keyed setting) may add rounds — not attempted here.

## Files
- `xrh_ref.py` — XRH-p reference permutation (forward + inverse), S-box, GF(2⁵) MDS.
- `yoyo.py` — the distinguisher and the round-count sweep.
- `verify.py` — mega S-box structural + empirical checks (self-tests).
