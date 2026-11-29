**English** | [Русский](REPORT.ru.md)

# Does the Kuznyechik S-box hide an exploitable backdoor? An independent reproduction

Kuznyechik (GOST R 34.12-2015, RFC 7801) uses an 8-bit S-box π, which it shares with
the Streebog hash. The designers say π was chosen at random under quality
criteria. Biryukov–Perrin–Udovenko (2016) and Perrin (2019) showed that π is
instead a highly structured object, a *TKlog*. Stanica–Dutta–Mandal
(arXiv:2507.02181v4) linked that structure to anomalous *extended differentials*
and gave a two-round key-recovery attack.

This report re-checks those claims from scratch and asks one question: **does
the hidden structure give an attacker an advantage that an ordinary S-box
would not?** We did not assume a backdoor exists. Every claim below comes with
code, seeds and raw output in this repository.

## Summary

| Question | Answer |
|---|---|
| Does π have the TKlog structure? | **Yes**, reproduced byte for byte (256/256). |
| Does it cause anomalous differential properties? | **Yes**: extended differential uniformity 64/33/21 vs ≤ 15 for 4000 controls. |
| Does the structure help an attacker? | **Only on paper**: an attacker using the hidden field gains about 4–8 bits in single-characteristic probability at 2–4 rounds. The characteristics stay far beyond any attack (2⁻¹⁶⁷ at 3 rounds). No gain in the only working attack. The gain belongs to π itself, not to its pairing with L (stage F). |
| Is Kuznyechik weaker than with a random S-box? | **Only marginally, at 2 rounds**: about 4 bits in the best 2-round characteristic. At 3–4 rounds π is at the median of random S-boxes. In the working 2-round attack, random S-boxes are easier. |
| Attack on the full 10 rounds? | **None known or found.** The family where the gain appears cannot be used at ≥ 3 rounds at all. |
| Practical key recovery? | Only for **2 rounds**, and that attack works for *any* S-box. |
| Known classes of design-level trapdoors (partition, linear/nonlinear invariants, algebraic)? | **None found** in π, L, the constants or the key schedule. The one structural surprise in L is explained by a public MDS construction. |
| Weak keys or related-key properties (stage G)? | **None usable beyond 3 rounds, within the models studied.** Any related-key trail over ≥ 4 rounds that is fixed in advance costs ≥ 71 active S-boxes in the key schedule (p ≤ 2⁻³⁵⁵, Markov assumption, single trails). The TKlog gives no multiplicative related-key relation; L admits no bytewise or byte-permuting linear relation other than scalars. L admits no invariant subspaces of product form. |
| Proof of a deliberate backdoor? | **No.** There is strong evidence the published design story is incomplete. That is a different claim. |

## Background: why people suspect a backdoor

1. **Hidden structure.** π can be written as a discrete logarithm in a hidden
   field GF(2⁸)/(X⁸+X⁴+X³+X²+1) plus a few small tables (TKlog). Perrin
   estimates the chance that a random 8-bit permutation is a TKlog at about
   2⁻¹⁶⁰¹.
2. **Conflict with the designers' account.** The designers maintain that π
   came from a pseudo-random search filtered by quality criteria. Perrin reports
   meeting the alleged designer at an ISO meeting in Paris in October 2019. The
   designer kept the randomness claim and said the generating program had been
   lost [who.paris.inria.fr/Leo.Perrin/pi.html](https://who.paris.inria.fr/Leo.Perrin/pi.html). The stated procedure fits the structure that
   was found very poorly. Without the real generator, though, this is strong
   circumstantial evidence and not a proof of deception.
3. **Precedent.** Dual_EC_DRBG showed that unexplained structure in
   agency-supplied constants can hide a trapdoor. That raises the bar for trust;
   it is not evidence of an attack.
4. **Standardisation.** These concerns were raised while Kuznyechik was being
   considered for ISO/IEC 18033-3 (2018–2019). We have not seen the voting
   records, so we do not claim they were the only or the official reason for
   the objections. A 2018 designers' memorandum to WG2 was cited to us but was
   **not verified** here.

## Results

Scripts live in `experiments/verify/` and outputs in `results/verify/`. Run
everything from the repository root. Set `OMP_NUM_THREADS=1` for the parallel
scripts.

### R1. TKlog reconstruction

- **Hypothesis.** Perrin's published TKlog parameters reproduce π exactly.
- **Justification.** π(0) = κ(0). For x = α^l, i = l mod 17 and j = ⌊l/17⌋:
  π(x) = κ(16−j) if i = 0, otherwise κ(16−i) ⊕ (α¹⁷)^{s(j)}.
- **Experiment.** `stage1_2_tklog.py`. Field arithmetic is independent of the
  cipher implementation.
- **Result.** 0 mismatches out of 256. π(0)=0xFC, π(1)=0xEE, and π is a
  permutation. The earlier failure in `experiments/tklog.py` came from the log
  convention. Sage's GF(2⁸) is backed by Givaro, where `_log_repr(1) = 255`, not
  0. With the ordinary log, x=1 gives 0xFC, which collides with π(0). No value
  was patched by hand; the Givaro convention is applied uniformly.
- **Limitations.** None for the reconstruction itself.

### R2. Linear geometry of the TKlog

- **Hypothesis.** The algebraic objects in Perrin's description exist as
  claimed.
- **Experiment.** `stage1_2_tklog.py`. All 256 elements are checked, not
  samples. The per-element table is in `results/verify/tklog_classes.json`.
- **Result.** GF(16) is a subfield and GF(16)* = ⟨α¹⁷⟩. U = span(0x12, 0x26,
  0x24, 0x30) has dimension 4, U ∩ GF(16) = {0} and U ⊕ GF(16) = GF(2⁸). Every
  element falls into its predicted additive layer. The 16 non-trivial
  multiplicative cosets map to 16 distinct additive cosets of GF(16).

### R3. Extended differentials (Stanica–Dutta–Mandal, Tables 1–4)

- **Hypothesis.** N_c(a,b) = #{x : S(c·x ⊕ a) ⊕ S(x) = b}, computed in the
  Kuznyechik field 0x1C3, has the exceptional values reported in the paper.
- **Justification.** Theorem 6 of the paper: the hidden-field transitions
  (120 solutions) carry over with loss at most 2^rank. The rank is the
  F₂-rank of the map x ↦ c·_K x ⊕ c·_T x and equals deg(c). For c = 02 the rank
  is 1, so δ ≥ 60.
- **Experiment.** `stage3_extdiff.py` builds all 255 full tables, one counter
  row per (c,a).
- **Independent checks.**
  - Two field implementations agree on all 65 536 products.
  - A naive count with the cipher's own `gf_mul` agrees on 300 random
    (c,a,b).
  - Every row and column sums to 256 (doubly stochastic).
  - N_c(a,0) = 1 for every c ≠ 1 (Lemma 25).
  - Rows of N_c are pairwise distinct for every c ≠ 1.
  - The identity of Theorem 11 holds for all c.
- **Result.** Every checked number matches the paper:
  - δ_c = 64/33/21 for 02/e1, 04/91 and 03/be; the ordinary DDT gives 8;
  - all of Table 2, including the lower bounds 60/30/8/8/16;
  - the offset splits 64+56, 32+32+32+24 and 21+11;
  - E_c, η_c and I(K;B) in Tables 3 and 4 to 6 decimals;
  - corr(B(c), δ_c) = 0.9788451787 to 10 decimals.

  Two early mismatches were our own error. The paper rounds ⌈h/2^r⌉ up, and we
  had rounded down.

### R4. Exact two-round key recovery (paper §6)

- **Hypothesis.** The two-round attack works on standard Kuznyechik, with
  whitening and the RFC 7801 key schedule.
- **Experiment.** `stage5_two_round.py`.
  - Re-derives σ⊥ = 0.210276, det D*_S ≡ 1 (mod 5), all of Table 5,
    N1 = 14 117, ρ₂ = 0.7074682424211026, N2 = 40 and 240 669 queries.
    Everything matches exactly.
  - Then runs the attack on a vectorised two-round model that is checked
    against the reference implementation.
- **Result.** The full 256-bit master key was recovered for **21/21 keys**: the
  RFC test key plus 20 random keys (seed 2026).
- **Controls.** `control_two_round.py` and `control_large.py --n1` run the same
  attack with π replaced. The best multiplier is taken over all 254 values
  (N1 = 13 884 at c = 4f for π, matching the paper):

  | S-box | N1 (lower = easier to attack) |
  |---|---|
  | π | 13 884 |
  | affine copies A∘π∘B (n=8) | 13 768 / 13 957 / 14 054 (min/median/max) |
  | random permutations (n=8) | 10 999 / 11 191 / 11 347 |

- **Conclusion.** The attack is **generic** for two rounds. Random S-boxes need
  about 20 % less data than π. π sits inside the distribution of its own affine
  copies, so field alignment gives nothing here. The best multiplier, 4f, is
  not one of the structural classes.
- **Limitations.** Only 8+8 controls, because this metric is expensive (about
  27 min on 16 cores). The spread between controls is very narrow.

### R5. Large-scale controls of the S-box metrics

- **Hypothesis.** π is anomalous among S-boxes, and the anomaly comes from
  aligning the hidden field with the linear-layer field.
- **Controls** (`control_large.py --n 1000 --seed 1`):
  - **R**, 1000 uniformly random permutations;
  - **A**, 1000 copies A∘π∘B with independent random invertible affine A and
    B. They have exactly the same DDT and LAT spectra, degree, NL = 100 and
    δ = 8 as π.

  Random S-boxes that meet π's quality criteria (δ = 8) cannot practically be
  sampled; family A is the closest exact substitute. `check_controls.py`
  confirms that A-controls keep the **full TKlog structure** (120 solutions in
  the conjugated field) but not its alignment with the Kuznyechik field.
- **Multiple comparisons.** Each metric is the extreme value over all 254
  multipliers. π and every control are scored the same way, so the comparison
  is max against max.
- **Result.**

  | metric | π | R: min/median/max | A: min/median/max |
  |---|---|---|---|
  | max δ_c | **64** | 9 / 10 / 13 | 9 / 10 / 15 |
  | max E_c | **145 324** | 131 380 / 131 866 / 132 812 | 131 512 / 132 142 / 133 748 |
  | min N2 (stage-2 samples) | 39 | 37 / 38 / 39 | 37 / 38 / 39 |

  π is beyond every one of 2000 controls on the anomaly metrics (p ≤ 1/1001,
  the resolution limit). On attack cost (N2) it is no better than the
  controls, with p = 1.0.

  *Caveat (see stage F):* these metrics use only K-field multipliers. For an
  affine copy, the conjugated hidden-field multiplier recovers the same
  120-solution transition. The affine controls therefore lose the anomaly
  only for an attacker restricted to field K.

### R6. Characteristic gain over 2–3 rounds (paper §7) against controls

- **Hypothesis.** The extended-differential gain in the 16→1 and 16→1→16
  characteristic families is specific to π.
- **Experiment.** `char_search.py`. It reproduces Tables 6 and 7 exactly:
  c=01 gives −89.1504 / −174.30 and c=02 gives −83.9801 / −169.72. Each S-box is
  scored by its best characteristic over **all** multipliers, c = 1 included.
  The two runs are `--n 500 --seed 3` and `--n 2000 --seed 4`. A separate slow
  pure-Python implementation (`check_controls.py`) agrees to 4 decimals.
- **Result** (seed 4, n = 2000 per family; log₂ probability, higher is better
  for the attacker):

  | | π (c = 02) | R median | A median | π vs A | π vs R |
  |---|---|---|---|---|---|
  | 2 rounds | −83.98 | −85.34 | −89.57 | z = 16.4, 3.9 bits above the best control | 1.6 % of R are better |
  | 3 rounds | −169.72 | −167.30 | −174.89 | z = 12.3, 2.9 bits above the best control | **99.75 % of R are better** |

  Across 4000 controls a non-classical multiplier beat c = 1 only once. The
  seed-3 run gives the same picture.
- **Interpretation.**
  - Against equally good S-boxes, the field alignment gives π a real,
    reproducible gain of about 5–6 bits at the median. The gain is
    deterministic and explained by R3; it is not a statistical fluke.
  - Against random S-boxes, π is still stronger.
  - **Corrected in stage F.** Both points hold only for an attacker who uses
    K-field multipliers. An attacker who also uses the hidden field gains as
    much against affine copies as against π, and at 2 rounds π is then about
    4 bits weaker than a typical random S-box.
- **Why this gain is not an attack.**
  - At 2 rounds a 2⁻⁸⁴ characteristic needs about 2⁸⁴ pairs, while R4 breaks
    2 rounds with 2¹⁸ queries for any S-box.
  - At 3 rounds the best characteristic is 2⁻¹⁶⁹·⁷, below 2⁻¹²⁸. It cannot be
    used even with the full codebook.
  - At 4 rounds the gain is about 1.6 bits for the paper's attacker and about
    4.4 bits for the fair attacker of stage F, on characteristics of about
    2⁻¹⁹⁶.

  This family is therefore closed as a route to key recovery at any number of
  rounds.
- **Limitations.**
  - These are single-characteristic scores in the product model within a
    restricted family.
  - Clustering into differentials, other topologies and a 3-round extension of
    the exact §6 channel remain open. In §6 the second S-box layer already
    shrinks the information by a factor of about 150.

### R7. Nine rounds without pre-whitening (paper §8)

Not reproduced. The authors call it exploratory, because configurations were
selected after preliminary screening. It also omits the initial whitening key,
so it is **not** standard Kuznyechik. It carries no confirmatory weight.
**Update:** tested with a predeclared protocol in stage I1 and not reproduced.

## Design-level backdoor audit (stages A–D)

The question here is broader than R1–R7: does Kuznyechik contain any of the
*known classes* of design-level trapdoors, catalogued in the SoK by Shah Fahd
(ePrint 2026/2582), or anything else that gives an informed attacker an edge?
Scripts are in `experiments/backdoor/` and outputs in `results/backdoor/`.

### A. S-box trapdoor audit (`sbox_audit.py --n 1000 --seed 5`)

**Why the partition test is complete.** A partition that survives XOR with
*every* round key must be the coset partition of an F₂-subspace V. The S-box
maps V-cosets into W-cosets exactly when D_vS(x) ⊕ D_vS(0) ∈ W for all v ∈ V
and all x. So if r(v) = dim span{D_vS(x) ⊕ D_vS(0)} equals 8 for every v ≠ 0,
no partition trapdoor with dim W < 8 exists. Paterson's KG-DES and BEA-1 both
belong to this class.

The same argument extends to the full 128-bit state. Suppose V has an active
byte j. Then W must contain the whole byte j. L sends any nonzero byte to all
16 bytes, since the branch number is 17. So after one more S-layer, W is the
entire space. Hence **no nontrivial invariant coset partition or long subspace
trail exists for any number of rounds.**

Tests run on π and π⁻¹:
- partition trapdoors;
- linear structures;
- F₂ relations of degree ≤ 2 and ≤ 3 between x and S(x);
- nonlinear invariants of degree ≤ 2;
- polynomial density over the hidden field T and over K.

**Scope of the completeness claim.** The proof covers exactly the partitions
that are invariant under XOR with *all* keys, i.e. coset partitions, at every
round. It does **not** cover:
- partitions that survive only for a restricted key class (weak keys);
- nonlinear invariants of degree > 2;
- invariants that combine several S-boxes non-separably;
- structures that are not partitions at all.

**Positive controls.** A planted trapdoor S-box is detected (min r = 4, 337
linear structures). The AES S-box shows its known 39 quadratic relations.

| test | π | random (n=1000) | affine copies (n=1000) |
|---|---|---|---|
| min r(v) for π / π⁻¹ | 8 / 8 | always 8 / 8 | always 8 / 8 |
| linear structures | 0 | 0 | 0 |
| quadratic relations | 0 | 0 | 0 |
| cubic relations | 441 (= 697 − 256, generic) | 441 | 441 |
| invariants of degree ≤ 2 (π / π⁻¹) | 0 / 0 | 0 | 0 |
| nonzero polynomial coefficients over T / K | 255 / 255 (maximum) | median 254 | median 254 |

**Result.** Nothing was found. On every one of these tests π is
indistinguishable from random. Even over its own hidden field, π is a fully
dense polynomial. The TKlog partitions (Perrin) pair multiplicative cosets with
additive cosets, and XOR with the key does not preserve multiplicative cosets.
That is why the TKlog structure is not a partition trapdoor.

### B. Linear layer, constants and fields (`layer_keys_audit.py`, `linear_eigen.py`)

- **Round constants.** C_i = L(Vec₁₂₈(i)) for all 32 constants, matching the RFC
  test values. They have **no free parameters**; they are a fixed function of L.
- **Field polynomials.** 0x11D, the hidden field of π, is the lexicographically
  *first* of the 16 primitive polynomials of degree 8. It is the textbook
  default, for example in Reed–Solomon codes. 0x1C3, the field of L, is number
  13. Neither choice needs explaining.
- **Spectral structure of L (anomaly found and explained).**
  - The characteristic polynomial of the LFSR matrix R (L = R¹⁶) splits into
    16 distinct linear factors over GF(2⁸). For a random polynomial of degree 16
    the chance is of order 1/16! ≈ 10⁻¹³.
  - The roots are exactly **β¹²⁰, …, β¹³⁵ for β = α⁶⁴ = 0xA0**: 16 consecutive
    powers. This is the BCH-style recursive MDS construction of Augot–Finiasz
    (FSE 2014), a public design method.
  - It also explains the palindromic coefficients of L: the exponent range is
    symmetric, 120 + 135 = 255.
  - It explains the two eigenvalues of order 17, which give a 16-dimensional
    F₂-subspace fixed by L¹⁷. Random 16×16 matrices have none.
  - The "17" matching the 17 TKlog cosets is arithmetic: 255 = 3·5·17. The
    TKlog cosets live in field T and these eigenvalues live in field K.
  - The structure belongs to L alone. The S-layer separates consecutive L's, and
    test A shows it preserves no subspace structure.
- **How much freedom did the designers have?** (`bch_params.py`)
  - The parameters (field 0x1C3, β = α⁶⁴, l = 120) reproduce the RFC
    coefficients of L **exactly**, with no additional parameter.
  - In field 0x1C3 the construction admits 16 320 distinct matrices R.
    Requiring a palindromic polynomial forces l = 120 and leaves 64 candidates.
  - Of these 64, only 8 have the maximum of two coefficients equal to 1 (free
    multiplications in hardware). Those 8 form **one Frobenius orbit**
    (c ↦ c²), and L is one of them.
  - The same 64/8 split holds in each of the 16 fields.
  - So once "BCH-type, palindromic, cheapest" is fixed, the only unexplained
    choices are the field (1 of 16) and the orbit representative (1 of 8):
    about 7 bits of freedom. That is far too little to plant a hidden
    property in L by search.
- **Controls with other MDS layers** were run in stage F (Cauchy-class random
  MDS layers and all other palindromic BCH layers).

### C. Advantage of a holder of the TKlog secret

1. **The secret is no longer secret.** The decomposition has been public since
   2016 and 2019. Whatever it enables is now open to everyone. Every experiment
   in R3–R6 and A was run *as* an attacker who knows the TKlog. A remaining
   private advantage would have to come from knowledge **beyond** the TKlog.
2. **XOR-differential and linear cryptanalysis do not depend on the field.**
   DDT and LAT are defined over F₂, so describing π through a different field
   changes neither. Only multiplicative relations depend on the field. XOR key
   addition destroys them, except for the low-rank transfer of Theorem 6, and
   R3–R6 measured exactly that.
3. **Algebraic attacks.** The TKlog writes π through the discrete logarithm.
   Inside the cipher the S-box input is x ⊕ k, and log(x ⊕ k) bears no relation
   to log x. Test A confirms it: π has no low-degree relations and no sparse
   polynomial form even over T.

**Conclusion.** Knowing the TKlog gives no measurable advantage beyond what R6
already showed: a few bits in characteristics that cannot be used from
3 rounds on.

### D. Key schedule (`layer_keys_audit.py`)

- The master key follows from **any** pair of consecutive round keys
  (K₂ᵢ₊₁, K₂ᵢ₊₂) by inverting the key-schedule Feistel network. Verified on
  20/20 random keys (seed 31).
- This is a known structural property shared by Feistel-type key schedules,
  not a trapdoor. It matters only once an attack has already recovered two
  consecutive 128-bit round keys.
- (K₁, K₂) *is* the master key, so there are no equivalent master keys.
- Weak-key classes and related-key attacks: see stage G.

### E. Streebog

See stage H1 below. Conclusions for Kuznyechik do not automatically carry over to Streebog,
which uses π in a different construction.

## Stage F: interaction of π with the linear layer

Scripts are in `experiments/interaction/` and outputs in `results/interaction/`.

**What depends on L.** The metrics of R3 and R5 (δ_c, E_c, I(K;B)) involve only
the S-box and a field multiplication; L does not enter them. Replacing L leaves
them unchanged *by definition*, so they were not recomputed. Only the
characteristic scores (R6) and the attack cost N1 (R4) depend on L.

**A fairer attacker (correction to R5/R6).** The input multiplier in an
extended differential is chosen by the *attacker*. Any invertible F₂-linear map
M works: whitening still gives the effective row a ⊕ (I ⊕ M)K. R5, R6 and the
paper restrict the attacker to multiplication in the Kuznyechik field K. An
attacker who knows the (public) TKlog can multiply in the hidden field T
directly; for π the hidden transition then has 120 solutions instead of 64.
Against an affine copy A∘π∘B, the same attacker uses B⁻¹·c_T·B and finds
exactly the same 120. This was checked for every copy. We therefore report two
attackers. Both take the best of the classical attack and their multiplier set:
- **K\***: classical, plus K-field multipliers (the paper's attacker);
- **KT\***: classical, plus K-field multipliers, plus T-field multipliers
  (conjugated for affine copies).

**Random MDS layers** (`mds.py`). Cauchy matrices M[i,j] = 1/(xᵢ + yⱼ) over
0x1C3 with disjoint random point sets, followed by random row/column
permutations and nonzero scalings. This samples the Cauchy-equivalent
**subclass** of MDS matrices, not all MDS matrices uniformly. The generator
never uses the Kuznyechik matrix. Independent checks run on the Kuznyechik L
and on generated layers:
- inverse exists;
- all 1×1, 2×2 and 3×3 minors are nonzero (exhaustive);
- 2000 random larger minors are nonzero;
- branch number 17 on all inputs of weight 1 and 2 (exhaustive).

A matrix with one entry set to zero is correctly rejected. For the Kuznyechik L
the computed inverse equals the reference L⁻¹.

**Scorer** (`char_general.py`). It reproduces the paper's 2-, 3- and 4-round
values exactly. For c = 01: −89.1504 / −174.30 / −200.8105. For c = 02:
−83.9801 / −169.72 / −199.2480.

**Groups** (`run_stage_f.py --n 200 --seed 2`; replication `--n 100 --seed 1`):

| group | S-box | L | n |
|---|---|---|---|
| A | π | Kuznyechik | 1 |
| B | π | random Cauchy MDS | 200 |
| B′ | π | the other 63 palindromic BCH layers of field 0x1C3 | 63 |
| C | affine copies of π | Kuznyechik | 200 |
| D | affine copies of π | random Cauchy MDS | 200 |
| R | random permutations | Kuznyechik | 200 |

**Result for the fair attacker KT\*** (offset a = 0 allowed; log₂ probability;
median [5 %, 95 %]; p = share of controls at least as good for the attacker as A):

| rounds | A | B | B′ | C | D | R |
|---|---|---|---|---|---|---|
| 2 | **−81.29** | −83.45 [−85.18, −81.00], p = 0.085 | −83.36, p = 0.125 | −81.24, p = 0.53 | −83.49, p = 0.11 | −85.35 [−86.11, −84.28], **p = 0.005** |
| 3 | **−166.92** | −169.18, p = 0.065 | −169.12, p = 0.125 | −166.72, p = 0.54 | −169.21, p = 0.09 | −167.29, p = 0.35 |
| 4 | **−196.45** | −198.93, p = 0.09 | −199.29, p = 0.08 | −197.80, p = 0.24 | −199.02, p = 0.10 | −198.50, p = 0.10 |

The attacker's gain over the classical attack of the *same* cipher is shown
below. For random S-boxes, 508 extra linear multipliers give a gain of
exactly 0.

| rounds | A | B | B′ | C | D | R |
|---|---|---|---|---|---|---|
| 2 | 7.9 bits | 6.1 | 6.2 | 8.3 | 6.0 | 0 |
| 3 | 7.4 | 5.9 | 5.9 | 7.9 | 5.9 | 0 |
| 4 | 4.4 | 4.1 | 3.7 | 5.3 | 3.7 | 0 |

The seed-1 run (n = 100) gives the same picture. In two random S-boxes no
16→1→16→1 path is admissible, so their 4-round score is −∞.

**Answers to the stage-F questions.**
1. *Does the anomaly survive replacing L?* **Yes.** π keeps a gain of about
   6 bits with any MDS layer, Cauchy or BCH. The anomaly belongs to π (the
   TKlog), not to the pair (π, L).
2. *How unusual is the Kuznyechik L?* Mildly. For the fair attacker, A sits at
   about the 88–93rd percentile of the B and B′ distributions (p = 0.065–0.125).
   Twelve comparisons were made, so this is not significant.
3. *Is there a specific π–L interaction?* **No evidence.** Affine copies with
   the same L (group C) are exactly as exploitable as π (p ≈ 0.5). The K-field
   "alignment" of R5/R6 matters only to an attacker who does not use the hidden
   field.
4. *Does the BCH construction explain anything?* BCH layers behave like random
   Cauchy layers (B′ ≈ B).
5. *Practical advantage?* **No.** The best characteristics are 2⁻⁸¹ at 2 rounds
   (already broken with 2¹⁸ queries for any S-box), then 2⁻¹⁶⁷ at 3 rounds and
   2⁻¹⁹⁶ at 4 rounds. Both are below 2⁻¹²⁸, so even the full codebook cannot
   use them.

**What this corrects.** Under the fair attacker:
- The claim in R5 and R6 that the gain is "specific to π compared with equally
  good S-boxes" holds only for an attacker restricted to K-field multipliers.
- The claim that "π is stronger than a random S-box" no longer holds at
  2 rounds: π is about 4 bits weaker than the median random S-box, p = 0.005.
  At 3 and 4 rounds π is at the median or 90th percentile of random S-boxes.
- The gain at 4 rounds is about 4.4 bits, not about 1.6.

None of this changes the absence of an attack.

## Stage G: weak keys and related keys

Script: `experiments/keys/stage_g.py`. Outputs: `results/keys/` (main run
`--n 2000 --seed 7`, replication `--n 1000 --seed 8`; identical deterministic
parts, the same conclusions from the controls). Runtime is under 20 s.

### G1. Related-key XOR-differential trails

**Model.** Byte-truncated trails over the data path and the key schedule
together, tracked by byte weights. L is MDS with branch number 17, so every pair
of input and output patterns with |in| + |out| ≥ 17 is allowed. A XOR of weights
a and b can give any weight in [|a − b|, min(16, a + b)]. Under these rules the
weight model is the exact projection of the byte-pattern model. It ignores the
actual coefficients of L and the constants, so it gives a **lower bound** on the
number of active S-boxes of any real trail. Active S-boxes of the data path and
of the key schedule are counted separately. The key schedule is counted only up
to the last round key the trail uses. Starting at round 1 is the cheapest
alignment for the attacker: a window that starts at an even round needs at
least as many key-schedule blocks.

**Single-key sanity check.** 1/17/18/34/35/51/52/68/69 active S-boxes for
1–9 rounds, i.e. the usual 17 per two rounds.

**Related key.** Pareto front: (key-schedule actives, data-path actives).

| rounds | front (ks, data) |
|---|---|
| 1 | (0, 0): trivial, K₁ and K₂ are the master key |
| 2 | (35, 1), (36, 0) |
| 3 | (35, 1), (51, 0) |
| 4 | (71, 1) |
| 5 | (71, 2), (86, 1) |
| 6 | (107, 3), (108, 2), (122, 1) |
| 9 (full) | (143, 4), (157, 3), (172, 2) |

The front comes from an exhaustive dynamic program over the weight model, so it
covers **all** truncated trails allowed by the MDS rules. Real trails can only
be more expensive. Every block of 8 Feistel steps in the key schedule costs at
least 35 active S-boxes.

**What the numbers mean, and what they do not mean.** The maximum differential
probability of π is 2⁻⁵. Fix in advance a key-schedule trail with ks active
S-boxes. This fixes the master-key difference ΔM. Take M uniformly at random
and assume the usual Markov independence between steps. Then (M, M ⊕ ΔM)
follows that trail with probability ≤ 2⁻⁵ᵏˢ. The expected number of master keys
M for which it does is ≤ 2²⁵⁶ · 2⁻⁵ᵏˢ.

- For any trail over ≥ 4 rounds, ks ≥ 71, so this expected number is
  ≤ 2²⁵⁶⁻³⁵⁵ = 2⁻⁹⁹. For the full cipher it is ≤ 2²⁵⁶⁻⁷¹⁵.
- This does **not** say that no key pair follows *some* trail. Every pair
  (M, M') follows exactly one trail, its own, and there are far more trails
  than 2⁹⁹. The statement concerns an attacker who has to commit to a trail, or
  to a key relation, before seeing the key. That is what a related-key attack
  needs.
- For 2–3 rounds, a trail fixed in advance can hold for a weak-key class of at
  most 2²⁵⁶⁻¹⁷⁵ = 2⁸¹ master keys. 2 rounds are already broken with a single
  key anyway (R4).

**Limits.**
- These are bounds on single trails, not on differentials. Clustering many
  trails with the same input and output differences is not counted. The margin
  for ≥ 4 rounds is about 100 bits, so clustering would have to be extreme to
  change the conclusion. It is not *proven* that it cannot be.
- The Markov assumption is a heuristic. The key schedule is a fixed function
  with fixed constants, not a cipher with independent round keys.
- Only XOR differences are covered. Other key relations are covered only as far
  as G2 goes.

### G2. Multiplicative related keys

XOR with the key commutes with any F₂-linear map D: D x ⊕ D k = D(x ⊕ k). So the
relation x' = D x, K'ᵣ = Dᵣ Kᵣ passes the X layer for free. It passes the
S-layer when π(A y) = B π(y) bytewise, and L when L D L⁻¹ is again bytewise.
This is the natural related-key test for a multiplicatively structured S-box
such as a TKlog.

- **Complete classification.** All byte-diagonal F₂-linear D with L D L⁻¹ also
  byte-diagonal were found by linear algebra (2048 unknowns). The solution
  space has F₂-dimension 8 and consists exactly of the scalars c·I, c ∈ K.
  Multiplications in the hidden field T, Frobenius maps and every other
  bytewise linear map are excluded by L.
- **Byte permutations as well (G2b).** S-layers commute with byte
  permutations, so the classification is extended to block-monomial maps
  D = P_σ · diag(Aⱼ): byte permutations combined with arbitrary bytewise
  F₂-linear maps, with L D = D' L and D' of the same form.
  - Write D' = P_τ · diag(Bᵢ). Then Bᵢ conjugates multiplication by each
    cross-ratio of L into multiplication by a cross-ratio. For L the
    cross-ratios with any fixed first row generate all of K* (checked for all
    16 rows). So Bᵢ normalises K* in GL(8, F₂), i.e. Bᵢ(x) = b·x^(2^f).
  - What remains is a finite search over (τ, σ, f) on cross-ratios, done
    exhaustively by backtracking.
  - **Result: only the identity permutation with f = 0.** Combined with the
    linear-algebra step, the only block-monomial relations compatible with L
    are the scalars c·I.
  - Positive control: for a random circulant matrix the same search finds all
    16 cyclic byte shifts.
- **S-box test.** N(c, d) = #{y : π(c·y) = d·π(y)}.

| statistic | π | random (n=2000), min/median/max | affine copies (n=2000) |
|---|---|---|---|
| max N in K | 7 | 6 / 7 / 11 (p(≥π) = 0.93) | 6 / 7 / 10 (0.92) |
| max N in T (diagnostic) | 8 | 6 / 7 / 11 (0.27) | 6 / 7 / 11 (0.28) |
| #(c, d) with N ≥ 6 in K | 36 | median 38 (0.60) | median 36 (0.58) |
| #(c, d) with N ≥ 6 in T | 34 | median 38 (0.69) | median 38 (0.69) |

π is a typical permutation here, **even over its own hidden field T**. The TKlog
structure does not produce multiplicative self-similarity π(c·y) = d·π(y).
The best multiplicative related-key chain through the data path alone has
probability 2⁻⁸³ for one round and 2⁻⁷⁹⁴ for 9 rounds. That ignores the key
schedule, whose constants break the relation further.

**Scope.** G2 covers exactly the relations x' = D x, K'ᵣ = Dᵣ Kᵣ with D
block-monomial and F₂-linear, holding bytewise with the probability N(c, d)/256.
It does not cover:
- affine relations mixing a linear map with a XOR difference
  (x' = D x ⊕ δ);
- relations that are not bytewise at the S-layer;
- nonlinear relations between keys;
- related-key attacks of other kinds, such as boomerangs, or related-key
  differentials with clustering.

So the negative result is specific to the multiplicative relation that the
TKlog structure would most naturally suggest. It is not a statement about
related-key attacks in general.

### G3. Weak keys through invariant subspaces of product form

An invariant subspace attack (PRINTcipher, Midori) works for the weak keys
whose round keys lie in a coset of a subspace U. With U = V₀ × … × V₁₅, the S-layer
needs equal dimensions of Vⱼ and of their images, and L(U) must again be a
product. Write L = (mᵢⱼ). Then the projection of L(U) on byte i contains every
mᵢⱼVⱼ. Comparing dimensions forces all Vⱼ to have the same dimension and
Vⱼ = mᵢⱼ⁻¹mᵢₖVₖ for all i, j, k. Hence V₀ is invariant under multiplication by
every cross-ratio mᵢⱼmᵢₖ⁻¹mₗₖmₗⱼ⁻¹.

For L the cross-ratios take **all 255** nonzero values and generate K*. So
Vⱼ ∈ {0, K}: **no nontrivial invariant subspace of product form exists, for any
key and any S-box.** This is a property of L alone. Together with stage A, which
excludes coset partitions that survive every key, it rules out the classical
invariant-subspace weak keys. It does not cover invariant subspaces that are
not products of byte subspaces, nor weak-key nonlinear invariants of degree > 2.

### G4. Key-schedule avalanche

The vectorised key schedule was checked against the reference. Over 200 keys
and all 256 single-bit flips, K₃…K₁₀ change by 64.0 bits on average. The mean
for each flipped bit lies in 62.5–65.6. Every round-key difference from K₃ on
has at least 13 nonzero bytes. That is consistent with random 16-byte
differences. These are sanity checks: they found no obvious defect, but they are
not evidence of cryptographic strength.

### Slide and self-similarity

The key schedule uses 32 distinct constants Cᵢ = L(Vec₁₂₈(i)). A slid pair
(K'ⱼ = Kⱼ₊ₛ for all j) needs the 8-step blocks with different constants to agree
on the same 256-bit input. Each extra block adds an independent 256-bit
condition, so no slid key pairs are expected (a heuristic count, not a proof). Probability-one related-key
properties, such as the DES complementation property, would show up in G1 as a
trail with zero active S-boxes. Apart from the trivial 1-round case, there is
none.

**Stage G result.** Within the models studied, no weak-key class and no
related-key property usable against more than 3 rounds was found:
- XOR-difference trails, under the Markov assumption;
- block-monomial linear key relations, which include the multiplicative
  relations of the TKlog;
- invariant subspaces of product form;
- slid pairs.

In particular, the TKlog structure gives no multiplicative related-key
relation. These are bounds and classifications within stated models, not a
proof that no related-key attack on Kuznyechik exists.

## Stage I1: validation of the 9-round distinguisher (ePrint 2025/1238)

Script `experiments/i1/validate_ecd.py`; the protocol was committed before the
run (commit d4ce16b). Output in `results/i1/` (`--log2n 25 --seed 11`, about 40 min
on 16 cores).

**The claim.** ePrint 2025/1238, also §8 of arXiv:2507.02181v4, reports a
distinguisher on 9-round Kuznyechik without the initial whitening key:
- pairs x' = c·x ⊕ a, with a in one byte, recording the one-byte output
  difference;
- 65 280 cells, 5·10⁶ pairs per configuration;
- strongest cell 130 hits against 76.6 expected ("1.7×", c = 04, byte 8),
  after screening about 36 configurations.

The arXiv version itself calls this exploratory.

**The authors' own data.** The two runs (seeds 37 and 42) disagree.
- (04, byte 8) is "significant" with seed 42 but gives 1.5× and p = 0.76 with
  seed 37.
- Each run flags different configurations.
- All reported maxima at all rounds and all c lie at 1.5–1.7×.

**Null calibration.** Simulate their scale (36 × 65 280 cells × 5·10⁶ pairs)
under exact uniformity, 1000 times. The largest cell has median 124 hits (1.62×)
and P[max ≥ 130] = 0.041, before accounting for any screening. So 1.7× is the
expected maximum of pure noise.

**Predeclared test.** The same experiment on fresh random keys, with
N = 2²⁵ pairs per pass (expected 514 per cell):
- all 7 multipliers and both readings of "byte 8" (index 7 or 8);
- rounds 1–9;
- groups: π without whitening, π standard, 2 random S-boxes, 2 affine copies.

| test | result |
|---|---|
| H1: π, no whitening, r = 5–9, 70 units × 2 tests (max cell and χ²), Bonferroni α = 0.01 | **0 rejections** |
| H2: the authors' cell (29, 8d), c = 04, r = 9 | 548 and 529 hits vs 514 expected; p = 0.14 and 0.52 |
| positive control, c = 01, r = 1 | z_χ² ≈ 4660, max cell 8–14× (structure detected) |
| r ≥ 2, every group and every c | median max-cell ratio 1.19, as expected for noise; χ² z within ±3 |

π behaves exactly like random S-boxes and affine copies from round 2 on. A real
1.7× cell would give about 874 hits against 514, about 16σ, so the test had
ample power. We also do not see the non-uniformity the paper reports for
c = 01 at 5–7 rounds (G-test p down to 10⁻¹⁰).

**Conclusion.** The 9-round observation is not reproduced. It is consistent
with the maximum of noise over a screened family of tests. This closes R7.

## Stage H1: Perrin's Open Problem 1 for Streebog (known-key coset propagation)

Scripts are in `experiments/streebog/`, outputs in `results/streebog/`.
`streebog.py` reproduces the RFC 6986 Example 1 hash. The parameters were
extracted from the RFC into `data/streebog/params.json`.

**The question.** Perrin (ToSC 2019, §5.3) asks: *"Is there a way to leverage
the partition-preserving property of π to mount an attack against Streebog?"*
- A TKlog maps multiplicative cosets μ·GF(16)* to additive cosets of GF(16).
- Streebog's linear layer works over the same field as the TKlog.
- Perrin notes that it is *"unclear what happens when multiple cells of the
  input vector are active"*.

Streebog differs from Kuznyechik in one way that matters. In the compression
function the round keys are known to the attacker, and in free-start settings
they are chosen. The argument we used for Kuznyechik, that an unknown key XOR
destroys multiplicative cosets, therefore does not apply. We give the attacker
known and freely chosen round keys, ignoring the key schedule. That is a
*stronger* attacker than any real one.

**Facts checked.**
- Streebog's l is an 8×8 matrix over GF(2⁸)/0x11D in the natural byte
  representation (all 30 irreducible polynomials tried; also 0x171 with
  reversed bits). It equals Perrin's LF up to byte order and is a Cauchy matrix.
- **H1a** (`h1_cosets.py --n 1000 --seed 13`). Of all 272 cosets c ⊕ λ·GF(16)
  and 17 multiplicative cosets, π and π⁻¹ map to structured sets (affine
  dimension ≤ 5, or ≥ 8 points in one multiplicative coset) **only** in the
  cases the TKlog already explains:
  - λ·GF(16) = λ·GF(16)* ∪ {0} under π;
  - cosets of GF(16) itself under π⁻¹.

  The count of unexplained cases is 0. Every one of the 2000 controls is far
  from π (p ≤ 1/1001).
- **Inner function.** From R1, π(α^(μ+17t)) = κ(16−μ) ⊕ α^(17·s(t)) for μ ≠ 0.
  So after π every such cell is a constant ⊕ w(t), with the **same** w for all
  cosets.

**H1c: lemma for two active cells** (`h1c_two_cells.py`, exhaustive).
- Setup: two cells on multiplicative cosets μ₁, μ₂, driven by one parameter
  t ∈ ℤ₁₅ with relative index shift e, combined with field coefficients
  (1, m). That is 17·17·15·255 = 1 105 425 cases.
- Result: the output is an affine 4-space, the only shape π can process
  further, **if and only if** one of the following holds:
  - (i) the two cells share the same index function: e = 0 and μ₁, μ₂ are both
    nonzero or both zero;
  - (ii) m ∈ GF(16)*.
- In every other case the affine dimension is ≥ 5. No exceptions were found.

**H1b: propagation through Streebog rounds** (`h1b_propagate.py --n 200 --seed 17`).
- Setup: a 15-state set that starts on multiplicative cosets. At every round
  the attacker picks each key byte so that every byte that can be aligned
  becomes exactly λ·GF(16)*.
- Start families tried:
  - every single start byte and coset (64 × 17);
  - all 255 subsets of a word's bytes with a common parameter;
  - 2000 random multi-word starts.

| | round 1 | round 2 | round 3 |
|---|---|---|---|
| best start, Streebog l | 8 aligned bytes | **64 aligned** | **0 aligned**, all 64 bytes affine dim 7–8 |
| subset starts (255) | — | all reach 2 | none reach 3 |
| random Cauchy MDS over 0x11D (200) | | all reach 2 | none reach 3 |

Why it stops at round 3:
- In rounds 1–2 the transposition P leaves one active cell per word, so the
  structure survives with chosen keys.
- In round 3 all 8 cells of each word are active. By the lemma, alignment then
  needs either all 8 coefficients of a column in one GF(16)*-class or all 8
  index shifts equal.
- In Streebog's l at most 2 entries of a column share a class. The index shifts
  are set by the logarithms of the coefficients, and key XOR cannot change
  them.
- The inverse direction (π⁻¹, L⁻¹) needs coefficients in GF(16)* in every
  active cell. L⁻¹ has at most 3 per column, so the chain stops after one
  round. L⁻¹ has 8 such entries in total against a median of 4 for random
  Cauchy matrices (p = 0.039). That is one of several comparisons looked at, so
  it is not significant.

**Answer within this model.** Even with known and freely chosen round keys,
the partition structure of π propagates through **exactly 2 rounds** of
Streebog's 12-round cipher E. This holds for every start we tried. It is the
same for random MDS layers over the same field, so it is not specific to
Streebog's l. The obstacle is exactly the multi-cell case Perrin left open,
and the lemma above characterises it.

**Not covered.**
- Starting sets with more than one free parameter, e.g. products of cosets.
- Probabilistic, partial-alignment versions of the property.
- The real key schedule, which can only make things harder.
- Compression-function attacks that use other techniques, e.g. rebound attacks.

Known attacks on Streebog reach 9.5 rounds (collision on the compression
function; secondary source, not checked against the paper) by generic techniques,
far beyond this 2-round property.

## Issues found in the earlier scripts

- `experiments/sbox_analysis.py` computes nonlinearity from the 8 single output
  bits only. The true NL uses all 255 component functions and is **100**, not 102.
  As a result `results/random_perms.json` compares inflated values.
- The F₂-rank helpers in `experiments/tklog.py` and
  `experiments/extended_differential.py` do not perform correct elimination.
  They happen to return correct ranks on these inputs. `experiments/verify/gf.py`
  has a correct version.
- `tests/` needs `pytest`, which is not installed.

The reference cipher (`src/gost/kuznechik.py`) and the tables in
`data/original/` were not modified.

## Conclusions

1. **TKlog structure: confirmed**, byte for byte, with its full linear
   geometry.
2. **Proven cryptographic weaknesses.** There is an extreme, structurally
   explained anomaly in the extended differential tables: δ up to 64 in field K
   and 120 in the hidden field. An attacker who uses the hidden field gains
   about 4–8 bits in single-characteristic probability at 2–4 rounds. At
   2 rounds this makes π about 4 bits weaker than a typical random S-box; at
   3–4 rounds it is typical. The gain belongs to π, not to its pairing with L.
   It does not appear in the only working attack, where random S-boxes are
   easier to attack.
3. **Attack on standard 10 rounds: none.** None is published, and none
   followed from this work. The one family where the structure helps is unusable
   from 3 rounds on.
4. **Practical key recovery: only for 2 rounds**, and it is generic. With a
   random S-box it is about 20 % cheaper.
5. **Weak keys and related keys (stage G): nothing usable beyond 3 rounds**
   within the trail, multiplicative-relation and product-subspace models
   studied.
6. **Deliberate backdoor: no evidence.** What *is* established is that π has a
   hidden structure whose chance appearance is negligible, and that the
   designers' account of its origin fits it very poorly. That is a legitimate
   reason for distrust and for continued cryptanalysis. It does not show that
   the structure gives anyone a working trapdoor. The absence of a public attack
   does not show the opposite either: a trapdoor usable only with secret
   knowledge would by design not show up in open analysis.

## Open work

Stage I0 (literature coverage map and the plan for stage I): see [COVERAGE.md](COVERAGE.md).

- An upper bound on the information carried by a 3-round extension of the
  exact §6 channel, to see whether any signal survives.
- Differential clustering (beyond single characteristics) for the c = 02/e1
  classes at 3–4 rounds, compared against A-controls.
- A larger N1 control (n ≥ 100 per family; about 4 h on 16 cores).
- **Next steps (status 2026-11-29; I0, I1 and H1 done). Pick one:**
  1. **H follow-up.** Start sets with two or more free parameters (products of
     cosets) and partial/probabilistic alignment: does the 2-round bound of H1
     still hold? Then the real Streebog key schedule.
  2. **I2: boomerang and differential-linear.** BCT and DLCT of π, including
     hidden-field variants, against R and A controls; then 3–5-round sandwich
     bounds. Not studied for Kuznyechik in the literature.
  3. **I4: division property.** Bit-based division trails of π against random
     degree-7 S-boxes. The best published attacks (7 rounds) are integral.
     Needs a MILP/SAT solver to be installed first.
  4. **I3: clustering** at 3–4 rounds, starting by reproducing Kiryukhin's exact
     2-round MEDP (see the item above).
  5. **J: final independent audit** of code, statistics and wording, then the
     final report.
- An independent audit of this repository by a third party.

## Reproduction

```bash
python3 experiments/verify/stage1_2_tklog.py              # R1, R2
python3 experiments/verify/stage3_extdiff.py              # R3
python3 experiments/verify/stage5_two_round.py 20         # R4 attack, seed 2026
export OMP_NUM_THREADS=1
python3 experiments/verify/control_two_round.py 10        # R4 control
python3 experiments/verify/control_large.py --n 1000 --seed 1        # R5 (~5 min)
python3 experiments/verify/control_large.py --n 8 --seed 98 --n1     # R4 N1 (~27 min)
python3 experiments/verify/char_search.py --n 2000 --seed 4          # R6 (~13 min)
python3 experiments/verify/check_controls.py              # control sanity, slow cross-check
python3 experiments/backdoor/sbox_audit.py --n 1000 --seed 5        # A (~1 min)
python3 experiments/backdoor/layer_keys_audit.py           # B, D
python3 experiments/backdoor/linear_eigen.py               # B, spectrum of L (~6 min)
python3 experiments/backdoor/bch_params.py                 # B, design freedom of L (~1 min)
python3 experiments/interaction/run_stage_f.py --n 200 --seed 2     # F (~10 min)
python3 experiments/interaction/run_stage_f.py --n 100 --seed 1     # F replication
python3 experiments/keys/stage_g.py --n 2000 --seed 7              # G (~20 s)
python3 experiments/keys/stage_g.py --n 1000 --seed 8              # G replication
python3 experiments/i1/validate_ecd.py --log2n 25 --seed 11        # I1 (~40 min)
python3 experiments/streebog/streebog.py                           # Streebog self-test (RFC 6986)
python3 experiments/streebog/h1_cosets.py --n 1000 --seed 13       # H1a
python3 experiments/streebog/h1c_two_cells.py                      # H1c
python3 experiments/streebog/h1b_propagate.py --n 200 --seed 17    # H1b (~2 min)
```

## References

- A. Biryukov, L. Perrin, A. Udovenko. *Reverse-Engineering the S-Box of
  Streebog, Kuznyechik and STRIBOBr1.* EUROCRYPT 2016 [ePrint 2016/071](https://eprint.iacr.org/2016/071).
- L. Perrin. *Partitions in the S-Box of Streebog and Kuznyechik.* ToSC 2019(1),
  IACR ePrint 2019/092 [ePrint 2019/092](https://eprint.iacr.org/2019/092).
- L. Perrin. FAQ on the S-box π [who.paris.inria.fr/Leo.Perrin/pi.html](https://who.paris.inria.fr/Leo.Perrin/pi.html).
- P. Stanica, R. Dutta, B. Mandal. *Extended Differential Cryptanalysis of
  Kuznyechik.* arXiv:2507.02181v4 [arXiv:2507.02181](https://arxiv.org/abs/2507.02181).
- Shah Fahd. *SoK: Design-Level Backdoors in Block Ciphers: Constructions, Detection, and Key Recovery.* [ePrint 2026/2582](https://eprint.iacr.org/2026/2582).
- D. Augot, M. Finiasz. *Direct Construction of Recursive MDS Diffusion Layers Using Shortened BCH Codes.* FSE 2014.
- [RFC 7801](https://www.rfc-editor.org/rfc/rfc7801), *GOST R 34.12-2015: Block Cipher "Kuznyechik"*.
