**English** | [Русский](COVERAGE.ru.md)

# Stage I0: literature coverage map for Kuznyechik cryptanalysis

Purpose: before searching for new attacks on 3–10 rounds, record what the
published literature already covers, map it against this project (R1–R7, A–G),
and choose the directions for stage I. No new attacks or large computations
were run for this stage.

**Verification marks.**
- **V**: read in the primary source, i.e. the paper PDF or its abstract page.
- **S**: secondary source only. That means a search snippet, a citing paper,
  or the overview slides by the designers' side, Ivanov–Matyukhin–Marshalko–
  Shishkin, RusCrypto 2025 [IMMS25]. Numbers marked S must be checked against
  the paper before being cited as fact.

The literature search was done on 2026-11-29. CTCrypt proceedings at
cryptoacademy.gov.ru could not be opened (expired TLS certificate), so items
known only from CTCrypt programmes are marked S.

**Project status categories** (as requested):
- **E**: checked experimentally;
- **M**: excluded mathematically within a stated model;
- **H**: checked heuristically, e.g. with a Markov assumption or by sampling;
- **N**: not checked.

## 1. Published attacks and bounds

Rounds count full SPN rounds out of 9. Standard means pre-whitening plus the
full RFC 7801 key schedule.

| # | Work | Rounds | Model | Data / Time / Memory | Result | Uses π structure? | Target | Mark |
|---|---|---|---|---|---|---|---|---|
| 1 | AlTawy–Youssef 2015, MITM with differential enumeration ([ePrint 2015/096](https://eprint.iacr.org/2015/096)) | 5 | single key, chosen ciphertext | 2¹¹³ / 2¹⁴⁰·³ / 2¹⁵³·³ | key recovery | no (generic S-box, MDS structure) | standard | V (numbers also in BKP16 Table 1) |
| 2 | Tolba–Youssef, ICISC 2017 ([doi](https://doi.org/10.1007/978-3-319-78556-1_2)) | 6 (and improved 5) | single key, chosen plaintext | 6 rounds: 2¹¹³ / 2²³¹ / 2²²⁵ [IMMS25]; 5 rounds: 2¹¹³ / 2¹³⁴·⁷ / 2¹⁵⁴ | key recovery | uses the exact coefficients of L, not π | standard | S |
| 3 | Biryukov–Khovratovich–Perrin, multiset-algebraic, ToSC 2016(2) ([ToSC](https://tosc.iacr.org/index.php/ToSC/article/view/572)) | 6 / 7 | single key, chosen plaintext | 6: 2¹²⁰ / 2¹⁴⁶·⁵ / 2¹³²; 7: 2¹²⁸ / 2¹⁵⁵ / 2¹⁴⁰ | key recovery, deterministic | **no**: only deg π = 7; the method works for secret S-boxes | standard | V (PDF, §3, Table 1) |
| 4 | Dunkelman–Ghosh–Keller–Leurent–Marmor–Mollimard, partial sums + FFT ([ePrint 2023/1659](https://eprint.iacr.org/2023/1659)) | 7 | as #3 | 2¹²⁸ / ≈2¹⁴⁸ [IMMS25] | key recovery | no | standard | V (abstract: "factor of more than 80" over #3); 2¹⁴⁸ is S |
| 5 | Kiryukhin, exact 2-round MEDP/MELP, CTCrypt 2018 ([ePrint 2018/1085](https://eprint.iacr.org/2018/1085)) | 2 | bound | MEDP = 2⁻⁸⁶·⁶⁶, MELP = 2⁻⁷⁶·⁷³⁹ | provable bound (differentials, linear hulls) | uses the actual π and L | standard | V |
| 6 | Kiryukhin, non-minimum-weight 2-round differentials, CTCrypt 2020 ([ePrint 2020/1208](https://eprint.iacr.org/2020/1208)) | 2 | bound | weights 18, 19: 2⁻⁸⁸·⁴², 2⁻⁸⁰·⁵⁰ [IMMS25] | bound | actual π, L | standard | S |
| 7 | Ishchukova–Tolomanenko–Babenko, SIN 2017 ([doi](https://doi.org/10.1145/3136825.3136880)) | 3 | differential characteristic | p = 2⁻¹⁰⁸ | characteristic | not stated | standard | S |
| 8 | Shen–Liu–Sun–Li, impossible differentials of SPN ciphers, Inscrypt 2016 ([doi](https://doi.org/10.1007/978-3-319-54705-3_4)) | 3 | impossible differential | not stated | distinguisher | uses S-box details, +1 round over structural bound | standard | S |
| 9 | Upper bound of the longest impossible differentials (KoreaScience 2019) | ≤ 2 structurally | structural | — | no 3-round ID without S-box details | — | — | S |
| 10 | ElSheikh–Youssef, MILP bit-based division property, ACISP 2021 ([ePrint 2021/643](https://eprint.iacr.org/2021/643)) | 3, 4 (distinguishers, improved) | integral | 4 rounds with 2¹²⁰ texts [IMMS25] | distinguisher | through the bit-level ANF of π, generic method | standard | V (abstract); data S |
| 11 | Stanica–Dutta–Mandal, extended differentials ([arXiv 2507.02181](https://arxiv.org/abs/2507.02181)) | 2 (exact key recovery); 2–4 (characteristics) | single key, c-differential | 2 rounds: 240 669 queries | key recovery at 2 rounds; characteristics only beyond | **yes** (c-differential uniformity 64) | standard | V; reproduced in R3–R6 |
| 12 | Stanica–Dutta–Mandal, truncated inner c-differential ([ePrint 2025/1238](https://eprint.iacr.org/2025/1238)) | **9** (and fewer) | statistical distinguisher | ≈ 2³³ pairs / 2³⁴ / 2¹⁶ | distinguisher only; bias ratio ≈ 1.7, corrected p ≈ 1.85·10⁻³ | yes (c = multiplier) | **no pre-whitening** (not standard) | V (PDF); **not reproduced in I1** (predeclared test, 0/140 rejections) |
| 13 | Maro, XL algebraic attack (Engineering Bulletin of the Don, 2015) | 1 | algebraic | — | 1 round only | algebraic immunity 3, ≥ 441 equations | standard | V (page); agrees with A (441 cubic relations) |
| 14 | Alekseev–Goncharenko–Marshalko, CTCrypt 2018 | 3 | related key | 2¹² related keys | key recovery | uses same LSX in cipher and schedule | **key schedule cut to 2 of 8 rounds** | S |
| 15 | Kiryukhin, related-key, CTCrypt 2019 ([ePrint 2019/1249](https://eprint.iacr.org/2019/1249)) | 5 | related key, integral | 2¹⁶ keys / 2³² / 2³⁰ | key recovery, verified in practice | no | **key schedule cut to 2 of 8 rounds** | V (also MVK 11(2), 2020, 53–67) |
| 16 | Ishchukova–Krasovsky–Polovko, Modern High Technologies 2018 ([page](https://top-technologies.ru/ru/article/view?id=36996)) | 5–6 | related key | see paper | key recovery only with broken/reduced schedule; the standard 10-round form was "absolutely resistant" | no | modified | V (page) |
| 17 | Burov–Pogorelov, MVK 8(2) 2017 | — | invariant / weak keys | — | method does **not** apply to Kuznyechik, even with other constants [IMMS25] | L reducibility | — | S |
| 18 | Fomin, CTCrypt 2021 and RusCrypto 2021 ("On the impossibility of an invariant attack on Kuznyechik"; nonlinear invariants of a special form) | — | invariant subsets built from the decompositions of π | — | π maps some 4-dim affine cosets to cosets (TU structure), but by computer enumeration no such pair propagates through the round function: a generalised invariant attack is impossible | uses π's decompositions | standard | V (CTCrypt 2021 pre-proceedings, pp. 150–160) |
| 19 | Davydov 2023, invariant subspaces of circulant and recursive matrices | — | invariant subspaces | — | none of the studied type for Kuznyechik | L | — | S |
| 20 | AlTawy–Duman–Youssef, fault analysis ([ePrint 2015/347](https://eprint.iacr.org/2015/347)) | implementation | faults in rounds 7–8 | two faulty pairs | key recovery | — | out of scope | S |

**State of the art (single key, standard cipher).** 7 of 9 rounds, with the full
codebook 2¹²⁸ and about 2¹⁴⁸–2¹⁵⁵ time, by integral/multiset methods (#3, #4).
These attacks use only the algebraic degree of π. The 6-round attack in #3
(2¹²⁰ / 2¹⁴⁶·⁵ / 2¹³²) is cheaper than the MITM attack in #2. **No published
attack on the standard cipher uses the TKlog structure beyond 2 rounds.** The
only full-round claim, #12, is a statistical distinguisher on a variant without
pre-whitening.

## 2. Work on the structure of π and on trapdoors

| Work | Claim | Mark |
|---|---|---|
| Biryukov–Perrin–Udovenko, EUROCRYPT 2016 ([ePrint 2016/071](https://eprint.iacr.org/2016/071)) | TU decomposition; π is not random | V |
| Perrin–Udovenko, ToSC 2016(2) ([ToSC](https://tosc.iacr.org/index.php/ToSC/article/view/567)) | second, exponential/log-based decomposition; link to the BelT S-box | V (abstract) |
| Perrin, ToSC 2019(1) ([ePrint 2019/092](https://eprint.iacr.org/2019/092)) | TKlog; multiplicative cosets of GF(16)* → additive cosets. **§5.3**: Kuznyechik "seems to be in the second situation". Its L is over 0x1C3, not aligned with π's field, which prevents coset propagation through L. **Streebog** is neither case: its L is a matrix over the *same* field 0x11D. *Open Problem 1*: can π's partitions be used to attack Streebog? No attack found. | V (PDF, §5.2–5.3) |
| Perrin, FAQ on π ([page](https://who.paris.inria.fr/Leo.Perrin/pi.html)) | "I have not found an attack leveraging these properties" | V (earlier stages) |
| "Decomposing Linear Layers" ([ePrint 2022/1159](https://eprint.iacr.org/2022/1159)) | Streebog's linear layer is a Cauchy matrix; no attack from the π structure is known | S |
| Bannier–Bodin–Filiol ([ePrint 2016/493](https://eprint.iacr.org/2016/493)); BEA-1 (2017) | partition-based trapdoor ciphers: requires *additive* coset partitions preserved by S **and** L | S; the class is excluded for Kuznyechik in A and G3 |
| [IMMS25] designers' side, RusCrypto 2025 ([slides](https://ruscrypto.ru/resource/archive/rc2025/files/01_ivanov_marchalko_matykhin_shishkin.pdf)) | the decompositions of π "did not lead to new cryptanalytic methods or to improvements of known ones"; "no cryptographic weaknesses found" | V (slides) |
| ISO/IEC 18033-3 | the Kuznyechik amendment was dropped; Amendment 1:2021 added only SM4 | S (Perrin's standards page, draft DAM 2) |

## 3. Coverage map: literature against this project

| Direction | Known in literature | Done in this project (status) | What remains |
|---|---|---|---|
| **Differential (XOR)** | 2-round MEDP exact (#5, #6); 3-round characteristic 2⁻¹⁰⁸ (#7); ID 3 rounds (#8) | MDS bound 17 per two rounds re-derived in G1 (**M**, weight model). No own MEDP/clustering. | Differentials (clustering) at ≥ 3 rounds: no published bound found. Whether π's MEDP is atypical vs controls: **N** |
| **Extended / c-differential** | #11, #12 | R3 tables (**E**, exact); R4 2-round attack (**E**, 21/21 keys); R5/R6/F single characteristics 2–4 rounds vs 4000+ controls, fair attacker KT* (**E/H**, product model) | Clustering of c-differentials at 3–4 rounds (**N**); **verification of the 9-round no-whitening distinguisher #12 (N)**; 3-round extension of the exact §6 channel (**N**) |
| **Boomerang / BCT** | nothing Kuznyechik-specific found | **N** | BCT/boomerang uniformity of π vs controls, including hidden-field variants; 3–5-round boomerang bounds |
| **Differential-linear** | only mentioned as future work in #12 | **N** | DLCT of π vs controls; DL distinguishers at 3–5 rounds |
| **Linear / correlation** | 2-round MELP exact (#5) | C2 argument: the LAT is defined over F₂ and does not depend on the field representation (**M**); π and affine copies share the LAT (**E**, R5) | MELP/hull of π vs random controls at ≥ 2 rounds (**N**); zero-correlation (**N**, nothing published) |
| **Integral / division / degree** | best attacks (#3, #4, #10): 4-round property, 7-round attack | not studied; deg π = 7 (generic) implicitly in A (**E**) | Whether π's bit-level division trails differ from random S-boxes (**N**); TKlog-aware multisets: inputs on multiplicative cosets (**N**; argument below) |
| **Algebraic** | XL on 1 round (#13) | A: no relations of degree ≤ 2, 441 cubic relations (generic), dense polynomials over T and K (**E**); C3 argument about log(x ⊕ k) (**H**, qualitative) | Formal statement for systems over T (**N**); SAT/Gröbner experiments are not promising, low priority |
| **MITM / structural** | 5–6 rounds (#1, #2), exact L coefficients | not studied (**N**) | Low priority: these attacks do not depend on π |
| **Invariants / partitions / weak keys** | #17–#19: none for Kuznyechik | A: coset partitions invariant under all keys (**M**), nonlinear invariants of degree ≤ 2 for S (**E**); G3: product-form subspaces for any key (**M**) | Non-product subspaces; invariants of degree > 2 combining several S-boxes (**N**; partly covered by #18, S) |
| **Related key** | 3–5 rounds, only with a 2-round key schedule (#14–#16) | G1 truncated trails for the full schedule (**M** for the weight model, **H** for probabilities); G2/G2b classification of block-monomial linear key relations (**M**) plus the S-box test (**E**) | Related-key differentials with clustering, related-key boomerang (**N**) |
| **TKlog-specific** | #11, #12; Perrin's Open Problem 1 (Streebog) | R1–R2 (**E**); R3–R6, F (**E**); C (**H**); G2: no multiplicative self-similarity even over T (**E**) | Multiplicative-coset multisets (**N**); Streebog: Perrin's Open Problem 1 answered within the known-key coset-propagation model, exactly 2 of 12 rounds (H1, **M/E**) |

### Notes on project items that duplicate published work

- **Reproduced published results.** These repeat #11: TKlog (BPU16, Perrin 2019),
  the extended-differential tables, the 2-round key recovery and the
  characteristic values. Also, the 441 cubic relations of π match the "≥ 441
  equations" in #13.
- **Likely new in this project.** We know of no publication for the following:
  - controls for #11 against 4000+ random S-boxes and affine copies (R5, R6);
  - the fair hidden-field attacker KT* and its correction (F);
  - the replacement of L by random Cauchy/BCH layers (F);
  - the BCH design-freedom count for L (B);
  - the related-key truncated bound with the *full* key schedule (G1);
  - the classification of block-monomial key relations compatible with L
    (G2/G2b);
  - the cross-ratio proof for product subspaces (G3).

  This is a statement about what we found, not a claim of priority. The
  Russian-language invariant-attack papers (#18, #19) may contain similar
  arguments and were not read in full.

### A first argument on TKlog-aware multisets (to be checked in I)

π maps a multiplicative coset of GF(16)* to an additive coset of GF(16) minus
one point. Inside the cipher the S-box input is x ⊕ k with an unknown k. An
attacker can only hit a multiplicative coset in round 1 after guessing the key
byte. But after guessing the key byte, *any* set of 16 outputs can already be
chosen through π⁻¹, as BKP16 do. So the TKlog adds nothing in round 1. In later
rounds, key addition destroys multiplicative cosets. This is a heuristic
argument; I4 should make it precise with a small experiment.

## 4. Recommended directions for stage I (in order)

1. **I1: independent check of the only full-round claim, #12** (truncated inner
   c-differential, 9 rounds without pre-whitening, about 2³³ pairs).
   - It is cheap at 2³³–2³⁴.
   - Without whitening, round 1 is keyless, so this is effectively 8 keyed
     rounds.
   - A real bias at that cost would contradict all known bounds, so either
     outcome is informative.
   - Run it with random S-box and affine-copy controls, the *same* statistical
     pipeline, an explicit multiple-testing correction, and then with the
     standard pre-whitening.
   - R7 was skipped earlier; this closes it.
2. **I2: boomerang and differential-linear** (not in the literature for
   Kuznyechik).
   - BCT, DLCT and their hidden-field versions (multiplier on one side) for π
     against R and A controls.
   - Then the best sandwich distinguishers at 3–5 rounds, with probability
     bounds.
   - TKlog anomalies in the DDT do not transfer automatically to the BCT or
     DLCT; this is where unexplored S-box-specific behaviour could hide.
3. **I3: clustering.** Differentials, not trails, at 3–4 rounds, for c = 01 and
   the structural c (02/e1), against controls. Target the open limitation of R6
   and G1. Use Kiryukhin's 2-round exact method (#5, #6) as the reference to
   reproduce first.
4. **I4: integral / division property of π against controls.** Does π's ANF give
   longer or shorter bit-based division trails than random S-boxes of degree 7?
   The best attacks (#3, #4, #10) are integral, so this is where an S-box-specific
   advantage would matter most. A MILP/SAT solver is needed; check availability
   first. Also turn the multiset argument above into a checked statement.
5. **I5 (practical assessment, only if I1–I4 find something).** Turn any surviving
   property into data, time and memory estimates and compare with #3/#4 under
   the same model.

Out of scope for I: MITM refinements (#1, #2), which are independent of π;
implementation attacks; Streebog (stage H, starting from Perrin's Open
Problem 1 and the 0x11D-field Cauchy layer).

**Stop rule for I.** If I1–I4 find no property that beats the controls *and*
reaches beyond 3 rounds of the standard cipher, then stage I ends with the
limited conclusion: within the studied classes, no sign of a trapdoor that is
exploitable against the standard cipher.

## References not already in REPORT.md

- [IMMS25] A.V. Ivanov, D.V. Matyukhin, G.B. Marshalko, V.A. Shishkin. «Огонь, вода и медные трубы: 10 лет стандартизации «Кузнечика»». RusCrypto 2025, [slides](https://ruscrypto.ru/resource/archive/rc2025/files/01_ivanov_marchalko_matykhin_shishkin.pdf).
- R. AlTawy, A.M. Youssef. A Meet in the Middle Attack on Reduced Round Kuznyechik. IEICE Trans. 2015, [ePrint 2015/096](https://eprint.iacr.org/2015/096).
- M. Tolba, A.M. Youssef. Improved Meet-in-the-Middle Attacks on Reduced Round Kuznyechik. ICISC 2017, [doi:10.1007/978-3-319-78556-1_2](https://doi.org/10.1007/978-3-319-78556-1_2).
- A. Biryukov, D. Khovratovich, L. Perrin. Multiset-Algebraic Cryptanalysis of Reduced Kuznyechik, Khazad, and secret SPNs. ToSC 2016(2), [doi:10.13154/tosc.v2016.i2.226-247](https://doi.org/10.13154/tosc.v2016.i2.226-247).
- O. Dunkelman et al. Partial Sums Meet FFT: Improved Attack on 6-Round AES. [ePrint 2023/1659](https://eprint.iacr.org/2023/1659).
- V. Kiryukhin. Exact maximum expected differential and linear probability for 2-round Kuznyechik. CTCrypt 2018, [ePrint 2018/1085](https://eprint.iacr.org/2018/1085).
- V. Kiryukhin. An algorithm for bounding non-minimum weight differentials in 2-round LSX-ciphers. CTCrypt 2020, [ePrint 2020/1208](https://eprint.iacr.org/2020/1208).
- V. Kiryukhin. Related-key Attack on 5-Round Kuznyechik. CTCrypt 2019, [ePrint 2019/1249](https://eprint.iacr.org/2019/1249).
- E. Alekseev, K. Goncharenko, G. Marshalko. Provably secure counter mode with related key-based internal re-keying. CTCrypt 2018, [slides](https://ctcrypt.ru/files/files/2018/22_Goncharenko.pdf).
- E.A. Ishchukova, E.A. Tolomanenko, L.K. Babenko. Differential analysis of 3 round Kuznyechik. SIN 2017, [doi:10.1145/3136825.3136880](https://doi.org/10.1145/3136825.3136880).
- E.A. Ishchukova, A.V. Krasovsky, I.Yu. Polovko. Анализ шифра «Кузнечик» методом связанных ключей. Современные наукоёмкие технологии, 2018, № 5, [page](https://top-technologies.ru/ru/article/view?id=36996).
- X. Shen, G. Liu, B. Sun, C. Li. Impossible Differentials of SPN Ciphers. Inscrypt 2016, [doi:10.1007/978-3-319-54705-3_4](https://doi.org/10.1007/978-3-319-54705-3_4).
- M. ElSheikh, A.M. Youssef. On MILP-based Automatic Search for Bit-Based Division Property for Ciphers with (large) Linear Layers. ACISP 2021, [ePrint 2021/643](https://eprint.iacr.org/2021/643).
- P. Stanica, R. Dutta, B. Mandal. Extended c-differential distinguishers of full 9 and reduced-round Kuznyechik cipher, no pre-whitening. [ePrint 2025/1238](https://eprint.iacr.org/2025/1238).
- E.A. Maro. Реализация алгебраической атаки на шифры ГОСТ Р 34.12-2015. Инженерный вестник Дона, 2015, [page](https://cyberleninka.ru/article/n/realizatsiya-algebraicheskoy-ataki-na-shifry-gost-r-34-12-2015).
- D.A. Burov, B.A. Pogorelov. The influence of linear mapping reducibility on the choice of round constants. Матем. вопр. криптогр. 8(2), 2017.
- D.B. Fomin. On the impossibility of an invariant attack on Kuznyechik. CTCrypt 2021; «Стойкость алгоритма Кузнечик к обобщенной инвариантной атаке», RusCrypto 2021.
- R. AlTawy, O. Duman, A.M. Youssef. Fault Analysis of Kuznyechik. [ePrint 2015/347](https://eprint.iacr.org/2015/347).
- L. Perrin, A. Udovenko. Exponential S-Boxes: a Link Between the S-Boxes of BelT and Kuznyechik/Streebog. ToSC 2016(2), [ToSC](https://tosc.iacr.org/index.php/ToSC/article/view/567).
- A. Bannier, N. Bodin, E. Filiol. Partition-Based Trapdoor Ciphers. [ePrint 2016/493](https://eprint.iacr.org/2016/493).
- Decomposing Linear Layers. [ePrint 2022/1159](https://eprint.iacr.org/2022/1159).
