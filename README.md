# A Machine-Certified Degree-2,419 Counterexample to Smale's Mean Value Conjecture

[![Exact Machine Certification (pandroots 0.31.0)](https://github.com/ivan-fr/smale-deg2419/actions/workflows/ci.yml/badge.svg)](https://github.com/ivan-fr/smale-deg2419/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24583377.svg)](https://doi.org/10.5281/zenodo.24583377)

**Author:** Ivan Besevic (ESIEE-IT, France — `ivan.besevic@edu.esiee-it.fr`, ORCID: [`0009-0004-4124-1465`](https://orcid.org/0009-0004-4124-1465))

## Certified Theorem

Let $P(z) = \sum_{k=0}^{2419} c_k z^k \in \mathbb{Z}[i][z]$ be the explicit Gaussian-integer polynomial archived in [`data/champion_deg2419.gpoly`](data/champion_deg2419.gpoly) (SHA-256: `c00f4bf4fafd20c00789f83e9f53526182706affec493ae6d752e73d25edc648`, $c_{2419} \neq 0$, max coefficient bit-length $1{,}222$, leading coefficient bit-length $786$), and let
$$a = \frac{19069 - 11166\,i}{2^{15}} \in \mathbb{Q}(i)$$
be the exact 15-bit dyadic anchor. Define the normalized polynomial
$$p(u) = \frac{P(u + a) - P(a)}{P'(a)} \in \mathbb{Q}(i)[u], \qquad \deg(p) = 2{,}419, \quad p(0) = 0, \quad p'(0) = 1.$$

Then **all $2{,}418$ critical points** $\zeta_1, \dots, \zeta_{2418} \in \mathbb{C}$ of $p$ are simple, lie strictly inside $|c_j| < 0.95$ (outermost $|c_j| \approx 0.93324$), and satisfy the unconditionally certified global enclosure
$$\min_{p'(\zeta) = 0} \left|\frac{p(\zeta)}{\zeta}\right| = \min_{P'(c) = 0} \left|\frac{P(c) - P(a)}{(c - a)\, P'(a)}\right| \in \bigl[\,1.0000076862557887941186081,\;\; 1.0000076862557887941186082\,\bigr] > 1.$$

By standard leading-term perturbation ($\varepsilon u^n$ for sufficiently small $\varepsilon > 0$), explicit counterexamples to Smale's Mean Value Conjecture ($K \le 1$) exist for **every degree $n \ge 2{,}419$**.

---

## Comparison with Previous World Records

| Metric | Adamczewski & Colbrook (Oct 2026, `arXiv:2610.36158`) | Besevic (Nov 24, 2026, `zenodo.24512942`) | Besevic (Nov 25, 2026, `zenodo.24531472`) | **This Work (Nov 27, 2026)** |
|---|---|---|---|---|
| **Exact Polynomial Degree $d$** | `29,984` | `7,299` | `2,799` | **`2,419`** (`-380` / `-13.6%` vs `2,799`; `3.02x` vs `7,299`; `12.40x` vs `29,984`) |
| **Certified Global $\min \lvert p(\zeta)/\zeta \rvert$** | `(1.00000049595801, ...04)` | `[1.00002719655422710959, ...60]` | `[1.0002520813917934477351916, ...17]` | **`[1.0000076862557887941186081, ...82]`** (`15.5x` margin of `29,984`) |
| **Exact Anchor $a \in \mathbb{Q}(i)$** | — | 53-bit dyadic | `(22901 - 11056*i) / 2^15` | **`(19069 - 11166*i) / 2^15`** (15-bit dyadic) |
| **Artifact Size (`.gpoly`)** | — | `7.6 MB` (`2,311` bits) | `1.3 MB` (`1,011` bits) | **`1.3 MB`** (`1,222` bits) |
| **Root Certification Engine** | — | Custom BigInt Rouché | [`pandroots 0.31.0`](https://crates.io/crates/pandroots) | **[`pandroots 0.31.0`](https://crates.io/crates/pandroots) (`certify_roots_exact`)** |
| **Total Verification Time** | — | `413.72 s` (10 cores) | `10.43 s` (10 cores) | **`8.95 s`** (10 cores: `7.23 s` `pandroots` + `1.69 s` Smale bounds) |

---

## Key Theoretical & Algorithmic Innovations

1. **Equalized-Degree Integral Invariant $J_{\mathrm{EQ}}(\Omega, a, b)$ & Elliptical Pac-Man Domain (`ellip85`):**
   We identify an explicit conformal boundary invariant predicting the post-equalization minimum polynomial degree ($d_{\mathrm{eq}} \approx 0.55\, J_{\mathrm{EQ}}$). Optimizing the domain geometry against $J_{\mathrm{EQ}}$ replaces the circular Pac-Man ($J_{\mathrm{EQ}} = 4{,}849.9$) with the elliptical Pac-Man `ellip85` ($r_x = 0.85, r_y = 1.0, h = 0.13, x_c = 0.23, \sigma = 5.0$), slashing $J_{\mathrm{EQ}}$ by **12.1%** to $4{,}264.8$.

2. **Harmonic-Measure-Equalized Szegő Outer-Factor Tilting:**
   Multiplying the flat Blaschke conformal target $(z - a)\,B(\Phi_{\mathrm{in}}(z))$ by an exact Hilbert-transform Szegő outer function $O(z) = \exp(h(\Phi_{\mathrm{in}}(z)))$ whose boundary modulus matches the slope-weighted inverse harmonic measure $|f'| / (|(z-a)f'(a)|\,|\Phi'_{\mathrm{ext}}|)$ eliminates the slot/outer-arc imbalance at initialization, enabling direct **cold-start** optimization at degree `2,419` without multi-stage bootstrap compression.

3. **Zero-Stall Preconditioned Envelope-Theorem L-BFGS with $C^1$ Critical-Point Repulsion:**
   Harmonic-measure diagonal preconditioning ($\gamma = 0.5$), an exact $C^1$ pairwise critical-point repulsion barrier ($r_{\mathrm{rep}} = 2.5 \times 10^{-4}$), and a leading-coefficient keeper ($|\sum \alpha_m| \ge 4 \times 10^{-4}$) eliminate root-collision and escaping-root stalls, converging cleanly with all $2{,}418$ critical points well separated ($\min_{i \neq j} |c_i - c_j| \approx 3.15 \times 10^{-4}$) inside $|z| \le 0.93324$.

---

## Certification Architecture (Zero Floating-Point Assumptions)

Every proof inequality in [`src/bin/certify_smale.rs`](src/bin/certify_smale.rs) executes strictly in exact arbitrary-precision integer arithmetic (`pandroots 0.31.0` + `num_bigint::BigInt`):

1. **Stage 1 — Exact Root Certification via [`pandroots 0.31.0`](https://crates.io/crates/pandroots):**
   - Forms the exact Gaussian-integer derivative $P'(z) = \sum_{k=1}^{2419} k c_k z^{k-1} \in \mathbb{Z}[i][z]$.
   - Calls `pandroots::certify_roots_exact` with `target_radius_bits = 986`.
   - Certifies all **2,418 / 2,418** critical points as simple roots inside pairwise-disjoint exact dyadic discs $D(z_j, r_j)$ with $r_j \le 2^{-986}$ at `1,152` fractional bits in **7.23 seconds** (`334.3 roots/s`).
   - By the Fundamental Theorem of Algebra, these 2,418 disjoint discs account for 100% of all critical points of $P$ in $\mathbb{C}$.

2. **Stage 2 — Exact BigInt Smale Ratio Enclosure:**
   - Directly embeds every `pandroots`-certified center $z_j$ with **zero rounding** at $F = 1{,}152$ fractional bits.
   - Verifies $|z_j| + r_j \le 95/100$ in exact integer arithmetic for all 2,418 discs.
   - Evaluates $P(a), P'(a)$, and $P(z_j)$ via rigorous fixed-point Horner with explicit ulp error tracking, combines with the exact global Lipschitz bound $|P(w) - P(z_j)| \le M_1(95/100)\, r_j$, and proves strictly $> 1$ for **2,418 / 2,418** discs in **1.69 seconds**.

3. **Independent 700-Digit Python `mpmath` Audit ([`verify_independent.py`](verify_independent.py)):**
   - Independently polishes the worst critical point (`root #1807` at `0.527549328562 - 0.140218857881i`), its 7 nearest neighbors, the 4 outermost critical points, and 8 strided boundary roots to 458–687 decimal digits.
   - Confirms `Smale = 1.000007686255788794118608122` (`|P'(z)|/|P'(a)| = 1.4e-680`), agreeing with all 25 certified digits from the Rust `pandroots` certifier.

---

## Reproducing the Proof

```bash
# 1. Run full 100% exact pandroots-0.31.0 machine certification (~9s on 10 cores)
cargo run --release --bin certify_smale

# 2. Optional: independent 700-digit Python mpmath verification
python3 verify_independent.py data/champion_deg2419.gpoly data/champion_deg2419.seeds 1807
```

## Artifact Checksums (SHA-256)

| File | Size | SHA-256 |
|---|---|---|
| `data/champion_deg2419.gpoly` | `1.3 MB` | `c00f4bf4fafd20c00789f83e9f53526182706affec493ae6d752e73d25edc648` |
| `data/champion_deg2419.seeds` | `111 KB` | `e6d90fd6c2c731c4073a63504096cf7be556eab47ba3fd6daaca91e7229f2731` |
| `paper/Smale_Degree_2419_Counterexample.pdf` | — | Preprint describing the Szegő-tilted elliptical construction and `pandroots 0.31.0` proof |

## License

MIT License. See [`LICENSE`](LICENSE).
