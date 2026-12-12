# AES-GCM GHASH (`GF(2^128)`), RFC 8452 POLYVAL, and `GF(2^64)` Zero-NOT Boolean Circuits at `AD = 1` (`744` ANDs for `GF(2^128)`, `360` ANDs for `GF(2^64)`)

Ten verified, zero-NOT, zero-dead-gate straight-line Boolean circuits over `{AND, XOR}` implementing binary Galois field arithmetic for **AES-GCM `GHASH`** (`GF(2^128)` mod `x^128 + x^7 + x^2 + x + 1`, in both standard polynomial order and exact NIST SP 800-38D bit-reflected order), **RFC 8452 AES-GCM-SIV `POLYVAL`** (`a * b * x^(-128)` mod `x^128 + x^127 + x^126 + x^121 + 1`), and **`GF(2^64)`** (`x^64 + x^4 + x^3 + x + 1`).

## Headline Results (AND-Depth `AD = 1` & Exact Algebraic Proof Over All $2^{256}$ Pairs)

- **`GF(2^128)` `AES-GCM GHASH` & `POLYVAL` multiplication (`744` AND gates at `AD = 1`):**
  - Constructed via an explicit `GF(2)`-linear field isomorphism `GF(2^128) === GF(2^8)[W] / (Q_16(W))`, a `31`-point Lagrange interpolation over `GF(2^8)`, and a `24`-AND `AD = 1` CRT/Toom multiplier for `GF(2^8) === GF(4)[Y] / (P_4(Y))` (`31 * 24 = 744` AND gates, factored 3-stage Paar-optimized XOR layers = `31,984–31,987` total gates, `0` NOT gates).
  - **`5.23x` fewer AND gates** than the public `ghash_base.slp` circuit in `Swapnil-jain/gf2m-circuits` (`3,888` AND / `11,972` total / `GD = 20`, which optimizes total `AND+XOR` gates rather than `#AND`), **`2.94x` fewer AND gates** than 7-level binary Karatsuba (`2,187` ANDs), and **`22.02x` fewer AND gates** than schoolbook (`16,384` ANDs).
  - Includes exact **NIST SP 800-38D** bit-reflected `ghash_mul_nist_min_and` (`744` AND) and **RFC 8452** `polyval_mul_min_and` (`744` AND, folding `x^(-128)` into the output linear map at zero extra ANDs).
- **`GF(2^128)` overlap-free Karatsuba (`2,187` AND, `13,774` total gates, `AD = 1`, `GD = 21`):** Compact total-gate Pareto point (`1.78x` fewer ANDs than `ghash_base.slp`).
- **`GF(2^64)` multiplication (`360` AND gates at `AD = 1`):** `15 * 24 = 360` AND gates (`7,940` total) — **`3.60x` fewer AND gates** than Bernstein's `bbe251/64.gz` (`1,296` AND / `3,682` total) and **`2.03x` fewer** than 6-level Karatsuba (`729` AND / `4,516` total).
- **`GF(2^128)` & `GF(2^64)` squaring (`0` AND gates, `AD = 0`, `GD = 3`):** Pure linear Frobenius maps (`198` XORs for `GF(2^128)`, `96` XORs for `GF(2^64)`).
- **`GF(2^128)` & `GF(2^64)` multiplicative inversion (`x^(2^m - 2)`, `0 -> 0`):** Tower-internal optimal Itoh-Tsujii addition chains (`10` mults = **`7,440` AND, `AD = 10`** for `GF(2^128)`; `8` mults = **`2,880` AND, `AD = 8`** for `GF(2^64)`).

## Complete Circuit Table

All metrics below are computed directly from `circuits/index.json` (`0` NOT gates, `0` XNOR gates, and `0` dead gates in every circuit):

| Circuit | I/O Bits | `#AND` | `AD` | Total Gates | `GD` | Comparison / Notes | Verification |
| --- | :---: | ---: | ---: | ---: | ---: | --- | --- |
| `ghash_mul_std_min_and` | `256 -> 128` | **`744`** | **`1`** | `31,987` | `38` | `5.23x` fewer ANDs vs `ghash_base.slp` (`3,888`A) | EXACT ALGEBRAIC PROOF (all 2^256 pairs via 16,384 bilinear basis) |
| `ghash_mul_nist_min_and` | `256 -> 128` | **`744`** | **`1`** | `31,987` | `38` | `5.23x` fewer ANDs vs `ghash_base.slp` (`3,888`A) | EXACT ALGEBRAIC PROOF (all 2^256 pairs via 16,384 bilinear basis) |
| `polyval_mul_min_and` | `256 -> 128` | **`744`** | **`1`** | `31,984` | `38` | `5.23x` vs `ghash_base` (`3,888`A) | EXACT ALGEBRAIC PROOF (all 2^256 pairs via 16,384 bilinear basis) |
| `ghash_mul_karatsuba` | `256 -> 128` | **`2,187`** | **`1`** | `13,774` | `21` | `1.78x` fewer ANDs vs `ghash_base.slp` (`3,888`A) | EXACT ALGEBRAIC PROOF (all 2^256 pairs via 16,384 bilinear basis) |
| `ghash_sqr` | `128 -> 128` | **`0`** | **`0`** | `198` | `3` | Pure linear Frobenius (`0` AND) | EXACT ALGEBRAIC PROOF (all 2^128 inputs via 128 linear basis) |
| `ghash_inv_min_and` | `128 -> 128` | **`7,440`** | **`10`** | `267,053` | `306` | 10x `744`-AND tower Itoh-Tsujii (`AD=10`) | 518 vecs (including 0->0 + 10-mult tower Itoh-Tsujii) |
| `gf264_mul_min_and` | `128 -> 64` | **`360`** | **`1`** | `7,940` | `35` | `3.60x` fewer ANDs vs Bernstein `bbe251/64` (`1,296`A) | EXACT ALGEBRAIC PROOF (all 2^128 pairs via 4,096 bilinear basis) |
| `gf264_mul_karatsuba` | `128 -> 64` | **`729`** | **`1`** | `4,516` | `18` | `1.78x` fewer ANDs vs Bernstein `bbe251/64` (`1,296`A) | EXACT ALGEBRAIC PROOF (all 2^128 pairs via 4,096 bilinear basis) |
| `gf264_sqr` | `64 -> 64` | **`0`** | **`0`** | `96` | `3` | Pure linear Frobenius (`0` AND) | EXACT ALGEBRAIC PROOF (all 2^64 inputs via 64 linear basis) |
| `gf264_inv_min_and` | `64 -> 64` | **`2,880`** | **`8`** | `50,819` | `233` | 8x `360`-AND tower Itoh-Tsujii (`AD=8`) | 518 vecs (including 0->0 + 8-mult tower Itoh-Tsujii) |

> **Trade-off note:** In Free-XOR MPC, garbled circuits, and FHE, `#AND` and `AD` dominate communication/noise cost (`744` ANDs at `AD = 1` vs `3,888` ANDs in `ghash_base.slp`). When total gate count (`AND + XOR`) is the sole metric, `ghash_base.slp` (`11,972` total) and Bernstein's `bbe251` (`11,486` unreduced / `3,682` for 64b) remain smaller in total XOR count; both `#AND`-minimal Lagrange-tower (`744`A / `360`A) and compact Karatsuba (`2,187`A / `729`A) Pareto profiles are included here.

## Exact Algebraic Proof Over All $2^{256}$ Input Pairs

Because every `AD = 1` multiplier uses strictly `AND` and `XOR` gates with every `AND` multiplying one `a`-only linear wire by one `b`-only linear wire, every output bit is structurally guaranteed to be a pure bilinear form `B_k(a, b)` over `GF(2)`. A bilinear form over `GF(2)^m x GF(2)^m` is uniquely determined by its `m^2` basis evaluations `(e_i, e_j)` (`16,384` pairs for `GF(2^128)`, `4,096` pairs for `GF(2^64)`). Checking both the structural bilinearity invariant and all `m^2` basis pairs in `verify_ghash_gf2128.py` constitutes an **exact mathematical proof over all $2^{256}$ (and $2^{128}$) input pairs**.

## Constructions and Attribution

> **Scope and attribution note:** Submultiplicative bilinear complexity bounds for finite-field multiplication over `GF(2)` via tower/Lagrange/CRT interpolation (`mu_2(8) = 24` over `GF(4)`, `mu_2(128) <= 31 * 24 = 744`, `mu_2(64) <= 15 * 24 = 360`) are classical results in algebraic complexity theory (Winograd 1977; Chudnovsky & Chudnovsky 1988; Ballet 1999; Cenk & Hasan 2010), and smaller asymptotic/algebraic-geometry bounds exist theoretically via higher-genus curves without public netlists. This release instantiates the Lagrange-tower construction, overlap-free binary Karatsuba, Paar CSE linear synthesis (1997), and optimal Itoh-Tsujii inversion chains (1988) as concrete, standalone, algebraically proven `{AND, XOR}` netlists for NIST SP 800-38D `GHASH`, RFC 8452 `POLYVAL`, and `GF(2^64)`.

## Verification

```bash
python3 verify_ghash_gf2128.py
sha256sum -c SHA256SUMS
```

## References

- NIST, *Recommendation for Block Cipher Modes of Operation: Galois/Counter Mode (GCM) and GMAC*, SP 800-38D, 2007.
- S. Gueron, A. Langley, and Y. Lindell, *AES-GCM-SIV: Nonce Misuse-Resistant Authenticated Encryption*, RFC 8452, 2019 (`POLYVAL`).
- S. Winograd (1977); D. V. Chudnovsky & G. V. Chudnovsky, *Algebraic Complexities and Algebraic Curves over Finite Fields*, J. Complexity 4(4):285–316, 1988; S. Ballet (1999).
- T. Itoh and S. Tsujii, *A Fast Algorithm for Computing Multiplicative Inverses in GF(2^m) Using Normal Bases*, Information and Computation 78(3):171–177, 1988.
- D. J. Bernstein, *Batch Binary Edwards* (`bbe251`), CRYPTO 2009; M. Cenk & M. A. Hasan (IEEE TC 2010); C. Paar (1997).
- S. Jain, `Swapnil-jain/gf2m-circuits` (`ghash_base.slp`, `M128.slp`), [https://github.com/Swapnil-jain/gf2m-circuits](https://github.com/Swapnil-jain/gf2m-circuits).

## License

MIT License — see [LICENSE](LICENSE).
