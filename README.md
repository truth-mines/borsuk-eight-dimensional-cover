# An 86-part Borsuk cover in eight dimensions

Exact rational verification scripts for the following theorem.

**Theorem.** Every bounded subset of $\mathbb{R}^8$ of positive diameter $D$ can be partitioned into at most $86$ subsets, each of squared diameter at most $(599{,}677 / 600{,}000)\,D^2$. In particular, the eight-dimensional Borsuk number satisfies $b(8) \le 86$ and the $86$-part diameter constant satisfies $d_{8, 86} \le \sqrt{599{,}677 / 600{,}000} < 0.999731$.

This improves Alexander Tolmachev's November 2026 bound $b(8) \le 89$ (`arXiv:2611.16775`) and Marek Lassak's 1982 bound $b(8) \le 129$.

## Construction summary

1. **Reduction to Lassak's lens.** Scale any bounded set of positive diameter to diameter $1$ and take its closure. By Jung's theorem in $\mathbb{R}^8$, its smallest enclosing ball has radius $r \le R = 2/3$. Enlarging that ball to radius $R$ while keeping a contact point on the boundary places the set inside the lens
   $$L = B(0, R) \cap B(R e_8, 1).$$
2. **Two-layer split at $t = 81/200$.** Write points as $x = (\xi u, z)$ with $u \in S^6$, $\xi \ge 0$, and $z \in \mathbb{R}$.
   - **Upper layer ($z \ge 81/200$, $8$ pieces):** Partition horizontal directions by the $8$ normal cones of a centered regular simplex in $\mathbb{R}^7$. The positive definite metric $S = (2/9)(I + 7 s_i s_i^{\mathsf{T}})$ gives $u \cdot v \ge -7/9$ in each cone and squared diameter at most $100{,}951 / 101{,}250 \approx 0.997047$.
   - **Lower layer ($z \le 81/200$, $78$ pieces):** Partition horizontal directions by the $78$ normal cones of $\{\pm (59/25) e_i\}_{i=1}^7 \cup H_7$ (the $14$ weighted coordinate vectors and $64$ even-parity sign vectors of Tolmachev's Proposition 5.2). Exact vertex enumeration on two clipped $6$-simplices ($12$ coordinate-region vertices and $15$ half-cube vertices across all $225$ ordered pairs under $T = (1 - \mu)I + (2\mu/7)J$) proves $u \cdot v \ge -\mu = -61/1{,}000$ in every cone. This yields squared diameter at most $1{,}061 / 1{,}125 \approx 0.943111$ for same-sign heights and at most $599{,}677 / 600{,}000 \approx 0.999462$ for opposite-sign heights.

| Layer and height regime | Pieces | Lower bound on $u \cdot v$ | Certified squared diameter | Decimal |
| :--- | ---: | ---: | ---: | ---: |
| Lower ($z \le 81/200$), same sign ($zw \ge 0$) | 78 | $-61/1{,}000$ | $1{,}061 / 1{,}125$ | 0.943111 |
| Lower ($z \le 81/200$), opposite sign ($zw < 0$) | 78 | $-61/1{,}000$ | $599{,}677 / 600{,}000$ | 0.999462 |
| Upper ($z \ge 81/200$) | 8 | $-7/9$ | $100{,}951 / 101{,}250$ | 0.997047 |

## Reproducing the verification

Both scripts require only Python 3.10 or newer with no third-party packages. Run them from the repository root:

```bash
sha256sum -c SHA256SUMS
python3 -I -O -B verify.py
python3 -I -O -B independent.py
```

Expected output from `verify.py`:

```text
Axis section: 12 vertices, squared norm at most 1331/625
Half-cube section: 15 vertices, minimum modified product 22613/17500000
Squared diameter bounds: 1061/1125, 599677/600000, 100951/101250
86 parts. Six negative controls rejected.
```

Expected summary from `independent.py`:

```text
61 checks, 15 negative controls, 0 failures
VERDICT: ACCEPT
```

## Repository contents

- `verify.py`: Primary exact rational verifier using `fractions.Fraction`. Enumerates both clipped $6$-simplices, checks all $225$ bilinear vertex pairs, checks all three squared-diameter bounds, confirms $86$ parts, and rejects six broken parameter variants with explicit `ValueError` checks active under `-O`.
- `independent.py`: Independently implemented checker written directly from the geometric parameters without reading `verify.py`. Executes $61$ positive checks (including Tolmachev's Proposition 5.2 constants $\eta_A = 81/1{,}331$ and $\eta_H = 255/4{,}234$, explicit extremal direction pairs, exact tangent and sharp meridian bounds, Tolmachev's negative single-cap discriminant $D(8; 81, 1331) = -1{,}360{,}224$, and seeded numerical searches) and catches $15$ broken variants.
- `SHA256SUMS`: SHA-256 digests for `verify.py` and `independent.py`.
- `.github/workflows/verify.yml`: Continuous integration workflow running checksum verification and both checkers on Python 3.12.
- `.zenodo.json` and `CITATION.cff`: Archival and citation metadata.
- `LICENSE`: MIT License.

## Verification scope

The theorem is established by a self-contained finite proof with exact rational verification in `verify.py` (using only `fractions.Fraction`).
The seeded floating-point searches in `independent.py` provide supplementary corroboration outside the proof trust base.
This result is not formalized in Lean or another interactive proof assistant.

## License

MIT License. Copyright (c) 2026 Toru Tanaka.
