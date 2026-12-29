# Morita equivalence and noncyclotomic Turaev–Viro invariants

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 29 December 2026

[Paper](https://ghoulrabbit.github.io/turaev-viro-morita-equivalence/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/turaev-viro-morita-equivalence/) · [Version 1.0](https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v1.0)

[arch_bound.log](arch_bound.log) · [arch_bound.py](arch_bound.py) · [figure.log](figure.log) · [figure.py](figure.py) · [figure8.log](figure8.log) · [figure8.py](figure8.py) · [homologycheck.log](homologycheck.log) · [homologycheck.py](homologycheck.py) · [largeprime.log](largeprime.log) · [largeprime.py](largeprime.py) · [order15.log](order15.log) · [order15.py](order15.py) · [reconstruction.log](reconstruction.log) · [reconstruction.py](reconstruction.py) · [regular.log](regular.log) · [regular.py](regular.py) · [rows.json](rows.json) · [slopes.log](slopes.log) · [slopes.py](slopes.py) · [topology.log](topology.log) · [topology.py](topology.py) · [value.log](value.log) · [value.py](value.py)

## Reconstruction

Two spherical fusion categories over the complex numbers have equal numerical Turaev–Viro invariants on all closed oriented three-manifolds exactly when their underlying fusion categories are Morita equivalent. This also characterizes isomorphism of the unmarked oriented Turaev–Viro theories. In particular the invariant and this unmarked theory are independent of the choice of spherical structure.

Let e be a positive common multiple of the twist orders of the two centers. Two much smaller classes of test manifolds are complete, separately.

* One may use just hyperbolic boundaries of smooth rational homology four-balls whose only nonzero reduced integral homology is allowed in degree one and has the form (ℤ/e)ᵐ. The boundary volume may be required to exceed any prescribed bound.
* For any two distinct Morita classes, **in every sufficiently large genus** the normalized characters on the unmarked closed surface differ on a pseudo-Anosov element. Its mapping torus may be required to have arbitrarily large volume, first Betti number one and torsion in first homology killed by e². In general the torsion is essential.

For arbitrary complex modular categories, equality of the oriented Reshetikhin–Turaev partition functions is equivalent to ribbon equivalence after a possible change of braiding sign between odd objects of a ℤ/2-grading, with twists held fixed. Equivalence of the **projective mapping class group representations** on unmarked closed surfaces in any unbounded set of genera gives exactly the same classification. Neither lifts nor gluing maps are part of this input. For two unitary modular categories the parity ambiguity disappears.

The proof converts arbitrary surgery sums to traces on closed bundles in prescribed genera. A lantern relation fixes the scalar on each nonseparating twist. An interpolation from large genus to the torus recovers the square of the central charge. An odd first Betti number makes the remaining anomaly exponent even.

## A noncyclotomic number on one manifold

For each of three unitary untwisted Haagerup–Izumi categories of Q-system type over ℤ/15, the numerical Turaev–Viro invariants generate the splitting field of **X³ − 4X − 1**, with Galois group S₃. A single value on **−2/3435 surgery on the figure-eight knot** generates the whole field. Put d = (15 + √229)/2. With the three-sphere normalized to one, the three values are

**1 + 15(453 + 12x − 88x² − (13 + 156x + 80x²)/d)**

as x runs through the roots of X³ − 4X − 1. The three inputs have identical center modular data.

A single hyperbolic integral homology sphere bounding a smooth contractible four-manifold also suffices. So does a single hyperbolic surface bundle in each sufficiently large genus, with integral first homology ℤ when the genus is divisible by 3435. Both constructions allow arbitrarily large volume. These primitive-value assertions hold for both normalizations of the invariant.

## Questions and previous results

* [Fuchs, Galindo, Jaklitsch and Schweigert, Theorem 4.8 and Remark 4.10](https://arxiv.org/abs/2407.10018) proved invariance under pivotal Morita equivalence and discussed the numerical fields. The characterization above requires only ordinary categorical Morita equivalence and includes the converse. [Turaev and Virelizier, Theorems 11.1 and 11.2](https://arxiv.org/abs/1006.3501) identify Turaev–Viro invariants and theories with those of the center.
* [Lai and Feng](https://github.com/bryango/umtc-anyon-reconstruction/tree/5fc623d41bc3f2257c50a06a999eb1d9a3de3239) gave a reconstruction argument and a Lean formalization for unitary modular tensor categories from all closed oriented three-manifolds with specified topological inputs. We use their strategy of matching joint moments and realizing contractions by link tests. The treatment of arbitrary complex categories uses algebraic duals, closed general linear orbits, and a separate analysis of the sign ambiguity and its Witt obstruction.
* [Delaney and Tran, Question 5.1](https://arxiv.org/pdf/1806.02843#page=10) asks about completeness of framed link invariants. Here all simple-colored framed links with one simultaneous relabeling determine the ribbon category and realize that labeling. [Wen and Wen, Section V](https://arxiv.org/pdf/1908.10381#page=31) discuss higher-genus representations beyond the smallest Mignard–Schauenburg examples. The [finite-link obstruction](https://github.com/GhoulRabbit/modular-categories-finite-link-invariants/tree/9ef6fe2a00e522656a64003be0b50c1564833e6d) gives inequivalent unitary examples agreeing on every fixed finite list of links and every prescribed bounded range of genera. The threshold here depends on the pair.
* [Palcoux's opening paragraph](https://mathoverflow.net/questions/412349/non-cyclotomic-modular-fusion-categories) records R. Ng's question about cyclotomicity of numerical three-manifold invariants. [Gannon, Schopieray and Yadav](https://arxiv.org/abs/2609.25185) constructed the order-fifteen inputs and established their inequivalence. We exhibit noncyclotomic numerical values on closed manifolds themselves.

## Verification

Compile the self-contained source twice with XeLaTeX, Times New Roman and TeX Gyre Termes Math. The paper proves the reconstruction, the topological constructions and the field arguments. The finite programs below verify the indicated identities and test cases. They use Python 3.12 with NumPy 2.3.5, no network and the local files in this directory. Run from this directory with assertions enabled. For a low memory footprint run one program at a time.

### Arithmetic certificates used in the paper

```text
python order15.py
python figure8.py
python value.py
```

| Program | Checked calculation | Output |
| --- | --- | --- |
| [order15.py](order15.py) | Two relabelings, involution, special entries and 50,625 cubic equations in 48 integral coordinates after clearing denominators | [log](order15.log) |
| [figure8.py](figure8.py) | Four-crossing trace at six reductions modulo 55021, both normalizations, auxiliary inverse and dimension checks, and sampled braid tests | [log](figure8.log) |
| [value.py](value.py) | Characteristic polynomials, strict norm bound and 24 reductions over four primes for the exact closed formula | [log](value.log) |

### Independent checks

Run each as `python filename.py`. The last computation is slower and optional. Its recorded run is included so that the intermediate numbers can also be checked separately.

| Program | Scope | Output |
| --- | --- | --- |
| [regular.py](regular.py) | Companion matrices, all eight units modulo 15, the three lower-degree relations, the full cubic system and 38 characteristic polynomials | [log](regular.log) |
| [figure.py](figure.py) | Right-associated basis, Gauss–Jordan inverses, six choices of total noninvertible output and a direct sum over invertible outputs | [log](figure.log) |
| [slopes.py](slopes.py) | Surgery color selector for the chain (0,1718,2), on 228 labels in 1,824 rational coordinates each | [log](slopes.log) |
| [reconstruction.py](reconstruction.py) | A multiplicity-two channel of A₄, 242 nondegenerate elementary abelian forms and 467,200 paired surgery comparisons | [log](reconstruction.log) |
| [homologycheck.py](homologycheck.py) | Independent Smith forms of 96 full surgery matrices and 3,451 genus residues including all classes modulo 3435 | [log](homologycheck.log) |
| [topology.py](topology.py) | Coefficient tables against the source, 288 integral matrix congruences, 3,650 entries of the torus identity and the six trace pairs in the archived prime-power run | [log](topology.log) |
| [arch_bound.py](arch_bound.py) | Outward-rounded interval estimates for the negative embeddings and an auxiliary norm comparison for the prime-power route | [log](arch_bound.log) |
| [largeprime.py](largeprime.py) | Independent high-precision computation modulo 55021⁶, using lifted roots and Python integer matrix entries | [log](largeprime.log) |

## Search terms

Turaev–Viro invariants and Morita equivalence, independence of spherical structure, complete invariants by colored links, reconstruction of nonunitary modular categories, projective mapping class group representations, higher genus, mapping tori, numerical cyclotomicity, Haagerup–Izumi, figure-eight knot surgery, hyperbolic rational homology spheres.

图拉耶夫–维罗不变量是否刻画融合范畴的森田等价类，球面结构无关性，着色链环能否区分模张量范畴，无标记闭曲面映射类群的射影表示，高亏格重建，映射环面，三流形量子不变量是否总在分圆域中，十五阶 Haagerup–Izumi 范畴，八字结手术，双曲有理同调球面。

## 森田等价与非分圆的图拉耶夫–维罗不变量

闭定向三流形上的图拉耶夫–维罗数值能否判定球面融合范畴的森田等价类？在复数域上，全部数值相同、底层融合范畴森田等价和无标记定向拓扑量子场论同构三者等价。只测光滑有理同调四维球的双曲边界，或只测第一贝蒂数为一的高亏格双曲映射环面，各自已经足够。两族均可任意提高体积下界。三流形数值是否总在分圆域中？十五阶的三个 Haagerup–Izumi 范畴分别在八字结的 −2/3435 手术上给出单个本原值，生成 X³ − 4X − 1 的整个分裂域，伽罗瓦群为 S₃。

## Citation

Zirun Nie. Morita equivalence and noncyclotomic Turaev–Viro invariants. Preprint, version 1.0, 29 December 2026. https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026MoritaTV,
  author = {Nie, Zirun},
  title = {Morita equivalence and noncyclotomic {Turaev--Viro} invariants},
  year = {2026},
  month = dec,
  note = {Preprint, version 1.0, December 29},
  url = {https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v1.0}
}
```
