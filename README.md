# Morita equivalence and noncyclotomic Turaev–Viro invariants

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/turaev-viro-morita-equivalence/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/turaev-viro-morita-equivalence/) · [Version 2.0](https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v1.0)

Numerical Turaev–Viro invariants classify complex spherical fusion categories up to ordinary Morita equivalence. The paper also classifies finite group counts on integral homology spheres, proves counting hardness on hyperbolic integral homology spheres and exhibits noncyclotomic values with Galois group S₃.

## Problem and results

Do the numbers assigned to closed oriented three-manifolds determine the Morita class of a spherical fusion category? Must each such number belong to a cyclotomic field? Which finite groups have the same homomorphism counts on integral homology spheres? How hard is it to count quotient kernels on hyperbolic integral homology spheres?

For spherical fusion categories over the complex numbers, equality of numerical Turaev–Viro invariants on all closed oriented three-manifolds is equivalent to ordinary categorical Morita equivalence. It is also equivalent to isomorphism of the unmarked oriented Turaev–Viro theories. In particular these invariants are independent of the choice of spherical structure.

Two families of tests suffice separately. One consists of hyperbolic boundaries of smooth rational homology four-balls. The other uses hyperbolic mapping tori with first Betti number one in every sufficiently large genus. Both allow an arbitrary lower bound on volume.

For complex modular categories, the projective mapping class group representations of unmarked closed surfaces in any unbounded set of genera determine the category up to ribbon equivalence and a change of braiding sign on pairs of odd objects. For unitary categories the sign ambiguity disappears. The required threshold depends on the pair.

For each of three order-fifteen Haagerup–Izumi categories, a single value on −2/3435 surgery on the figure-eight knot generates the splitting field of X³ − 4X − 1. Its Galois group is S₃. A hyperbolic integral homology sphere bounding a smooth contractible four-manifold can also supply a primitive value.

For a pseudo-unitary modular category with positive dimensions, let W be its largest weakly integral subcategory. In the centralizer of W remove the largest Tannakian subcategory of the symmetric center by de-equivariantization, obtaining R. If W is solvable on both sides, the normalized invariants agree on boundaries of smooth contractible four-manifolds exactly when the two R are ribbon equivalent. Agreement on all integral homology spheres requires in addition equality of the eighth powers of the multiplicative central charges. The normalization gives value one on the three-sphere.

For every spherical odd-order Haagerup–Izumi category, a single value on such a hyperbolic boundary generates the field of all closed-manifold values. One manifold separates any finite list of such categories in distinct Morita classes. For each r ≥ 1 there are also unitary pointed examples requiring precisely r manifold values to generate the field.

For a finite group G, let P be the last term of its derived series and put G₀ = P/Z(P). Two groups give the same counts of homomorphisms from fundamental groups of integral homology spheres exactly when their categories of G₀-graded vector spaces are categorically Morita equivalent. A single hyperbolic three-manifold cutting the standard four-sphere into two contractible pieces separates all distinguishable pairs in any given finite list.

For a fixed nonabelian finite simple group, counting kernels with that quotient remains parsimoniously #P-complete on hyperbolic integral homology spheres. For every fixed nontrivial finite perfect group the kernel count is #P-complete under polynomial-time Turing reductions. The latter result also holds for all homomorphism counts to any fixed finite nonsolvable group. Both Turing reductions allow the additional promise of an embedding in the standard four-sphere with contractible complementary closures. All three results allow any fixed lower bound on hyperbolic volume.

For G = S × S with S nonabelian simple, the kernel count is the binomial coefficient with upper entry the kernel count for S and lower entry two. It never takes the value two. This obstructs the literal parsimonious extension to perfect groups in Kuperberg and Samperton’s Section 5.3.

## 森田等价与非分圆的图拉耶夫–维罗不变量

闭定向三流形上的图拉耶夫–维罗数值能否判定球面融合范畴的森田等价类？在复数域上，全部数值相同、底层融合范畴森田等价和无标记定向拓扑量子场论同构三者等价。只测光滑有理同调四维球的双曲边界，或只测第一贝蒂数为一的高亏格双曲映射环面，各自已经足够。两族均可任意提高体积下界。三流形数值是否总在分圆域中？十五阶的三个 Haagerup–Izumi 范畴分别在八字结的 −2/3435 手术上给出单个本原值，生成 X³ − 4X − 1 的整个分裂域，伽罗瓦群为 S₃。第二版给出整同调球上的分类。对取正维数的伪酉模范畴，记 W 为最大弱整融合子范畴，在 W 的双辫中心化子中去掉对称中心的最大 Tannakian 子范畴，所得范畴记为 R。若两边的 W 都可解，以三维球面值归一化后，光滑可缩四流形边界上的全部数值相同，当且仅当两边的 R 带等价。改测全部整同调球，还要求乘性中心荷的八次方相同。对任意有限群 G，取导出列的稳定项 P，再令 G₀ = P/Z(P)。整同调球上到两个群的同态计数全同，当且仅当两边 G₀ 分次向量空间范畴森田等价。固定非阿贝尔单群的商核计数在双曲整同调球上仍然保数 #P 完全。固定非平凡有限完美群的商核计数、固定有限非可解群的同态计数，在多项式时间图灵归约下均为 #P 完全，即使要求流形光滑嵌入标准四维球面且两侧闭包可缩。三类计数结论均允许任意固定的体积下界。

## Problem sources and related work

- [Fuchs, Galindo, Jaklitsch and Schweigert, Theorem 4.8 and Remark 4.10](https://arxiv.org/abs/2407.10018)
- [Ng’s cyclotomicity question recorded by Palcoux](https://mathoverflow.net/questions/412349/non-cyclotomic-modular-fusion-categories)
- [Lai and Feng, reconstruction for unitary modular tensor categories](https://github.com/bryango/umtc-anyon-reconstruction/tree/5fc623d41bc3f2257c50a06a999eb1d9a3de3239)
- [Delaney and Tran, Question 5.1](https://arxiv.org/pdf/1806.02843#page=10)
- [Wen and Wen, Section V](https://arxiv.org/pdf/1908.10381#page=31)
- [Gannon, Schopieray and Yadav, the order-fifteen examples](https://arxiv.org/abs/2609.25185)
- [Nie, finite link and bounded genus obstructions](https://github.com/GhoulRabbit/modular-categories-finite-link-invariants/tree/9ef6fe2a00e522656a64003be0b50c1564833e6d)
- [Kuperberg and Samperton, Sections 5.2–5.3, pp. 3666–3667](https://msp.org/gt/2018/22-6/gt-v22-n6-p10-p.pdf#page=44)
- [Galindo, Proposition 4.3 and Theorem 6.2](https://arxiv.org/abs/2605.06984)
- [Ennes and Maria, Theorem 1.1](https://arxiv.org/abs/2503.02814)
- [Samperton and Weiß, Theorem 3.3.1](https://arxiv.org/abs/2602.02885)
- [Eisermann, knot colouring polynomials](https://arxiv.org/abs/0707.3895)
- [Myers, excellent ribbon arcs](https://doi.org/10.1016/0166-8641%2893%2990038-F)

## Supplementary files

- [arch_bound.log](arch_bound.log)
- [arch_bound.py](arch_bound.py)
- [figure.log](figure.log)
- [figure.py](figure.py)
- [figure8.log](figure8.log)
- [figure8.py](figure8.py)
- [homologycheck.log](homologycheck.log)
- [homologycheck.py](homologycheck.py)
- [largeprime.log](largeprime.log)
- [largeprime.py](largeprime.py)
- [order15.log](order15.log)
- [order15.py](order15.py)
- [reconstruction.log](reconstruction.log)
- [reconstruction.py](reconstruction.py)
- [regular.log](regular.log)
- [regular.py](regular.py)
- [rows.json](rows.json)
- [slopes.log](slopes.log)
- [slopes.py](slopes.py)
- [topology.log](topology.log)
- [topology.py](topology.py)
- [value.log](value.log)
- [value.py](value.py)

## Verification

The paper proves the reconstruction, topology and complexity results. The new proofs in Sections 11–15 are mathematical arguments. The accompanying Python programs and transcripts check the order-fifteen data, the surgery calculation, the number field computation and finite topological identities. The overview lists the inputs and the scope of each check. No Lean formalization is included in this version.

## Search terms

- "Turaev Viro" "fusion categories" "Morita equivalence" closed 3 manifolds
- "quantum invariants" "cyclotomic" three manifolds Haagerup Izumi
- 图拉耶夫 维罗 不变量 融合范畴 森田等价 判定
- "integral homology spheres" "Turaev-Viro" contractible four-manifolds
- finite groups homomorphism counts integral homology spheres perfect core central quotient Morita equivalence
- Kuperberg Samperton section 5.2 hyperbolic homology spheres parsimonious quotient kernels
- Kuperberg Samperton section 5.3 perfect groups nonsolvable homology spheres counting homomorphisms complexity
- 整同调球 有限群 同态计数 森田等价 分类

## Citation

Zirun Nie. Morita equivalence and noncyclotomic Turaev–Viro invariants. Preprint, version 2.0, 31 December 2026. https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v2.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026TuraevViroMoritaEquivalence,
  author = {Nie, Zirun},
  title = {{Morita equivalence and noncyclotomic Turaev–Viro invariants}},
  year = {2026},
  note = {Preprint, version 2.0},
  url = {https://github.com/GhoulRabbit/turaev-viro-morita-equivalence/tree/v2.0}
}
```
