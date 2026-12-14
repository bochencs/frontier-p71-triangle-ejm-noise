# An integer inflation inequality for the noisy EJM law

**Theorem.** In the input-free triangle, the Elegant Joint Measurement distribution with independent uniform output replacement of probability $1/50$ at each observer has no classical model with independent sources, including sources on arbitrary probability spaces.

The proof uses a score on twelve symbols. Two parts of the score have zero mean by independence. Two more are inner products of observations that are independent and identically distributed conditional on shared sources. Their means are nonnegative. The integer calculation below shows that the symmetrized score is strictly negative on every assignment. We also give a finite linear inflation proof of the sign, without assuming conditional independence in the inflated feasibility problem.

## 1. Target law

Use labels $0,1,2,3$. The ideal probabilities **per ordered triple** are $25/256,1/256,5/256$ for all equal, exactly two equal, and all distinct, respectively.

For a direct normalization check, take the four tetrahedral vectors $v$ with coordinates $\pm1$ of product $+1$. In the singlet convention put $J=i\sigma_y$ and $M_v=I+v\cdot\sigma$ for the Pauli matrices. The singlet has coefficient matrix $J/\sqrt2$ and the EJM basis matrices are $M_vJ/\sqrt8$ (singlet plus the tetrahedral triplet). Orthogonality follows from $\operatorname{tr}(M_vM_w)=2(1+v\cdot w)$. Orient the singlets cyclically, ordering the qubits at each site incoming then outgoing. Contracting the three bra matrices alternately with the three singlet matrices around the cycle gives, up to sign and conjugation, $\operatorname{tr}(M_uM_vM_w)/64$, since $J^2=-I$. The trace is

$$2(1+u\cdot v+v\cdot w+w\cdot u+i(u\times v)\cdot w).$$

The real part inside the parentheses is respectively $10,2,-2$; the scalar triple product vanishes for repeated vectors and has magnitude $4$ otherwise. Squaring yields the stated probabilities.

With $K(a,b)=196\mathbf1_{a=b}+1$, the channel has entries $K/200$: the uniform replacement can return the original label. Write $p_0$ for the ideal law and $D=256\cdot200^3=2048000000$. The new law is

$$P(y)=D^{-1}\sum_{x\in\{0,1,2,3\}^3}256p_0(x)\prod_{i=1}^3 K(x_i,y_i).$$

The three numerators in the same order are $191503232,9565056,39068544$. The single-site law is uniform. Both the order of observers and the common naming of labels are immaterial to $P$.

## 2. The web and its score tables

Represent the sources as vertices of a triangle and the observers as edges. Take two copies of each source, numbered $(0,1),(2,3),(4,5)$. On every edge joining different source types, apply the corresponding observer's response to the two indicated copies. Use fresh independent local randomness for each response if needed. This construction only requires finite products of probability spaces and finite-output response kernels. In particular, it does not restrict hidden-variable cardinalities.

The resulting word $w$ has positions $0$ through $11$ in this edge order:

```text
position    0  1  2  3  4  5  6  7  8  9 10 11
edge       02 03 04 05 12 13 14 15 24 25 34 35
```

Write $w[I]$ for the subword at the listed positions, in order. The following definitions specify all uses of `integer.json`. Normalize a word by renaming distinct labels $0,1,\ldots$ in order of first appearance. For example, $3132$ normalizes to $0102$. The two dictionaries `edge` and `triangle` give integer functions $f$ and $g$ on six-symbol words by lookup **after normalization**, with missing keys worth zero.

For a function $h$, a head $a$, a tail $b$ and a head law $Q$, put

$$L(h,a,b,Q)=D h(ab)-\sum_z DQ(z)h(zb).$$

Use the following two terms, and denote their sum by $L(w)$:

| function | head positions | tail positions | law |
|---|---|---|---|
| $f$ | 0 | 5,6,7,10,11 | uniform single label |
| $g$ | 0,2,8 | 5,7,11 | $P$ |

The first head uses sources $0,2$ and its tail uses only $1,3,4,5$. The second head and tail are disjoint triangles. Thus each head has the indicated law independently of its tail, and $\mathbb E L=0$.

## 3. Two Gram terms

Matrix rows are indexed from zero by the base-four value of a word, first digit most significant. Use the following integer row vectors:

* $U_c(s)$ is row $s$ of `star` at **literal** core key $c$, or the zero vector for a missing matrix. The core and row words each have length four. Each core has its own vector space.
* $V(t)$ is row $t$ of `pair`, with a five-symbol index.

The arguments are

| symbol | positions |
|---|---|
| $c$ | 8,9,10,11 |
| $s_0$ | 0,1,2,3 |
| $s_1$ | 4,5,6,7 |
| $t_0$ | 0,2,4,6,8 |
| $t_1$ | 1,3,5,7,11 |

Define

$$B(w)=U_c(s_0)\cdot U_c(s_1)+V(t_0)\cdot V(t_1),\qquad
H(w)=\|U_c(s_0)\|^2+\|V(t_0)\|^2.$$

For the first product, fix the sources $2,3,4,5$ and the core outcomes. The two stars use respectively independent copies $0,1$ and independent response randomness. For the second product, fix $0,1$. The two five-edge observations use respectively the independent pairs $(2,4)$ and $(3,5)$, including the edge within each pair. In each case the two vectors have the same conditional mean and the conditional expectation of the product is its squared norm. This follows directly by integration over the two independent sets of variables. Consequently $\mathbb E B\ge0$.

Let $G$ consist of the 48 permutations of the six vertices preserving the partition into pairs as a set, acting on the edge positions, and all 24 common permutations of the output labels, acting on the entries. Use the direct product of these actions. Define the integer sums

$$S(w)=\sum_{\gamma\in G}[L(\gamma w)+D B(\gamma w)],\qquad
T_N(w)=(N-1)S(w)+D\sum_{\gamma\in G}H(\gamma w).$$

For every relabeling and source-type permutation the same independence arguments apply: the response functions can differ, but the required head laws are invariant. No symmetry of the hidden model is assumed. Hence $\mathbb E S\ge0$.

## 4. Finite integer inflation dual

In fact $\mathbb E T_N\ge0$ requires only linear inflation constraints. Use $N=2400$ copies of each source type and a joint law on all cross-type edge labels. Require invariance under separate permutations of copies within each type and the two head–tail identities from Section 2 on all embeddings, including permutations of source types. These identities are linear: the head law is fixed, while the tail law is an unknown marginal. Every classical model supplies such a law by the web construction. Read $w$ on the first two copies of each type.

For the star term, keep the core fixed in the array and form $N$ row vectors $R_i$ from the $N$ copies of the remaining type. For the pair term, keep vertices $0,1$ fixed and form $N$ vectors by matching copy $i$ of the second type with copy $i$ of the third. In either case, by copy symmetry,

$$\mathbb E\|R_1\|^2+(N-1)\mathbb E(R_1\cdot R_2)
=\frac1N\mathbb E\left\|\sum_{i=1}^N R_i\right\|^2\ge0.$$

This also holds after each action in $G$. Summing and adding the zero-mean linear terms gives the claimed sign for $T_N$. Equivalently, clearing the factor $1/N$ gives nonnegative integer weights (squared lengths) on full assignments. The Gram factors encode these weights without enumerating the full array. Only the two-copy marginal is needed to check the other side of the dual.

## 5. Exact exhaustive check

The verifier constructs $DP$ by the three independent channel sums. It precomputes both centered tables. It then generates the normalized words of length twelve recursively: after $k$ distinct labels, append any existing label or, if $k<4$, the next new one. This generates exactly one representative of each common-label orbit, by induction on the prefix. For each not yet covered, it takes all 48 vertex images and marks their normalizations covered. The group sums are constant on these orbits, so no untested assignment can have a different value.

For each vertex image the linear score is label-invariant and is multiplied by 24. The star score uses all label permutations leading to present core keys. The pair score is summed over all 24 permutations; caching this sum by the normalized concatenation $t_0t_1$ is valid because any renaming just permutes the summands. Multiplicities are retained even for stabilizers. The diagonal terms use the first row in each product. All operations on scores are integer additions and multiplications.

The replay `python3 -B verify_certificate.py` gives 700,075 common-label classes and 15,418 full orbits, with

$$\max_w S(w)=-635753898539401216,\qquad
\max_w T_{2400}(w)=-3889336530103517184.$$

Both maxima occur at `000000001111`. In particular every probability law on the web gives strictly negative expectation to $T_{2400}$, contradicting Section 4. This excludes every classical triangle model. $\square$
