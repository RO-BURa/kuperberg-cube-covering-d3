# Three cubes of side < 1 and the unit cube

Partial results on W. Kuperberg's covering conjecture in dimension 3.
Written 2026-12-16, extended the same day by section 5, on 2026-12-17 by Lemma 56 to Proposition 65, and on 2026-12-18
by the prior work [3] (0.1) and the new aim (7.1).
**This is not a proof of the conjecture.** Sections 1–5 contain statements with complete proofs (Proposition 5 rests
on exact rational computations, Theorems 11, 16 and 19 and Lemma 21 on exact symbolic and rational checks; anyone can
rerun them; Lemmas 23, 24, 29, 32, 34, 35, 43, 44, 46, 48, 50, 51, 60 and 62, Corollaries 30, 31, 36, 38, 40, 42, 49,
52, 58, 61 and 63, Examples 33 and 41 and Propositions 37, 39, 45, 47, 53, 55, 57, 59 and 64 are proved by hand (the
few exact computations they use are rechecked by `corners.py` and `prisms.py`, and `cornerlaw.py` evaluates the steps
of Lemma 51 on random frames), Lemmas 25, 27, 54 and 56 by hand together with a branch and bound in outward-rounded
interval arithmetic, and Proposition 65 by such a branch and bound alone, with weights found by a linear program). Two
of the seven vertex patterns, FF and FDD, are excluded (Corollary 12, Theorem 28); in the limit s → 1, no limit
configuration has exactly one translate of Q (Proposition 59), but no cube of a covering is parallel to Q (Lemma 60),
so only the limits without a translate of Q matter, and excluding them is equivalent to the conjecture (Corollary 61),
while three unit cubes none of which is a translate of Q can cover Q (Example 41), so this needs the conditions of a
limit, except when every cube is far from the coordinate axes: three unit cubes all of whose axes make angles of at
least 32° with all coordinate axes do not cover Q (Proposition 65); for each of the other five patterns the twelve
edges can be covered (Proposition 5), so the faces will have to be used (see 7 for an order of exclusion that could
still let edge arguments handle some of them).
Section 6 is numerical evidence only and is labelled as such. Nothing here has been reviewed by a mathematician.
The computations and the text were produced with an AI Assistant.

**Prior work (added 2026-12-18).** W. Long, arXiv:2612.26604v1 (2026-12-16) [3], claims a computer-assisted proof
of the case d = 3 (C(3) = 4). By the paper's own statement it has not been peer reviewed or formalized in a proof
assistant. The results here were obtained independently of [3]; section 0.1 describes the overlap and the parts of
[3] recomputed in `lit/`. The aim of this repository is now an analytic proof that d cubes of side < 1 cannot cover
the unit cube in every dimension d, i.e. C(d) = d+1 (section 7.1).

## 0. The problem

Let C(d) be the smallest number of unit cubes in d-dimensional space that can cover a cube of edge 1+ε (ε > 0 small);
the cubes may be rotated. W. Kuperberg asked for C(d) and conjectured C(d) = d+1; C(1) = 2 and C(2) = 3 are known
(see [2], where the question is quoted from [1]). This repository is only about the lower bound for d = 3; that four
cubes suffice is not addressed here beyond a floating-point example (6.4):

> **Conjecture (d = 3).** Three unit cubes cannot cover a cube of edge 1+ε, for any ε > 0.

After scaling this reads: *three cubes of side s < 1 cannot cover the unit cube Q = [0,1]³.*
A cube of side s contains a concentric cube of any smaller side with the same axes, so a covering with side s gives a
covering with every side s' ∈ (s,1). Hence it is enough to exclude coverings for s close to 1.

When this note was first written (2026-12-16) we had not found a proof of the case d = 3 in the literature. A
computer-assisted proof has since been claimed in [3]; see 0.1.

### 0.1 Prior work: the claimed proof of [3], and what was recomputed here

Structure of [3]. (1) An explicit rational cover of Q by four smaller cubes. (2) In a cover by three cubes each vertex
is given an owner and each edge a transition point; on a face whose boundary shows all three owners, a Sperner-type
parity argument gives a point common to the three cubes. So a cover yields three finite lists of points, and each list
must fit in a cube of side < 1. (3) Inequalities for a single cube reduce the 87840 labeled patterns to 2808 (16
orbits), and three hand arguments leave 13. (4) In all 13 the lists have width exactly 1 in the coordinate frame, so
every rotation, including those near the frame, has to be excluded; this is done with integer certificates
(nonpositive weighted sums of Bernstein coefficients) over boxes in Rodrigues coordinates (193 templates, 41428
position nodes, 20690 orientation tests, 86244306 coefficients).

Overlap. The seven vertex patterns of section 1 (Lemmas 1, 2) are the seven vertex words of [3]; the exclusions of FF
and FDD (Corollary 12, Theorem 28) correspond to the face exclusions and to hand contradiction III of [3]. That the
difficulty sits near the coordinate frame (Example 41, 6.8) is also the main difficulty in [3]. Proposition 65 takes
a different route.

Recomputed in `lit/` (new code written from the formulas printed in [3]):

- exact computation: the pattern counts 87840, 6624, 5760, 2808 and the 16 orbit sizes (`lit/long_patterns.py`);
- exact computation: the 2048 integer coefficients of the midpoint lemma (appendix C of [3]) are all ≤ 0 (1902
  negative, 146 zero); the printed formula agrees with the quaternion form; the identity of section 6 of [3]
  (`lit/long_midpoint.py`);
- exact computation: the three cubes of section 3.1 of [3] cover the twelve edges (4001 points per edge) and all
  miss (1, 1/200, 1/2) (`lit/long_cover.py`);
- numerical: the four-cube cover of section 2 of [3] (the 8 vertices exactly, 20000 random rational points)
  (`lit/long_cover.py`);
- numerical: the hand lemmas B.1, B.2 and parts 2–4 of Lemma 3 of [3], sampled on their equality boundaries
  (`lit/long_lemmas.py`, `logs/long_lemmas.log`; the sharper forms 5s/8, 9s/16 are not in the log);
- numerical: all 193 templates; a CMA-ES search over constrained point lists never finds width below 1 (on an
  unconstrained control list it finds 0.883) (`lit/long_templates.py`, `lit/long_prism.py`,
  `logs/long_templates.log`, `logs/long_prism.log`; the prism log stops at template 9, because the work on d = 3
  was stopped on 2026-12-18 and the remaining runs with it).

The position trees and the rotation certificates of [3] themselves were not rechecked here. The numerical items are
not proofs.

**Notation.** A cube of side s is K = c + R[−s/2, s/2]³ with centre c and R a rotation; the columns u₁,u₂,u₃ of R are
its axes. For two points x, y of K we have |u_k·(x−y)| ≤ s for k = 1,2,3; conversely a finite set fits in some
translate of R[−s/2,s/2]³ exactly when all these inequalities hold. e₁,e₂,e₃ are the coordinate vectors.
"Vertex", "edge", "face" always refer to Q. The *skeleton* is the union of the 12 edges of Q.

## 1. Elementary reductions (proved)

**Lemma 1 (vertices).** A cube K of side s < 1 contains
(i) no two antipodal vertices and (ii) no three vertices pairwise at distance √2.
Consequently the vertices contained in K all lie in one face: they form a face (4 vertices), a path of 3 vertices,
an edge, a face diagonal, a single vertex, or nothing.

*Proof.* (i) The diameter of K is s√3 < √3. (ii) For three real numbers in an interval of length s the sum of the
three squared differences is at most 2s². Applying this to each of the three coordinates in the frame of K, three
points of K have squared distances summing to at most 6s² < 6, while three vertices pairwise at distance √2 give 6.
For the consequence let S be a set of vertices satisfying (i) and (ii). If S contains two vertices u, u' at distance
√2, they differ in exactly two coordinates and lie in a face, say x₃ = u₃. A further vertex w with w₃ ≠ u₃ agrees
with u in both, one or none of the first two coordinates: it is then antipodal to u', or forms with u and u' a
triangle with all sides √2, or is antipodal to u. So S lies in that face. If S contains no pair at distance √2 and
no antipodal pair, all its pairs are at distance 1, so |S| ≤ 2 (the graph of the cube has no triangle).
(`patterns.py` also checks the consequence over all 255 non-empty vertex sets.) ∎

**Lemma 2 (seven patterns).** Suppose three cubes of side < 1 cover the 8 vertices. Assign each vertex to one cube
containing it. Up to the 48 symmetries of Q and the order of the cubes, the resulting partition of the vertices is
one of the following seven (F = face, L = path of 3 vertices, E = edge, D = face diagonal, V = vertex):

| # | type | parts |
|---|------|-------|
| 0 | FF– | face x=0; face x=1; nothing |
| 1 | FLV | face x=0; {100,101,110}; {111} |
| 2 | FEE | face x=0; {100,101}; {110,111} |
| 3 | FDD | face x=0; {100,111}; {101,110} |
| 4 | LLE(a) | {000,001,010}; {011,101,111}; {100,110} |
| 5 | LLD | {000,001,010}; {100,110,111}; {011,101} |
| 6 | LLE(b) | {000,001,010}; {100,101,110}; {011,111} |

*Proof.* By Lemma 1 every part lies in a face. `patterns.py` enumerates all 3⁸ assignments, keeps those whose three
parts each lie in a face, and reduces modulo symmetry. ∎

**Lemma 3 (the boundary is enough).** Three closed convex sets cover Q if and only if they cover the boundary of Q.

*Proof.* Let p be an interior point of Q outside K₁ ∪ K₂ ∪ K₃. For each i there is n_i ≠ 0 with n_i·x < n_i·p for
all x ∈ K_i. Choose v ≠ 0 orthogonal to n₁ and n₂, with the sign for which n₃·v ≥ 0. Then n_i·(p+tv) ≥ n_i·p for all
t ≥ 0 and all i, so the ray p+tv avoids the three sets; it meets the boundary of Q in an uncovered point. ∎

So a covering exists exactly when the three *traces* K_i ∩ ∂Q cover ∂Q; this is what `exact.py` measures.

**Lemma 4 (one slab per cube).** Write K_i = S_{i1} ∩ S_{i2} ∩ S_{i3}, where S_{ik} = {x : |u_{ik}·(x − c_i)| ≤ s/2}
are the three slabs of K_i. Then K₁ ∪ K₂ ∪ K₃ ⊇ Q if and only if S_{1a} ∪ S_{2b} ∪ S_{3c} ⊇ Q for each of the 27
choices (a,b,c).

*Proof.* Distributivity: ⋃_i ⋂_k S_{ik} = ⋂_{(a,b,c)} (S_{1a} ∪ S_{2b} ∪ S_{3c}). ∎

## 2. The skeleton can be covered (proved by exact computation)

**Proposition 5.**
(a) There are three cubes of side 1999/2000 whose union contains all 12 edges of Q (pattern FEE).
(b) There are three cubes of side 9999/10000 whose union contains all 12 edges of Q (pattern LLE(a)).
(c) There are three cubes of side 1999/2000 whose union contains all 12 edges of Q, the first containing the face
    x = 0, the second the vertices 100, 101, 110 and the third the vertex 111 (pattern FLV). The third cube also
    contains 110, so the configuration is of type FEE as well.
(d) There are three cubes of side 1999/2000 whose union contains all 12 edges of Q, containing the vertices 000, 001,
    010, the vertices 100, 110, 111 and the vertices 011, 101 respectively (pattern LLD). The second cube also contains
    101, i.e. the whole face x = 1, so the configuration is of type FLV as well.
(e) There are three cubes of side 9999/10000 whose union contains all 12 edges of Q, containing the vertices 000, 001,
    010, the vertices 100, 101, 110 and the vertices 011, 111 respectively (pattern LLE(b)). The third cube also
    contains 001, i.e. the path 001, 011, 111, so the configuration is of type LLE(a) as well.
(f) There are three cubes of side 99991/100000 whose union contains all 12 edges of Q and which contain exactly the
    vertices of the face x = 0, exactly the vertices 100, 101, 110 and exactly the vertex 111 respectively (pattern
    FLV, and no other assignment exists).

*Proof.* The cubes are listed in `configs/fee_skeleton_cover_1999_2000_rational.json`,
`configs/lle_skeleton_cover_9999_10000_rational.json`, `configs/flv_skeleton_cover_1999_2000_rational.json`,
`configs/lld_skeleton_cover_1999_2000_rational.json`, `configs/lleb_skeleton_cover_9999_10000_rational.json` and
`configs/flv_strict_skeleton_cover_99991_100000_rational.json`: rational centres and, for each cube, a rational quaternion
(w,x,y,z). The rotation matrix of a non-zero quaternion, computed with the division by w²+x²+y²+z², has rational
entries and is exactly orthogonal. `rat_skel.py` computes with Python fractions, for every edge and every cube, the
exact parameter interval of the edge inside the cube, and checks that the intervals cover [0,1] (consecutive intervals
overlap by at least 3.2·10⁻⁴, 3.6·10⁻⁴, 2.0·10⁻³, 5.8·10⁻⁵, 6.8·10⁻³ and 1.8·10⁻⁴ in (a)–(f)); it also lists,
exactly, the vertices of Q in each cube. ∎

The covers (c)–(f) were found late (`flvcover.py` builds (c) from three explicit pieces; (d) and (f) come from the
targeted search `skelsearch.py`, (e) from the linear-programming search `lleblp.py`); the earlier searches of 6.2 had
missed them. In (c), (d), (e) a cube contains a vertex outside its part of the pattern; (f) shows that for FLV this is
not needed (see 7, item 1, for what this means for an order in which the patterns could be excluded). The cubes of (f)
were built for the side 0.9999, where one edge of Q lies in a face of a cube; as cubes of side 99991/100000 they have
room.

By the remark in Section 0 the skeleton can then be covered for every side in [1999/2000, 1).
**Consequence: no argument that looks only at vertices and edges can prove the conjecture**; the two-dimensional
faces have to enter. (In dimension 2 the analogous statement "two squares of side < 1 cannot cover the unit square"
is proved on the boundary alone.)

## 3. The Diagonal Lemma (proved)

**Lemma 6 (Diagonal Lemma).** Let K be a cube of side s < 1, let A be a point and B = A + (1,1,0). Suppose K contains
the segments {A + z e₃ : a ≤ z ≤ b} and {B + z e₃ : a' ≤ z ≤ b'}, and that the intervals [a,b] and [a',b'] intersect.
Then

    (b − a) + (b' − a') ≤ s.

The same holds with (1,−1,0) in place of (1,1,0), and for the other coordinate directions.

*Proof.* Work in the frame of K: put μ_k = u_k·(1,1,0) and c_k = u_k·e₃, and replace u_k by −u_k where necessary so
that c_k ≥ 0. Then Σμ_k² = 2, Σc_k² = 1, Σμ_kc_k = 0. Put t₊ = b' − a and t₋ = b − a'; both are ≥ 0 because the
intervals intersect, and t₊ + t₋ = (b−a) + (b'−a'). The vectors

    d₊ = (B + b'e₃) − (A + a e₃),      d₋ = (B + a'e₃) − (A + b e₃)

are differences of points of K, so their components μ_k + t₊c_k and μ_k − t₋c_k lie in [−s, s]. Taking a common
height z we also get |μ_k| ≤ s for all k. Since Σμ_k² = 2 and s < 1, no μ_k vanishes; since Σμ_kc_k = 0 with c ≥ 0,
c ≠ 0, the μ_k do not all have the same sign. Exchanging the roles of A and B if necessary (this replaces μ by −μ and
exchanges t₊ and t₋) we may assume μ_i, μ_j > 0 and μ_l = −ν < 0. Then νc_l = μ_ic_i + μ_jc_j, so c_l > 0.

(a) The l-th component of d₋ is −(ν + t₋c_l) ≥ −s, so t₋ ≤ (s − ν)/c_l.

(b) |d₊|² = 2 + t₊², and the i-th and j-th components of d₊ lie in (0, s]. Hence the l-th component satisfies
(t₊c_l − ν)² ≥ 2 + t₊² − 2s² ≥ t₊². As c_l ≤ 1 and ν > 0, t₊c_l − ν ≥ t₊ is impossible, so ν − t₊c_l ≥ t₊, i.e.
t₊ ≤ ν/(1 + c_l).

(c) νc_l = μ_ic_i + μ_jc_j ≥ min(μ_i,μ_j)·(c_i + c_j) ≥ min(μ_i,μ_j)·√(1 − c_l²), and
min(μ_i,μ_j)² ≥ 2 − ν² − s² ≥ 1 − ν². Therefore ν²c_l² ≥ (1 − ν²)(1 − c_l²), i.e. c_l² ≥ 1 − ν² ≥ 1 − ν.

(d) The inequality ν/(1+c) + (1−ν)/c ≤ 1 is equivalent to c² ≥ 1 − ν. With (a), (b), (c):

    t₊ + t₋ ≤ ν/(1+c_l) + (1−ν)/c_l − (1−s)/c_l ≤ 1 − (1−s) = s.   ∎

(`dlcheck.py` evaluates every step on random frames.)

**Corollary 7 (four parallel edges).** A cube of side < 1 meets the four edges of Q of a given direction in segments
of total length at most 2.

*Proof.* Pair each of the four edges with the diagonally opposite one. For a pair, the two intersections are
segments with height ranges I, I' ⊂ [0,1]. If I and I' intersect, Lemma 6 gives |I| + |I'| ≤ s < 1; otherwise they
are disjoint subsets of [0,1] and |I| + |I'| ≤ 1. ∎

The bound 2 is approached, e.g. by a cube containing almost all of a side face.

## 4. Double coverage in the limit (proved)

**Lemma 8 (strip).** Let K be a cube of side s < 1 and u one of its axes, with u·e₃ = cos τ ≥ 0. The set of
q ∈ ℝ² for which K contains the whole vertical unit segment {q} × [0,1] is contained in a strip of width
(s − cos τ)/sin τ < tan(τ/2); it is empty if cos τ > s (in particular if τ = 0).

*Proof.* K lies in the slab |u·(x − c)| ≤ s/2. The two endpoints differ by cos τ in the direction u, so
u·(q,0) is confined to an interval of length s − cos τ. As a function of q, u·(q,0) is linear with gradient of
length sin τ. ∎

**Lemma 9 (limit double coverage).** Suppose that for a sequence s_n → 1, s_n < 1, there are cubes K₁ⁿ, K₂ⁿ, K₃ⁿ of
side s_n covering Q. A cube that misses Q can be replaced by any other cube, so the centres may be taken bounded;
passing to a subsequence, K_iⁿ → K_i⁰, closed unit cubes that cover Q. Call K_i⁰ *vertically aligned* if ±e₃ is one of
its axes and *vertically thick* otherwise. Then, after passing to a further subsequence, there is a set Z ⊂ ℝ²
consisting of at most three lines such that for every q ∈ [0,1]² outside Z at least one of the following holds:

(a) some vertically thick K_i⁰ contains the whole segment {q} × [0,1];
(b) there are two different indices i ≠ i' with (q,1) ∈ K_i⁰ and (q,0) ∈ K_{i'}⁰.

The same holds for the directions e₁ and e₂.

*Proof.* For a vertically aligned K_i⁰ the cubes K_iⁿ have an axis uⁿ → ±e₃, so by Lemma 8 the set of q over which
K_iⁿ contains a full vertical chord lies in a strip whose width tends to 0. Pass to a subsequence along which each of
these (at most three) sequences of strips either converges to a line or eventually misses any given bounded set
(empty strips included); Z is the union of the limit lines. Now let q ∈ [0,1]² ∖ Z. For each n choose i_n, i'_n with (q,1) ∈ K_{i_n}ⁿ and (q,0) ∈ K_{i'_n}ⁿ, and
pass to a subsequence along which (i_n, i'_n) = (i, i') is constant. If i ≠ i' we get (b) in the limit. If i = i',
then K_iⁿ contains the whole chord over q for all these n, hence so does K_i⁰; if K_i⁰ were vertically aligned, q
would lie in the strips of K_iⁿ for infinitely many n, which is impossible for q ∉ Z. So K_i⁰ is thick and (a) holds. ∎

**Corollary 10 (edges).** In the situation of Lemma 9, for every edge e of Q: either a limit cube that is thick in
the direction of e contains e, or the two endpoints of e lie in two different limit cubes (one endpoint in K_i⁰, the
other in K_{i'}⁰, i ≠ i').

*Proof.* Approximate the corresponding corner of the square by points q_m ∉ Z, pass to a subsequence with the same
alternative and the same indices, and use that the cubes are closed. ∎

In words: in the limit s → 1, a cube with an axis along e_j cannot be the only cube that takes care of both ends of
the chords in direction e_j. For example, if K₁⁰ = Q, then K₂⁰ ∪ K₃⁰ must contain at least one point of each pair of
opposite boundary points {p, p + e_j} (j = 1,2,3). This is the mechanism behind the holes described in 6.3.

Lemma 9 alone does not force two of the limit cubes to be translates of Q (7, item 2). The cube that tends to Q
carries first-order information that Lemma 9 does not use:

**Lemma 32 (first order).** Let Kⁿ = cₙ + Rₙ[−sₙ/2, sₙ/2]³ (sₙ < 1) tend to Q, with the axes labelled so that
Rₙ → I. Put
Wₙ(p) = (I − Rₙᵀ)(p − m) + Rₙᵀ(cₙ − m) with m = (1/2,1/2,1/2), so that p ∈ Kⁿ exactly when
|(p − m)_j − Wₙ,j(p)| ≤ sₙ/2 for j = 1, 2, 3, and εₙ = max(sup_Q |Wₙ|, 1 − sₙ) → 0. After passing to a subsequence,
Wₙ/εₙ → W uniformly on Q and (1 − sₙ)/εₙ → λ ∈ [0, 1], where W(p) = D + Ω × (p − m) is an infinitesimal rigid motion
and (W, λ) ≠ (0, 0). If p lies on the face x_j = 0 and W_j(p) > −λ/2, or on the face x_j = 1 and W_j(p) < λ/2, then
p ∉ Kⁿ for all large n, uniformly for p in compact subsets of these sets.

*Proof.* Let ωₙ be the rotation vector of Rₙ. As Wₙ(p) − Wₙ(m) = (I − Rₙᵀ)(p − m) and I − Rₙᵀ = ω̂ₙ + O(|ωₙ|²)
(ω̂ the matrix of ω ×), |ωₙ| ≤ Cεₙ, so (I − Rₙᵀ)/εₙ has antisymmetric limits Ω̂ and Wₙ(m)/εₙ is bounded; pass to a
subsequence. (W, λ) ≠ (0, 0) because one of sup|Wₙ|/εₙ and (1 − sₙ)/εₙ is 1. On the face x_j = 1 the j-th condition
reads Wₙ,j(p) ≥ (1 − sₙ)/2; divided by εₙ it tends to W_j(p) ≥ λ/2, and a strict reverse inequality at p persists
uniformly near p. The face x_j = 0 is the same with the sign reversed. ∎

**Example 33 (Lemma 9 is not enough).** Let P and P' be the reflections of Q in the planes x + y + z = 1 and
x + y + z = 2 (unit cubes turned by 60° against Q). A direct computation shows that on each face x_j = 0 the cube P
covers exactly the triangle {q_a + q_b ≤ 1} (q_a, q_b the other two coordinates) and on the face x_j = 1 only the
vertex at q = (0, 0); symmetrically P' covers on x_j = 1 exactly {q_a + q_b ≥ 1} and on x_j = 0 only the vertex at
(1, 1). So (Q, P, P') covers Q and satisfies the conclusion of Lemma 9 in all three directions for every q (one end of
each chord lies in P or P', the other in Q), with only one translate of Q. It is nevertheless not a limit of
coverings. Suppose K₁ⁿ → Q, K₂ⁿ → P, K₃ⁿ → P' cover Q, and apply Lemma 32 to K₁ⁿ. A point of the face x_j = 0 with
W_j > −λ/2 lies outside K₁ⁿ for large n, so in P ∪ P' in the limit; hence W_j ≤ −λ/2 where q_a + q_b > 1, and
likewise W_j ≥ λ/2 where q_a + q_b < 1. As W_j is continuous, λ = 0, and as W_j is affine on the square,
W_j = c_j(1 − q_a − q_b) with c_j ≥ 0. But for a rigid motion W₁(y, z) = D₁ + Ω₂(z − 1/2) − Ω₃(y − 1/2) and
W₂(x, z) = D₂ + Ω₃(x − 1/2) − Ω₁(z − 1/2), which forces Ω₃ = c₁ and Ω₃ = −c₂; so c₁ = c₂ = 0, likewise c₃ = 0, and
then D = Ω = 0, contradicting (W, λ) ≠ (0, 0). (At s = 1 the vertex sets of unit cubes are not restricted by Lemma 1:
P contains 000 and its three neighbours, which do not lie in one face.)

For limit cubes that are not translates of Q two of the earlier lemmas survive at s = 1.

**Lemma 34 (Diagonal Lemma at s = 1).** Let K be a closed unit cube that is not a translate of Q, and let A, B and
the segments be as in Lemma 6 (heights [a, b], [a', b'] intersecting). Then (b − a) + (b' − a') < 1. The same holds
with (1, −1, 0) in place of (1, 1, 0) and for the other coordinate directions.

*Proof.* Follow the proof of Lemma 6 with s = 1; it uses |μ_k| ≤ 1, Σμ_k² = 2, Σc_k² = 1, Σμ_kc_k = 0.
If all μ_k ≠ 0, steps (a)–(c) go through unchanged (in (b), (t₊c_l − ν)² ≥ 2 + t₊² − 2 = t₊²), and
t₊ + t₋ ≤ f := ν/(1+c_l) + (1−ν)/c_l with c_l > 0 and c_l² ≥ 1 − ν². Now f < 1 exactly when c_l² > 1 − ν. For
0 < ν < 1 this holds because 1 − ν² > 1 − ν; for ν = 1 it holds because c_l > 0. If some μ_m = 0, the other two
satisfy |μ_i| = |μ_j| = 1. If μ_i = μ_j (say = 1), then μ_ic_i + μ_jc_j = 0 gives c_i = c_j = 0, so u_i, u_j are
horizontal unit vectors with u·(1,1,0) = 1, i.e. {u_i, u_j} = {e₁, e₂}, and K is a translate of Q. If μ_i = −μ_j,
then c_i = c_j =: c; if c = 0, the same argument shows that K is a translate of Q, and if c > 0 the conditions
|μ_i + t₊c_i| ≤ 1 and |μ_j − t₋c_j| ≤ 1 (or the same with i, j exchanged) force t₊ = t₋ = 0. ∎

For Q itself the sum is 2, so the bound jumps at the frame of Q; numerically its maximum over cubes turned by an angle
θ is about 1 − θ/2 for small θ (for a rotation by θ about e₂ it is (1 + T²)/(1 + T), T = tan(θ/2)).

**Lemma 35 (vertices of a unit cube).** A closed unit cube K that is not a translate of Q contains, of the vertices
of Q, either a subset of the vertices of one face, or exactly two antipodal vertices, or exactly a vertex v and its
three neighbours; in the last case K = P_v, the reflection of Q in the plane through the three neighbours of v (P of
Example 33 is P₀₀₀).

*Proof.* If K contains antipodal vertices v, v' of Q, these are at distance √3, the diameter of K, so they are
opposite vertices of K. In the frame of K with origin v a point of K is Σ c_k u_k with c ∈ [0,1]³; distance 1 from v
and √2 from v' means Σc_k² = 1 and Σ(1 − c_k)² = 2, so Σc_k = Σc_k² = 1 and c is a unit vector: the point is a vertex
of K next to v. So if K contained a third vertex w of Q (at distance 1 from v and √2 from v', or the other way round),
the edge of K from v to w would be w − v = ±e_j; the other two edges from v are orthogonal to e_j and add up to
(v' − v) − (w − v), whose j-th entry is 0 and whose other two entries are ±1, which forces them to be ±e's; so K would
be a translate of Q. If K contains three vertices pairwise at distance
√2, the inequality in the proof of Lemma 1(ii) is an equality, which for three numbers in an interval of length 1
means two at one end and one at the other; so in every coordinate of K's frame the three points sit at the ends of
K's range, i.e. they are vertices of K. A cube is determined by three of its vertices that are pairwise at distance
√2 together with the side on which its fourth such vertex lies; the two choices give Q and its reflection P_v in the
plane of the three points, where v is the vertex of Q next to all three. P_v contains v (for v = 000 the reflection
of 000 in x + y + z = 1 is (2/3, 2/3, 2/3) ∈ Q) and no other vertex of Q (direct check). Otherwise there is no antipodal
pair and no such triple, and the combinatorial part of Lemma 1 puts the vertices in one face. ∎

**Corollary 36 (tripod at s = 1).** Two closed unit cubes that are not translates of Q do not cover a tripod T(w).

*Proof.* Take w = 000; T(000) has the seven vertices other than 111. By Lemma 35 a cube contains at most four of
them, four only as a face of T(000) or as the set of a corner cube P_v (v ∈ {000, 100, 010, 001}), and a cube with an
antipodal pair contains only two; so one cube, M, contains four and the other, E, the remaining three.
(F) M contains a face, by symmetry x = 0, and E contains 100, 110, 101. The x-edges e₁₀ = {(x,1,0)} and
e₀₁ = {(x,0,1)} lie in T(000) and are diagonally opposite. M meets them in segments containing x = 0, so by
Lemma 34 these have total length < 1; E meets them in segments containing x = 1, total length < 1. But covering the
two edges needs total length 2.
(C) M = P_v. If v = 000, E contains the three neighbours of 111, so E = P₁₁₁ by Lemma 35. If v = 100 (010, 001 are
symmetric), E contains 010, 001, 011, so E has the vertices of the face x = 0 only, or E = P₀₁₁. A direct computation
gives: on e₁₀, P₀₀₀ and P₀₁₁ contain only the point x = 0 and P₁₁₁ and P₁₀₀ only the point x = 1; on e₀₁, P₁₀₀ contains
only x = 1. So in the subcases (P₀₀₀, P₁₁₁) and (P₁₀₀, P₀₁₁) the interior of e₁₀ is not covered, and in the subcase
(P₁₀₀, E with vertices in the face x = 0) the cube E would have to contain e₁₀ and e₀₁ up to their ends at x = 1,
hence (being closed) 110 and 101, which do not lie in the face x = 0. ∎

**Proposition 37 (one translate of Q and a tripod).** Let cubes K₁ⁿ, K₂ⁿ, K₃ⁿ of side sₙ < 1 (sₙ → 1) cover Q and
converge to K₁⁰, K₂⁰, K₃⁰, where K₂⁰ and K₃⁰ are not translates of Q. Let U be the set of points of ∂Q that lie
outside K₁ⁿ for all large n. Then the closure of U contains no tripod T(w). In particular, if K₁⁰ = Q, then in the
first-order data (W, λ) of K₁ⁿ (Lemma 32) some W_j takes both signs on the open square, or W_j ≡ 0 and λ = 0.

*Proof.* A point of U lies in K₂ⁿ ∪ K₃ⁿ for all large n, hence in K₂⁰ ∪ K₃⁰; so the closure of U lies in K₂⁰ ∪ K₃⁰,
and Corollary 36 applies. If K₁⁰ = Q and for every j the function W_j is ≥ 0 or ≤ 0 on the square and not (≡ 0 with
λ = 0), then by Lemma 32 the set U contains a dense subset of the face x_j = 0 (if W_j ≥ 0) or x_j = 1 (if W_j ≤ 0),
because a non-zero affine function vanishes only on a line; these three faces form a tripod. ∎

**Corollary 38 (a diagonal pair at s = 1).** If two closed unit cubes M, E, neither a translate of Q, cover two
diagonally opposite parallel edges e, e' of Q, then one of them contains e and does not meet e', and the other
contains e' and does not meet e.

*Proof.* If M meets both edges, its two segments have total length < 1: by Lemma 34 if their height ranges intersect,
and because they leave a gap of positive length in [0, 1] if not. If M meets only one edge, the total is at most 1,
with equality only if M contains that edge. The same holds for E. Covering the two edges needs total length 2. ∎

**Proposition 39 (one translate of Q, stronger form).** In the situation of Proposition 37 with K₁⁰ = Q, suppose that
for every direction i the closure of U contains two diagonally opposite edges of direction i. Then we have a
contradiction.

*Proof.* By Corollary 38, for each i one of K₂⁰, K₃⁰ contains one of the two edges of direction i and the other cube
the opposite edge. So K₂⁰ contains a whole edge of each direction and K₃⁰ the three opposite edges, and by Lemma 35 (a face contains edges of two directions only, and an antipodal pair no edge) K₂⁰ = P_v and these are
the three edges at v; K₃⁰ contains the three opposite edges, which meet at the antipode v̄, so K₃⁰ = P_v̄. By a
symmetry of Q (symmetries map infinitesimal rigid motions to infinitesimal rigid motions) we may take v = 000, and
then the argument of Example 33 applies word for word: it gives λ = 0 and W_j = c_j(1 − q_a − q_b) with c_j ≥ 0 for
every j (c_j = 0 if W_j ≡ 0), and the equations for Ω force all c_j = 0, so W = 0 and λ = 0, which is excluded. ∎

The hypothesis holds when the closure of U contains a tripod (Proposition 37), and also, for example, when λ > 0 and
the cube near Q is a rotation of Q_s about a coordinate axis (then U contains the two faces perpendicular to that
axis). If it fails, then for some direction i each of the two diagonal pairs of i-edges has an edge that is not
contained in the closure of U. These two edges are adjacent; up to symmetry they are {(x, 0, 0)} and {(x, 1, 0)}, and
they contain segments, at heights x ∈ I and x ∈ J, outside the closure of U. A point outside the closure of U satisfies
the face conditions of Lemma 32 weakly (otherwise it would lie in U), so W₂(x, 0) ≤ −λ/2 on I (face y = 0) and
W₂(x, 0) ≥ λ/2 on J (face y = 1). As W₂(·, 0) is affine, either it changes sign, with I and J on opposite sides of its
zero (the cube near Q keeps the lower part of one edge and the upper part of the other), or λ = 0 and W₂(·, 0) ≡ 0.
These are the cases that Propositions 37 and 39 leave open.

**Corollary 40 (the cube near Q contains no face).** If coverings converge to (K₁⁰, K₂⁰, K₃⁰) with K₁⁰ a translate of Q
and K₂⁰, K₃⁰ not translates of Q, then K₁ⁿ contains no face of Q for all large n.

*Proof.* Suppose K₁ⁿ contains the face x = 0 for infinitely many n; pass to that subsequence. By Theorem 16, K₁ⁿ does
not meet the face x = 1, so this face lies in U. As K₁⁰ is a translate of Q, the axes of K₁ⁿ tend to the coordinate
axes, so the widths w₂ⁿ, w₃ⁿ of Corollary 31 tend to 0 (w < tan(τ/2)). Passing to a further subsequence, Corollary 31
gives fixed y₀, z₀ such that K₁ⁿ meets the face y = y₀ only where x ≤ 2w₂ⁿ and the face z = z₀ only where x ≤ 2w₃ⁿ.
So U contains these two faces minus the plane x = 0, and its closure contains the tripod T((1, y₀, z₀)), against
Proposition 37. ∎

In particular, in such a limit the face of the patterns FLV and FEE belongs to one of the two turned cubes, as in all
stored skeleton covers (6.6).

So the structure of all stored skeleton covers (6.6) — one cube close to Q that covers the three faces at a vertex v,
and two cubes turned by fixed angles — cannot persist as s → 1. Precisely: there is no sequence of coverings with
sₙ → 1 in which two of the cubes converge to cubes that are not translates of Q and the third converges to Q with
first-order data (W, λ) such that each W_j is ≥ 0 or ≤ 0 on its square and λ > 0 or no W_j vanishes identically.
(The argument gives no explicit bound on s.) What remains in the limit with exactly one translate of Q are the cases
described after Proposition 39: in some direction the cube near Q keeps segments of two adjacent parallel edges, and
W_j changes sign along the line of their common face, or W_j vanishes there and λ = 0 (the degenerate cases need the
next order), and Corollary 58 below (with Propositions 45, 47, 53, 55, 57 and Corollary 49) shows that none of them
occurs: there is no limit of coverings with exactly one translate of Q among the limit cubes, equal to Q.
If K₁⁰ = Q + t with all t_j ≠ 0, the faces of Q away from Q + t lie outside K₁ⁿ for large n and Proposition 37
applies directly; the translates with some t_j = 0 are excluded in Proposition 59 below, so that no limit of
coverings has exactly one translate of Q. Limits with two or three translates of Q are treated only at first order
(Corollary 63, Proposition 64).

Limits without a translate of Q cannot be excluded by statements at s = 1 alone:

**Example 41 (three turned unit cubes cover Q).** For c ∈ {1/6, 1/2, 5/6} let K_c be the unit cube with centre
(1/2, c, 1/2) and axes u = (21, 20, 0)/29, v = (−20, 21, 0)/29 and e₃. For a vertex p of the box
B_c = [0,1] × [c − 1/6, c + 1/6] × [0,1] we have p − (1/2, c, 1/2) = (±1/2, ±1/6, ±1/2), so
|u·(p − centre)| ≤ 21/58 + 20/174 = 83/174, |v·(p − centre)| ≤ 20/58 + 21/174 = 27/58 and |e₃·(p − centre)| = 1/2;
hence B_c ⊂ K_c, and the three boxes make up Q. So three closed unit cubes, none of them a translate of Q, cover Q
(`prisms.py` checks this exactly). The same works with any angle close to 45°; a unit square turned by 45° contains a
1 × b rectangle for b ≤ √2 − 1, and three such squares of side 2√2/3 already cover the unit square in the plane.
This covering is not a limit of coverings by smaller cubes, by the following consequence of Corollary 10.

**Corollary 42 (a thick cube in every direction).** In a limit of coverings (Lemma 9) in which no limit cube is a
translate of Q, every direction e_j has a limit cube that is thick in direction e_j.

*Proof.* Suppose all three limit cubes have the axis e_j. Then each meets the planes x_j = h in one and the same unit
square D_i (in the other two coordinates), whenever it meets them at all, and D_i is not parallel to the axes, as
K_i⁰ is not a translate of Q. By Corollary 10 the two endpoints of each of the four edges of direction j lie in two
different limit cubes, so each corner of the square [0,1]² lies in at least two of D₁, D₂, D₃. But a unit square that
is not parallel to the axes contains at most two corners of [0,1]²: it cannot contain two opposite corners, because
their distance √2 is its diameter, so they would be opposite vertices of it and it would be [0,1]². So the three
squares give at most six of the eight incidences needed. ∎

Back to limits with exactly one translate of Q. Lemma 9 alone already restricts the vertices and edges there:

**Lemma 43 (edges, one translate).** Suppose that exactly one limit cube, K₁⁰, is a translate of Q, and put M = K₂⁰,
E = K₃⁰. Then every chord of Q parallel to a coordinate axis has an endpoint in M ∪ E. In particular, for every
direction j and every height h ∈ [0, 1], M ∪ E contains both points at height h of one of the two diagonal pairs of
j-edges, and the vertices of Q in M ∪ E meet every edge of Q (they form a vertex cover of the graph of the cube).

*Proof.* K₁⁰ has every e_j as an axis, so in Lemma 9 alternative (a) needs M or E, and alternative (b) needs two
different cubes; either way an endpoint lies in M ∪ E. Chords over the boundary of the square are handled by the
approximation in the proof of Corollary 10. For the second statement take j = 1: the four chords in the faces
y = 0, y = 1, z = 0, z = 1 at height h have the endpoint pairs {(h,0,0), (h,0,1)}, {(h,1,0), (h,1,1)},
{(h,0,0), (h,1,0)}, {(h,0,1), (h,1,1)}, and a set of points meeting these four pairs contains (h,0,0) and (h,1,1) or
(h,1,0) and (h,0,1). The case h ∈ {0, 1} gives the last statement. ∎

**Lemma 44 (vertices, one translate).** In the situation of Lemma 43 either
(I) one of M, E is a corner cube P_v and the other contains v̄, or
(II) the vertices of Q in M lie in a face F and those in E in the opposite face F'; each of the two sets contains a
diagonal of its face, and every edge from F to F' has its endpoint in F in M or its endpoint in F' in E.
If moreover K₁⁰ = Q with first-order data (W, λ) (Lemma 32), the vertices outside M ∪ E do not form, or contain, a
whole tetrahedral class, and if they are an antipodal pair {u, ū}, then λ = 0 and W(u) = W(ū) = 0, i.e. W is an
infinitesimal rotation about the diagonal uū.

*Proof.* The complement of a vertex cover of the graph of the cube is independent: part of one tetrahedral class, or
an antipodal pair (a vertex is adjacent to every vertex of the other class except its antipode). By Lemma 35 each of
M, E contains part of the vertices of a face, exactly an antipodal pair, or a vertex and its three neighbours. If
M = P_v, the vertices outside M are v̄ and its three neighbours, so E contains v̄ or the three neighbours of v̄, and in
the second case E = P_v̄ by Lemma 35. If neither cube is a corner cube: two antipodal pairs leave four vertices that
would have to form a class, while each antipodal pair has one vertex in each class; an antipodal pair and part of a
face F leave at least three vertices of the opposite face, two of them adjacent; two parts of faces leave an edge
unless the faces are opposite. The edges of F have both endpoints in F, where only M has vertices, so M contains a
vertex cover of the 4-cycle of F, i.e. a diagonal; likewise for E. For the last part let v be outside M ∪ E. Then v
has a neighbourhood in ∂Q outside the closure of U ⊆ M ∪ E (Proposition 37), so by Lemma 32 v satisfies the three
face conditions weakly: n_k(v) W_k(v) ≥ λ/2 for k = 1, 2, 3, with n(v) = 2(v − m). For the rigid motion W,
n(v)·W(v) = 2(v − m)·D, which sums to 0 over a tetrahedral class and changes sign under v ↦ v̄. A whole class outside
M ∪ E therefore gives λ = 0 and W = 0 at four affinely independent points, i.e. W = 0, which is excluded; an antipodal
pair gives λ = 0 and n_k W_k = 0 at both vertices. ∎

**Proposition 45 (no corner cube with one translate).** In a limit of coverings with exactly one translate of Q among
the limit cubes, neither of the other two limit cubes is a corner cube. So case (II) of Lemma 44 holds.

*Proof.* Suppose M = P₀₀₀ (by symmetry); by Lemma 44, E ∋ 111. P₀₀₀ contains the x-edge e₀₀ = {(x,0,0)}, meets
e₁₀ = {(x,1,0)} and e₀₁ = {(x,0,1)} only at x = 0, and does not meet e₁₁ = {(x,1,1)} (`corners.py`). Let
H = {x : (x,1,1) ∈ E}, a closed interval containing 1. If H ≠ [0, 1], Lemma 43 forces (x,1,0) and (x,0,1) into E for
0 < x < min H, hence 010, 001 ∈ E; together with 111 these are three vertices pairwise at distance √2, so E = P₀₁₁ by
Lemma 35, and P₀₁₁ contains e₁₁ — a contradiction. So E contains e₁₁, and since permuting the coordinates fixes P₀₀₀
and 111, E also contains the edges from 101 and from 110 to 111. Thus E contains 111 and its three neighbours, and
E = P₁₁₁ by Lemma 35. The translate K₁⁰ = Q + t has to cover the triangles {q_a + q_b > 1} of the faces x_j = 0 and
{q_a + q_b < 1} of the faces x_j = 1, which P₀₀₀ ∪ P₁₁₁ leaves free (Example 33); this forces t = 0, and Example 33
shows that (Q, P₀₀₀, P₁₁₁) is not a limit of coverings. ∎

In case (II) the first-order data of the cube near Q give more.

**Lemma 46 (two free vertices at distance √2).** In the situation of Lemma 44 with K₁⁰ = Q, let u, w be vertices
outside M ∪ E at distance √2, and let e_c be the coordinate direction in which they agree. Then λ = 0 and W = d e_c
for some d ≠ 0 (an infinitesimal translation), and every vertex outside M ∪ E lies in the face x_c = 1 if d > 0 and
in the face x_c = 0 if d < 0.

*Proof.* By symmetry u = 000, w = 011, c = 1. The x-edges from u and w are diagonally opposite. As in the proof of
Lemma 44, all points of these two edges near x = 0 satisfy the face conditions weakly: for x in an interval I of
positive length, −W₂(x,0) ≥ λ/2 and −W₃(x,0) ≥ λ/2 at (x,0,0), and W₂(x,1) ≥ λ/2 and W₃(x,1) ≥ λ/2 at (x,1,1). For
the rigid motion W, W₂(x,1) = W₂(x,0) − Ω₁ and W₃(x,1) = W₃(x,0) + Ω₁. Hence Ω₁ ≤ W₂(x,0) − λ/2 ≤ −λ and
Ω₁ ≥ λ/2 − W₃(x,0) ≥ λ, so λ = 0, Ω₁ = 0 and W₂(x,0) = W₃(x,0) = 0 on I. Since
W₂(x,0) = D₂ + Ω₃(x − 1/2) and W₃(x,0) = D₃ − Ω₂(x − 1/2) when Ω₁ = 0, also Ω₂ = Ω₃ = D₂ = D₃ = 0. So W = D₁e₁, and
D₁ ≠ 0 because (W, λ) ≠ (0, 0). A vertex v outside M ∪ E satisfies n₁(v)D₁ ≥ 0. ∎

**Proposition 47 (case (II): what is left).** In the situation of Lemma 44 with K₁⁰ = Q and case (II), with F the
face x = 0, up to symmetry (and exchanging M and E) the vertex sets of M and E are one of:
(1) all of F and all of F';
(2) a path of three vertices of F, and all of F';
(3) a diagonal of F, and all of F'; then λ = 0 and W = d e₁ with d < 0;
(4) the paths {000, 001, 010} and {100, 101, 111}; then λ = 0 and W = d e₂ with d > 0.

*Proof.* If M has all of F, E has a diagonal of F': all of F' (1), three vertices of F' (2, with M and E exchanged
and x ↦ 1 − x), or exactly a diagonal (3, likewise). If M has a path of three vertices missing u ∈ F, the x-edge at u
forces u + e₁ ∈ E. If E has all of F', this is (2). If E has exactly a diagonal of F' (through u + e₁), the vertices
outside M ∪ E are u and the other diagonal of F', three vertices of one class at pairwise distance √2: Lemma 46
applied to the two vertices in F' gives W = d e₁, and applied to u and one of them gives W = d' e₂ or d' e₃, so W = 0,
which is excluded. If E has a path of three vertices missing w ∈ F', w ≠ u + e₁, the vertices outside are u and w: at
distance √2 this is (4) up to symmetry, with Lemma 46; antipodal, Lemma 44 gives λ = 0 and W = Ω × (p − m) with
Ω ≠ 0 parallel to w − u. In that last case, by symmetry u = 011, w = 100 and Ω = ω(1, −1, −1); on the face x = 1 then
W₁ = ω(y − z), which is negative at points of that face arbitrarily close to w, so w is in the closure of the set of
points eventually outside K₁ⁿ, hence in M ∪ E — a contradiction. Finally, if M has exactly a diagonal of F, the two
other vertices of F force the opposite diagonal of F' (of the other class) into E; if E has nothing more, the four
vertices outside form a class (excluded by Lemma 44); if E has three vertices of F', the vertices outside are three
of one class, excluded as above; if E has all of F', this is (3), with Lemma 46 for the two vertices of F outside. ∎

In (3) and (4) the first-order motion of the cube near Q is a translation, so two directions carry no first-order
information. They carry it at the next order:

**Lemma 48 (the next order).** In the situation of Lemma 32 suppose λ = 0, and let J ≠ ∅ be the set of directions j
with W_j ≡ 0 on Q (J ≠ {1, 2, 3} since (W, λ) ≠ (0, 0)). Then after passing to a subsequence there are an
infinitesimal rigid motion W' and λ' ∈ [0, 1] such that λ' and the W'_j (j ∈ J) are not all zero and, for j ∈ J, a
point p on the face x_j = 0 with W'_j(p) > −λ'/2, or on the face x_j = 1 with W'_j(p) < λ'/2, lies outside Kⁿ for all
large n (uniformly on compact subsets of these sets).

*Proof.* Let ωₙ → 0 be the rotation vector of Rₙ and δₙ = Rₙᵀ(cₙ − m), so that
Wₙ(p) = ωₙ × r + δₙ + qₙ(r) with r = p − m and a quadratic remainder qₙ(r) = O(|ωₙ|·|ωₙ × r|). Put
ε'ₙ = max(max_{j∈J} sup_Q |Wₙ,j|, 1 − sₙ); then ε'ₙ/εₙ → 0. For j ∈ J the component Wₙ,j is an affine function of r
whose coefficients of r_k, k ≠ j, are ±ωₙ,l (l ∉ {j, k}) up to O(|ωₙ|²), and the oscillation of an affine function
over Q is the sum of the absolute values of its coefficients; hence |ωₙ,k| ≤ 3ε'ₙ for all k ≠ j, j ∈ J, for large n,
and qₙ,j = o(ε'ₙ). Pass to a subsequence along which these components of ωₙ/ε'ₙ and δₙ,j/ε'ₙ (j ∈ J) converge, and
let Ω' and D' have these limits as components (the other components, which do not enter, set to 0). Then
Wₙ,j/ε'ₙ → W'_j := D'_j + (Ω' × r)_j uniformly for j ∈ J, (1 − sₙ)/ε'ₙ → λ', and one of the W'_j or λ' has sup norm 1.
The face conditions follow as in Lemma 32. ∎

**Corollary 49.** Cases (3) and (4) of Proposition 47 do not occur.

*Proof.* In (3), W = d e₁ and λ = 0, so J = {2, 3}. The vertices 000 and 011 lie outside M ∪ E, so the points of the
x-edges from them near x = 0 lie outside the closure of the set of points eventually outside K₁ⁿ, and they satisfy
the face conditions of Lemma 48 weakly. The computation in the proof of Lemma 46 uses only the second and third
components of a rigid motion and λ; with (W', λ') in place of (W, λ) it gives λ' = 0 and W'₂ ≡ W'₃ ≡ 0, which is
excluded. In (4), W = d e₂ and J = {1, 3}; the same computation for the y-edges from 011 and 110 near y = 1 (a
diagonal pair) gives λ' = 0 and W'₁ ≡ W'₃ ≡ 0. ∎

So in the limit with exactly one translate of Q only the cases (1) and (2) of Proposition 47 are left: the two turned
cubes contain two opposite faces F, F' of Q, or one contains F' and the other exactly a path of three vertices of F;
the first-order data of the cube near Q are further restricted by Proposition 39 and Corollary 40. In both cases E
contains F', so every chord parallel to e₁ has an endpoint in E, and Lemma 43 asks only that every chord parallel to
e₂ or e₃ have an endpoint in M ∪ E. For case (1) the x-edges give the following structure (Proposition 53 below
excludes case (1) altogether).

**Lemma 50 (the x-edges in case (1)).** In case (1) of Proposition 47 (M ⊇ F = {x = 0}, E ⊇ F' = {x = 1}) write
M ∩ e = [0, r_e] and E ∩ e = [1 − ρ_e, 1] for the four x-edges e = e_ab = {(x, a, b)}, and G_e = (r_e, 1 − ρ_e) (empty if
r_e + ρ_e ≥ 1). Then the four open intervals G_e are pairwise disjoint, G₀₀ ∪ G₁₁ and G₁₀ ∪ G₀₁ are not empty, and the
point of e at a height in G_e satisfies its two face conditions of Lemma 32 weakly.

*Proof.* M meets e₀₀ and e₁₁ at the height 0, so r₀₀ + r₁₁ < 1 by Lemma 34; likewise ρ₀₀ + ρ₁₁ < 1, so the two edges
are not both covered and G₀₀ ∪ G₁₁ ≠ ∅; the same for e₁₀, e₀₁. The points over ∪ G_e lie outside M ∪ E, hence
outside the closure of U, and satisfy the face conditions weakly. Lemma 43 says that at every height one diagonal pair
is covered, i.e. (G₀₀ ∪ G₁₁) ∩ (G₁₀ ∪ G₀₁) = ∅. If G₀₀ ∩ G₁₁ were not empty, it would be an interval on which the
cube near Q keeps (x,0,0) and (x,1,1); the computation in the proof of Lemma 46 gives λ = 0 and W = d e₁, and then the
same computation with the data of Lemma 48 (J = {2, 3}) gives λ' = 0 and W'₂ ≡ W'₃ ≡ 0, which is excluded. Likewise
G₁₀ ∩ G₀₁ = ∅. ∎

With P(x) = (W₂(x,0), W₃(x,0)) and ω = Ω₁, the face conditions put P(x) for x ∈ G_e in a quarter-plane:
P ∈ {α ≤ −λ/2, β ≤ −λ/2} on G₀₀, {α ≥ λ/2, β + ω ≤ −λ/2} on G₁₀, {α − ω ≤ −λ/2, β ≥ λ/2} on G₀₁ and
{α − ω ≥ λ/2, β + ω ≥ λ/2} on G₁₁ (when W₂, W₃ do not vanish identically). For λ > 0 the four quarter-planes are
pairwise disjoint, and P is affine in x, so the sets of x where P lies in each of them are disjoint intervals, met in
an order compatible with a straight line; when |ω| < λ/2 the quarter-planes lie in the four open quadrants and P meets
at most three of them. (An earlier version claimed this for all ω; it is false: for ω = 3λ the line α = x,
β = 2.5(x − 2) in units of λ meets all four.) Case (1) needs none of this: it is excluded by the following bound on
the reaches of a cube that contains a face, sharper than Lemma 34.

**Lemma 51 (corner law).** Let K be a closed unit cube that contains the face F = {x = 0} of Q and is not a translate
of Q, and write K ∩ e_ab = [0, r_ab] for the x-edges e_ab = {(x, a, b)}. For every corner p of F, with neighbours
p′, p″ in F, r_p + min(r_p′, r_p″) < 1.

*Proof.* By the symmetries of Q that fix F we may take p = 00; put x = r₀₀, η = r₁₀, ζ = r₀₁. The edges e₁₀ and e₀₁
are diagonally opposite and K meets both at the height 0, so η + ζ < 1 by Lemma 34, and the claim holds if
x ≤ max(η, ζ). Suppose that x > max(η, ζ) and x + min(η, ζ) ≥ 1, and put t = 1 − x. Then t ≤ min(η, ζ) < x, so
t < 1/2 < x, and t > 0, as K does not contain 100 together with the four vertices of F (Lemma 35). K contains F,
(x, 0, 0) and, by convexity, (t, 1, 0) and (t, 0, 1). Let u_k be the axes of K with signs chosen so that
α_k = u_k·e₁ ≥ 0, put β_k = u_k·e₂, γ_k = u_k·e₃, and write a⁺ = max(a, 0), a⁻ = max(−a, 0). The projections of the
points of K onto u_k lie in an interval of length 1, and the smallest projection of a corner of F is that of 000 minus
(β_k⁻ + γ_k⁻). So for every k

    (A) α_k x + β_k⁻ + γ_k⁻ ≤ 1,   (B) α_k t + β_k⁺ + γ_k⁻ ≤ 1,   (C) α_k t + β_k⁻ + γ_k⁺ ≤ 1,   (W) |β_k| + |γ_k| ≤ 1.

Case 1: some α_k = 0. Then (β_k, γ_k) is a unit vector with |β_k| + |γ_k| ≤ 1, so u_k = ±e₂ or ±e₃. If u_k = ±e₂,
K ⊇ F forces the y-range of K to be [0, 1], and all sections of K by the planes y = const, 0 ≤ y ≤ 1, are the same
square; so η = x. If u_k = ±e₃, likewise ζ = x. Both contradict x > max(η, ζ).

Case 2: all α_k > 0. If β_k, γ_k ≤ 0, (A) gives 1 − α_k² = β_k² + γ_k² ≤ (|β_k| + |γ_k|)² ≤ (1 − α_k x)², i.e.
α_k ≥ 2x/(1 + x²). If β_k ≥ 0 ≥ γ_k or β_k ≤ 0 ≤ γ_k, (B) or (C) gives in the same way α_k ≥ 2t/(1 + t²). If
β_k, γ_k ≥ 0, (B), (C) and (W) put (β_k, γ_k) in the polygon 0 ≤ β, γ ≤ M := 1 − α_k t, β + γ ≤ 1, on which
β² + γ² ≤ M² + (1 − M)² because M ≥ 1/2; so 1 − α_k² ≤ 1 − 2α_k t + 2α_k²t², i.e. α_k ≥ 2t/(1 + 2t²). As
2x/(1 + x²) increases on [0, 1] and x > t, every axis has α_k ≥ 2t/(1 + 2t²).
(2a) Some axis u_k has β_k, γ_k ≤ 0. Then 1 − α_k² ≤ 1 − (2x/(1 + x²))² = ((1 − x²)/(1 + x²))², and
(1 − x²)/(1 + x²) = t(2 − t)/(2 − 2t + t²). Another axis u_j has α_j ≥ 2t/(1 + 2t²), and
2t/(1 + 2t²) > t(2 − t)/(2 − 2t + t²) is equivalent to p(t) = 2 − 3t − 2t² + 2t³ > 0, which holds on [0, 1/2]
because p′(t) = −3 − 4t + 6t² < 0 there and p(1/2) = 1/4. So α_k² + α_j² > 1, which contradicts Σ_k α_k² = 1.
(2b) No axis has β_k, γ_k ≤ 0. As Σ_k α_kβ_k = 0 with all α_k > 0 (and the β_k not all 0), some β_k < 0, so γ_k > 0;
likewise some γ_l < 0 and β_l > 0; and Σ_j β_jγ_j = 0 gives β_mγ_m > 0 for the third index m, so β_m, γ_m > 0. Write
u_k = (A, −B, G) and u_l = (a, b, −g) with A, B, G, a, b, g > 0. The rows of the orthogonal matrix with columns
u_k, u_l, u_m are orthonormal: B² + b² + β_m² = 1, G² + g² + γ_m² = 1, β_mγ_m = BG + bg, and the first row is ± the
cross product of the other two, (bγ_m + gβ_m, Gβ_m + Bγ_m, Bg − bG); as A > 0 the sign is +, so α_m = Bg − bG > 0.
(W) for u_m gives (β_m + γ_m)² ≤ 1, which by these relations reads (B − G)² + (b − g)² ≥ 1. If B ≥ G and b > g, then
also 1 ≥ B² + b², so G(G − 2B) + g(g − 2b) ≥ 0, although both terms are negative; symmetrically (with 1 ≥ G² + g²)
G > B and g ≥ b is impossible, and G > B, b > g would give α_m < 0. So B ≥ G, g ≥ b, and
B² + g² ≥ (B − G)² + (g − b)² ≥ 1. Now (A) for u_k and u_l gives x ≤ (1 − B)/A and x ≤ (1 − g)/a, and (W) gives
A² = 1 − B² − G² ≥ 1 − B² − (1 − B)² = 2B(1 − B) and a² ≥ 2g(1 − g). With N = max(B, g) ≥ 1/√2 this gives
x ≤ √((1 − N)/(2N)) ≤ √((√2 − 1)/2) < 1/2, a contradiction. ∎

**Corollary 52 (plane-sum law).** For K as in Lemma 51,
max(r₀₀, r₁₀) + max(r₀₁, r₁₁) < 1 or max(r₀₀, r₀₁) + max(r₁₀, r₁₁) < 1: for one of the directions e₃, e₂, the farthest
reaches in the two planes perpendicular to it that contain x-edges add up to less than 1.

*Proof.* If both fail, there are corners p, p′ of F with different z-coordinates and r_p + r_p′ ≥ 1, and corners q, q′
with different y-coordinates and r_q + r_q′ ≥ 1. Diagonal pairs are excluded by Lemma 34, so {p, p′} is {00, 01} or
{10, 11} and {q, q′} is {00, 10} or {01, 11}. The two pairs share a corner c, and r_c + r_c′ ≥ 1 for both neighbours
c′ of c, against Lemma 51. ∎

The bound is sharp: for the prism along e₂ turned by θ (6.7) the plane sums in the direction e₃ are
(1 − T)/(1 + T) + T = (1 + T²)/(1 + T) < 1 (T = tan(θ/2)), which tends to 1 as θ → 0 or θ → π/2. `cornerlaw.py`
evaluates every step of the proof of Lemma 51 on random frames (the largest reach along an edge has a closed form
for a given frame, since the three slabs of the cube can be moved independently).

**Proposition 53 (two opposite faces).** If exactly one of the limit cubes of a sequence of coverings is a translate
of Q (Lemma 43), the other two, M and E, do not contain two opposite faces of Q. In particular case (1) of
Proposition 47 does not occur.

*Proof.* Suppose M ⊇ F = {x = 0} and E ⊇ F′ = {x = 1}, and write M ∩ e_ab = [0, r_ab], E ∩ e_ab = [1 − ρ_ab, 1] and
G_ab = (r_ab, 1 − ρ_ab) as in Lemma 50. The chords of Q parallel to e₂ or e₃ in the faces y = 0, y = 1, z = 0, z = 1
join points at the same height of two adjacent x-edges, so by Lemma 43 the gaps of adjacent x-edges are disjoint:
G₀₀ ∩ G₁₀ = G₀₁ ∩ G₁₁ = G₀₀ ∩ G₀₁ = G₁₀ ∩ G₁₁ = ∅. Corollary 52 applies to M and, after the reflection x ↦ 1 − x,
to E. Suppose that M satisfies it in the direction e₃: P_c = max(r₀c, r₁c) (c = 0, 1) have P₀ + P₁ < 1. If E does
too, with Π_c = max(ρ₀c, ρ₁c), then G₀₀ and G₁₀ both contain (P₀, 1 − Π₀), so P₀ + Π₀ ≥ 1; likewise P₁ + Π₁ ≥ 1, and
the four numbers add up to at least 2, a contradiction. If E satisfies it in the direction e₂, with
Π′_c = max(ρ_c0, ρ_c1) and Π′₀ + Π′₁ < 1, then G_ab ⊇ (P_b, 1 − Π′_a); call ab *closed* if P_b + Π′_a ≥ 1. Two open
intervals with a common endpoint are disjoint only if one of them is empty, so 00 or 10 is closed (G₀₀ ∩ G₁₀ = ∅),
01 or 11 is closed, 00 or 01 is closed, and 10 or 11 is closed. But 00 and 11 are not both closed, as
P₀ + Π′₀ + P₁ + Π′₁ < 2, and neither are 10 and 01: if 00 is closed, then 11 is not, so 01 is, so 10 is not, and then
neither 10 nor 11 is closed; if 00 is not closed, 10 and 01 both are. The cases with M in the direction e₂ are the
same with y and z exchanged. ∎

So when K₁⁰ = Q is the only translate of Q among the limit cubes, only case (2) of Proposition 47 is left: one turned
cube contains the face {x = 1} and the other exactly the vertices 000, 001, 010 (up to symmetry). Proposition 53 uses
only Lemma 9, through Lemma 43, and no first-order data. The same argument excludes case (2) as soon as the path cube M
satisfies Corollary 52 with r₁₁ replaced by the largest height of M ∩ e₁₁ (0 if M misses e₁₁). When M misses e₁₁, this
needs only the corner law at 000:

**Lemma 54 (corner law for a path cube).** Let K be a closed unit cube that contains 000, 010 and 001, is not a
translate of Q and does not contain 100, and let r_ab be its reach along the x-edge e_ab from x = 0 (ab = 00, 10, 01).
Then r₀₀ + min(r₁₀, r₀₁) < 1. (For P₀₀₀, which contains 100, the sum is 1.)

*Proof* (computer-assisted). With the axes u_k signed so that α_k ≥ 0 and β_k, γ_k, m_k = max(β_k⁻, γ_k⁻) as in
Lemma 51, the width of {000, 010, 001} in the direction u_k is max(|β_k|, |γ_k|, |β_k − γ_k|), so the three points fit
exactly when |β_k − γ_k| ≤ 1 for all k; pushing each slab of K as far in the direction +e₁ as they allow (the three
slabs move independently) gives the largest reaches for the frame of K,
x = min_k (1 − m_k)/α_k, η = min_k (1 − m_k − β_k)/α_k, ζ = min_k (1 − m_k − γ_k)/α_k (axes with α_k > 0; capped at 1).
If K has the frame of P₀₀₀, the axes (2, −1, 2)/3 and (2, 2, −1)/3 give ζ = η = 0, and r₀₀ < 1 because K ≠ P₀₀₀
(Lemma 35). Otherwise it suffices to show x + min(η, ζ) < 1 for the cube K* of this frame in the extreme position;
K* is not a translate of Q. By Lemma 34, η + ζ < 1, so as in Lemma 51 we may assume x > max(η, ζ) and
x + min(η, ζ) ≥ 1, put t = 1 − x, and seek a contradiction; then 0 < t < 1/2 (x = 1 would put 100 into K*, and K*
would be P₀₀₀ by Lemma 35), and K* contains (x, 0, 0), (t, 1, 0), (t, 0, 1). For every k this gives

    (A) α_k x + m_k ≤ 1,   (B) α_k t + max(β_k, 0, β_k − γ_k) ≤ 1,   (C) α_k t + max(γ_k, 0, γ_k − β_k) ≤ 1,
    (H) |β_k − γ_k| ≤ 1.

(a) `pathlaw.py` runs a branch and bound over all rotations (quaternion charts and outward-rounded interval arithmetic
as for Lemmas 25 and 27). Every box of rotations is either excluded (the three points do not fit, or upper bounds give
x + min(η, ζ) < 1, or x < 1/2, when Lemma 34 gives min(η, ζ) < 1/2), or lies in the regime Reg(1/10) (after a
permutation of the axes all off-diagonal entries of the frame are at most 1/10 in absolute value; Step Q), or in one of
the boxes of Step P around the frames of P₀₀₀.
(b) Step P. For each rotation q₀ of a frame of P₀₀₀ and each chart that contains it (32 pairs), on the box
q₀ + [−1/1024, 1/1024]³ of chart coordinates the axes keep the roles they have at q₀, u₁ ≈ (1, −2, −2)/3,
u₂ ≈ (2, −1, 2)/3, u₃ ≈ (2, 2, −1)/3, with α_k > 0, and since m_k ≥ max(−β_k, −γ_k),
x ≤ (1 + β₁)/α₁, (1 + γ₁)/α₁, (1 + β₂)/α₂, (1 + γ₃)/α₃, η ≤ (1 + γ₃ − β₃)/α₃, ζ ≤ (1 + β₂ − γ₂)/α₂.
These six functions are smooth on the box and equal 1, 1, 1, 1, 0, 0 at q₀ (exactly). With interval enclosures G_f
of their gradients over the box (forward differentiation in interval arithmetic), the mean value theorem gives
x + min(η, ζ) ≤ 1 + H(q − q₀), where H(v) is the minimum over the four bounds for x of max_{g∈G_f} g·v plus the minimum
of the same expressions for η and ζ; H is positively homogeneous, and it is negative on the surface |v|_∞ = 1 (by
subdivision; each max_{g∈G_f} g·v is convex, so its maximum on a square is at a corner). So x + min(η, ζ) < 1 on the
box except at q₀. (At first order, in rotation coordinates ω about P₀₀₀, the bounds for x drop by at least
(3/2) max(|ω₂|, |ω₃|), and the bounds for η and ζ have gradients ∓(3/2)e₁, so that the three points fit only if ω₁ is
of second order.)
(c) Step Q. Let the frame lie in Reg(ε), ε = 1/10, numbered so that u_k is close to ±e_k: |β₁|, |γ₁|, α₂, |γ₂|, α₃,
|β₃| ≤ ε and α₁, |β₂|, |γ₃| ≥ d := √(1 − 2ε²). Put δ₂ = 1 − |β₂| = (α₂² + γ₂²)/(1 + |β₂|),
δ₃ = 1 − |γ₃| = (α₃² + β₃²)/(1 + |γ₃|) and κ = 1/(1 + d − ε). If β₂γ₂ < 0, (H) gives |γ₂| ≤ δ₂, hence |γ₂| ≤ κα₂²;
likewise |β₃| ≤ κα₃² if β₃γ₃ < 0.
(Q1) β₂ < 0 is impossible. (A) for u₂ (m₂ ≥ |β₂|) gives α₂x ≤ δ₂; with x > 1/2 this forces γ₂ ≠ 0 and
α₂ < c₁γ₂², c₁ = 2/(1 + d − 2ε). If γ₂ > 0, then |γ₂| ≤ κα₂² < κc₁²γ₂⁴, impossible as |γ₂| ≤ ε; so γ₂ < 0. If
γ₃ < 0, the same argument for u₃ gives β₃ < 0, and then α₂α₃ + β₂β₃ + γ₂γ₃ > 0, against u₂ ⊥ u₃; so γ₃ > 0.
Orthogonality now gives |β₂|β₃ < α₂α₃. If β₃ ≥ 0, it gives |γ₂| ≤ α₂α₃/γ₃ ≤ εα₂/d, against α₂ < c₁γ₂²; so
β₃ < 0, |β₃| ≤ κα₃², |γ₂| ≤ (α₂α₃ + κα₃²)/d, and with α₂ < c₁γ₂² this gives α₂ < c₂α₃⁴ with
c₂ = 2c₁κ²/(d² − 2c₁ε³) (and α₃ > 0). Then α₁γ₁ = α₂|γ₂| − α₃γ₃ < 0, so (A) for u₁ gives
x ≤ 1/α₁ − (α₃γ₃ − α₂|γ₂|)/α₁², and (C) for u₃ gives t ≤ δ₃/α₃ ≤ α₃(1 + κ²ε²)/(1 + d). The orthogonality relations
bound β₁² + γ₁² by G_Aα₃², and the convexity of (1 − u)^(−1/2) gives 1/α₁ ≤ 1 + h_Aα₃²; together
x + t ≤ 1 − α₃m_A with m_A = d − (1 + κ²ε²)/(1 + d) − h_Aε − c₂ε⁴/d² > 0.43, a contradiction.
(Q2) γ₃ < 0 is impossible: exchange y and z.
(Q3) β₂ > 0 and γ₃ > 0. If γ₂ ≥ 0 and β₃ ≥ 0, the orthogonality of u₂ and u₃ (a sum of nonnegative terms) forces
γ₂ = β₃ = 0 and α₂α₃ = 0, so u₂ = e₂ or u₃ = e₃, and K* is a prism with η = x or ζ = x, against x > max(η, ζ).
Otherwise, after exchanging y and z if necessary, γ₂ < 0; then α₂ > 0, and (B) for u₂ reads
α₂t + β₂ + |γ₂| ≤ 1, which as in Lemma 51 gives α₂ ≥ 2t/(1 + t²), so t ≤ t₁ < 0.0502 because α₂ ≤ ε. If β₁ < 0 and
γ₁ < 0, (A) for u₁ reads α₁x + max(|β₁|, |γ₁|) ≤ 1, so 1 − α₁² ≤ 2(1 − α₁x)², i.e. α₁ ∉ (a₋(x), a₊(x)) with
a± = (2x ± √(2x² − 1))/(1 + 2x²); as α₁ ≥ d > a₋(x) for x ≥ 1 − t₁, α₁ ≥ a₊(x), and
a₊(1 − t)² + (2t/(1 + t²))² > 1 for 0 < t ≤ 1/19 contradicts α₁² + α₂² ≤ 1. If γ₁ ≥ 0, then
α₃γ₃ ≤ α₂|γ₂| ≤ κα₂³, so α₃ ≤ κα₂³/d, β₁ < 0 with |β₁| ≥ α₂(d − κε³/d)/α₁, and (A) for u₁ with (B) for u₂ give
x + t ≤ 1 − α₂m_B, m_B = d − κε³/d − (1 + κ²ε²)/(1 + d) − h_Bε > 0.43. If β₁ ≥ 0, then α₃β₃ ≤ −α₂β₂ < 0, so u₃
is mixed, α₂ ≤ κα₃³/d and γ₁ < 0, and the same bound holds with u₃ and α₃ in place of u₂ and α₂. ∎
(`pathlaw.py` also checks the constants of Step Q exactly, with rational square-root bounds, and the inequality for
a₊ in interval arithmetic.)

**Proposition 55 (the path cube meets the edge through the free vertex).** In case (2) of Proposition 47 (E ⊇ {x = 1},
the vertices of Q in M are exactly 000, 010, 001), M meets the x-edge e₁₁ = {(x, 1, 1)}.

*Proof.* Suppose M ∩ e₁₁ = ∅. Write M ∩ e_ab = [0, r_ab] for ab = 00, 10, 01 and put r₁₁ = 0; the points of e₁₁ outside
E form the interval [0, 1 − ρ₁₁), which contains (r₁₁, 1 − ρ₁₁). As in Proposition 53, Lemma 43 makes these gaps on
adjacent x-edges disjoint, E satisfies Corollary 52, and the argument there needs only that M satisfies
max(r₀₀, r₁₀) + max(r₀₁, r₁₁) < 1 or max(r₀₀, r₀₁) + max(r₁₀, r₁₁) < 1, i.e. max(r₀₀, r₁₀) + r₀₁ < 1 or
max(r₀₀, r₀₁) + r₁₀ < 1. If r₀₀ ≤ r₁₀ the first holds and if r₀₀ ≤ r₀₁ the second, because r₁₀ + r₀₁ < 1
(Lemma 34); otherwise Lemma 54 says that r₀₀ + min(r₁₀, r₀₁) < 1, which is one of the two. ∎

So case (2) is left only with M ∩ e₁₁ = [p, q], 0 < p ≤ q < 1. There the argument of Proposition 53 works as soon as
M satisfies the plane-sum law with r₁₁ replaced by q. The following lemma gives it.

**Lemma 56 (the laws with q).** Let K be a closed unit cube that contains 000, 010 and 001, is not a translate of Q
and meets the x-edge e₁₁ = {(x, 1, 1)}. Let r_ab be its reach along e_ab from x = 0 (ab = 00, 10, 01) and
q = max{x : (x, 1, 1) ∈ K}. Then

    (D2) r₀₀ + q < 1,   (C10) r₁₀ + min(r₀₀, q) < 1,   (C01) r₀₁ + min(r₀₀, q) < 1,   (C11) q + min(r₁₀, r₀₁) < 1.

*Proof* (computer-assisted, with a local step by hand). K is convex and contains 000, 010, 001, so it contains
(x, a, b) for 0 ≤ x ≤ r_ab, and (x, 1, 1) ∈ K for x = q. A finite point set lies in some unit cube with the frame of K
exactly when its width along each axis of K is at most 1. So each law fails exactly when one of these point sets fits
in a unit cube of the frame of K:

    D2:  000, 010, 001, (1 − b, 0, 0), (b, 1, 1)                    for some b ∈ [0, 1];
    C11: 000, 010, 001, (b, 1, 0), (b, 0, 1), (1 − b, 1, 1)         for some b ∈ [0, 1];
    C10: 000, 010, 001, (b, 0, 0), (1 − b, 1, 0), (h, 1, 1)         for some 0 ≤ b ≤ h ≤ 1.

(For C10: if r₁₀ + min(r₀₀, q) ≥ 1, take b = 1 − r₁₀ ≤ min(r₀₀, q) and h = q; conversely such points give
r₀₀ ≥ b, r₁₀ ≥ 1 − b and q ≥ h ≥ b. The others are the same.) C01 is C10 with y and z exchanged.
(a) `qlaw.py` runs a branch and bound over all rotations (quaternion charts and outward-rounded interval arithmetic
as for Lemmas 25, 27 and 54) and over b: a box is excluded if the width conditions, as lower bounds linear in b and h,
have no solution, and accepted if it lies in Reg(1/10). Every box is excluded or accepted. So, up to the symmetry
y ↔ z, it remains to prove the laws for frames in Reg(ε), ε = 1/10.
(b) Step Q. Number and sign the axes u_k of K so that the orthogonal matrix O = (o_jk) with columns u_k = (o_1k, o_2k,
o_3k) has |o_jk| ≤ ε for j ≠ k; then o_kk ≥ d := √(1 − 2ε²), and δ_k := 1 − o_kk. K = {p : α_k ≤ u_k·p ≤ α_k + 1}, and
the three points give α_k ≤ min(0, o_2k, o_3k) and α_k + 1 ≥ max(0, o_2k, o_3k). Put s = o₁₂, t = o₁₃ and
θ = max(|s|, |t|) ≤ ε. If θ = 0, the facts below give O = I and K is a translate of Q; so θ > 0.
(F1) The width of {000, 010, 001} along u₂ is at most 1, so o₃₂ ≥ o₂₂ − 1 = −δ₂; likewise o₂₃ ≥ −δ₃. As u₂ ⊥ u₃,
o₂₂o₂₃ + o₃₃o₃₂ = −st. Put ρ = max(|o₂₃|, |o₃₂|) and δ = max(δ₂, δ₃). If o₂₃, o₃₂ ≥ 0, then ρ ≤ θ²/d; if one of them is
negative, it is at least −δ, and the identity bounds the other by (θ² + δ)/d. As δ₂ = (s² + o₃₂²)/(1 + o₂₂) and
δ₃ = (t² + o₂₃²)/(1 + o₃₃), δ ≤ (θ² + ερ)/(1 + d), and so ρ ≤ C_ρθ², C_ρ = (2 + d)/(d(1 + d) − ε). Then
δ₂ ≤ (s² + λθ²)/(1 + d) with λ = C_ρ²ε², δ₂ ≤ κθ², and the same for δ₃ and t, κ = (1 + λ)/(1 + d). Also
o₂₂o₂₃ = −st − o₃₃o₃₂ ≤ −st + δ₂, so o₂₃ ≤ max(0, −st + δ₂)/d.
(F2) u₁ ⊥ u₂, u₃ gives o₂₁ = −(o₁₁s + o₃₁o₃₂)/o₂₂ and o₃₁ = −(o₁₁t + o₂₁o₂₃)/o₃₃, hence |o₂₁|, |o₃₁| ≤ C_aθ with
C_a = (1 + C_ρε²)/d, δ₁ = (o₂₁² + o₃₁²)/(1 + o₁₁) ≤ C_δ₁θ² with C_δ₁ = 2C_a²/(1 + d), and, from
o₂₁ + s = (s(o₂₂ − o₁₁) − o₃₁o₃₂)/o₂₂, |o₂₁ + s|, |o₃₁ + t| ≤ C₁θ² with C₁ = ε(max(C_δ₁, κ) + C_aC_ρ)/d.
(V) Reach bounds. Along u₁, a point (x, a, b) ∈ K has x ≤ (1 − M⁺ − a o₂₁ − b o₃₁)/o₁₁ with M⁺ = max(0, −o₂₁, −o₃₁), and
since the reaches are at most 1, every point (x, a, b) of K on an x-edge has x ≤ 1 − M⁺ − a o₂₁ − b o₃₁ + δ₁ (V1).
Along u₂ (with max(0, o₂₂, o₃₂) = o₂₂): if s > 0, then r₁₀ ≤ δ₂/s and q ≤ δ₂/s; if s < 0, then r₀₀ ≤ δ₂/|s| and
r₀₁ ≤ (δ₂ + o₃₂)/|s| (V2). Along u₃ the same with y, z exchanged: if t > 0, then r₀₁, q ≤ δ₃/t; if t < 0, then
r₀₀ ≤ δ₃/|t| and r₁₀ ≤ (δ₃ + o₂₃)/|t| (V3).
The laws. D2 and C11 are symmetric under y ↔ z, so for them we may take |t| = θ.
D2, t = θ: q ≤ κθ, and r₀₀ ≤ 1 − M⁺ + δ₁ with M⁺ ≥ −o₃₁ ≥ θ − C₁θ², so r₀₀ + q ≤ 1 − θ(1 − κ − (C₁ + C_δ₁)ε).
D2, t = −θ: r₀₀ ≤ κθ and q ≤ 1 − o₃₁ + δ₁ ≤ 1 − θ + (C₁ + C_δ₁)θ² (V1 with M⁺ ≥ −o₂₁); the same bound.
C11, t = θ: q, r₀₁ ≤ κθ, so q + r₀₁ ≤ 2κε. C11, t = −θ: q ≤ 1 − θ + (C₁ + C_δ₁)θ² as before. If s ≤ θ/5, then
−st + δ₂ ≤ θ²(1/5 + (1/25 + λ)/(1 + d)) (for s < 0 use s² ≤ |s|θ), so r₁₀ ≤ (δ₃ + o₂₃)/θ ≤ θ(κ + (1/5 + (1/25 + λ)/
(1 + d))/d); if s ≥ θ/5, then r₁₀ ≤ δ₂/s ≤ (s + λθ²/s)/(1 + d) ≤ θ(1 + 5λ)/(1 + d).
C10 (four cases, as θ = |s| or |t|). t = θ: min(r₀₀, q) ≤ q ≤ κθ; if s ≤ θ/4, r₁₀ ≤ 1 − M⁺ − o₂₁ + δ₁ ≤
1 − θ + θ/4 + (2C₁ + C_δ₁)θ²; if s ≥ θ/4, r₁₀ ≤ θ(1 + 4λ)/(1 + d). t = −θ: r₀₀ ≤ κθ and r₁₀ ≤ (δ₃ + o₂₃)/θ ≤
(κ + C_ρ)θ. s = θ: r₁₀, q ≤ κθ. s = −θ: r₀₀ ≤ κθ and r₁₀ ≤ 1 − o₂₁ + δ₁ ≤ 1 − θ + (C₁ + C_δ₁)θ².
C01 follows from C10 by y ↔ z.
In each case the sum is at most 1 − mθ with a margin m > 0 computed in exact rational arithmetic by `qlaw.py` (with a
rational lower bound for d): C_ρ ≤ 1.599, λ ≤ 0.0256, κ ≤ 0.516, C_a ≤ 1.027, C_δ₁ ≤ 1.059, C₁ ≤ 0.273, and the nine
margins are at least 0.074 (C10 with t = θ, s ≤ θ/4), 0.116 (C11 with t = −θ, s ≤ θ/5) and more in the other
cases. ∎

`qlaw.py` also evaluates every inequality of Step Q on random frames near Q and the four laws on random frames and
positions (floating point; a check of the write-up, not part of the proof).

**Proposition 57 (case (2) does not occur).** In a limit of coverings with exactly one translate of Q among the limit
cubes, case (2) of Proposition 47 (E ⊇ {x = 1}, the vertices of Q in M are exactly 000, 010, 001) does not occur.

*Proof.* By Proposition 55, M meets e₁₁; write M ∩ e₁₁ = [p, q] and M ∩ e_ab = [0, r_ab] for ab = 00, 10, 01, and
E ∩ e_ab = [1 − ρ_ab, 1]. M is not a translate of Q and does not contain 100. The points of e₁₁ at heights in
G₁₁ = (q, 1 − ρ₁₁) and of e_ab at heights in G_ab = (r_ab, 1 − ρ_ab) lie outside M ∪ E, so by Lemma 43 the gaps of
adjacent x-edges are disjoint, as in the proof of Proposition 53, and E satisfies Corollary 52. That proof uses of M
only the plane-sum law, here with q in place of r₁₁: max(r₀₀, r₁₀) + max(r₀₁, q) < 1 or
max(r₀₀, r₀₁) + max(r₁₀, q) < 1. It follows as in the proof of Corollary 52: if both fail, there are corners with
different z-coordinates and with different y-coordinates whose values (q at 11) add up to at least 1; the diagonal
pairs are excluded by Lemma 34 (r₁₀ + r₀₁ < 1) and by D2, and two adjacent pairs share a corner c whose value plus
the value at either neighbour is at least 1, which contradicts Lemma 54 at c = 00 and the laws C10, C01, C11 of
Lemma 56 at c = 10, 01, 11. ∎

**Corollary 58 (one translate, equal to Q).** No limit of coverings has exactly one translate of Q among its limit
cubes with that translate equal to Q.

*Proof.* By Proposition 45 case (II) of Lemma 44 holds, by Proposition 47 one of its cases (1)–(4) occurs, and these
are excluded by Proposition 53, Proposition 57 and Corollary 49. ∎

So the first-order structure of the remark after Lemma 50, and the question whether λ = 0 there, are no longer
needed for case (2). The other translates are handled with the same tools. The proofs of Propositions 55 and 57 use
only Lemma 43, Lemma 54, Lemma 56 and Corollary 52, so they hold whenever exactly one limit cube is a translate of Q
(not necessarily Q itself) and the other two have the vertex structure of case (2), up to a symmetry of Q; the same
is true of Proposition 53. Lemma 32 and Lemma 48 apply to K₁ⁿ − t when K₁ⁿ → Q + t, and give face conditions at the
points of ∂Q that lie on the faces of Q + t.

**Proposition 59 (one translate).** No limit of coverings has exactly one translate of Q among its limit cubes.

*Proof.* Let K₁⁰ = Q + t be the translate and M, E the other two limit cubes. If |t_j| ≥ 1 for some j, K₁⁰ meets Q in
a set without interior points, so M ∪ E ⊇ Q, against Corollary 36. If all t_j ≠ 0, the closure of the set U of
Proposition 37 contains three faces of Q at a vertex (remark after Corollary 40), against Proposition 37. If t = 0,
use Corollary 58. So, up to a symmetry of Q, 0 < t₁ < 1 and either t₂ = t₃ = 0 or 0 < t₂ < 1, t₃ = 0. The points of Q
with x < t₁ (and those with y < t₂ in the second case) lie outside K₁⁰, so they lie in M ∪ E, and as M ∪ E is closed it
contains the face x = 0 (and the face y = 0). By Lemma 44 and Proposition 45 (which do not use t), case (II) of
Lemma 44 holds: the vertices of Q in M lie in a face F, those in E in the opposite face F′, each set contains a
diagonal of its face, and every edge from F to F′ has its endpoint in F in M or its endpoint in F′ in E. Exchanging M
and E, we may assume that F is one of x = 0, y = 0, z = 0. Call a pair of vertex sets *settled* if M or E has all four
vertices of its face and the other has at least three: then the pair is case (1) or, up to a symmetry of Q, case (2)
of Proposition 47, excluded by Propositions 53, 55 and 57 as just remarked.
(a) t = (t₁, t₂, 0) with t₁, t₂ > 0. The vertices of the faces x = 0 and y = 0 are all in M ∪ E. If F = {x = 0}, the
vertices 100, 101 are in E (they are not in F), the four vertices of F are in M (they are not in F′), and E has 100,
101 and a diagonal of F′, so at least three vertices: settled. F = {y = 0} is the same with x and y exchanged. If
F = {z = 0}, then 000, 010, 100 ∈ M and 001, 011, 101 ∈ E; if neither has a fourth vertex, the edge from 110 to 111
has no endpoint in M ∪ E, against Lemma 43; otherwise the pair is settled.
(b) t = (t₁, 0, 0). The vertices of the face x = 0 are in M ∪ E. If F = {x = 0}, M has all four vertices of F and E
has a diagonal of F′; with three or four vertices in E the pair is settled. If E has exactly a diagonal, the other
diagonal of F′ is outside M ∪ E. If F = {y = 0} (z = 0 is the same with y and z exchanged), then 000, 001 ∈ M and
010, 011 ∈ E, and M, E contain diagonals of F and F′, so each has at least three vertices; if one has four, the pair
is settled. If each has exactly three, the vertices outside M ∪ E are one of 100, 101 and one of 110, 111; if they are
adjacent (100 and 110, or 101 and 111), the edge between them has no endpoint in M ∪ E, against Lemma 43; otherwise
they are a diagonal of the face x = 1.
So it remains to exclude, for t = (t₁, 0, 0), 0 < t₁ < 1, two vertices 1ab and 1a′b′ (a′ = 1 − a, b′ = 1 − b) outside
M ∪ E. Their x-edges are diagonally opposite, and the points (x, a, b), (x, a′, b′) with x < 1 close to 1 lie outside
M ∪ E, hence outside the closure of the set of points eventually outside K₁ⁿ; since x > t₁, they lie on two x-edges of
Q + t, and they satisfy the face conditions of Lemma 32 (for K₁ⁿ − t) weakly on the faces y = a, z = b and
y = a′, z = b′, which are faces of Q + t because t₂ = t₃ = 0. The computation in the proof of Lemma 46 (with the
edges near x = 1 instead of x = 0, and any diagonal pair of x-edges) gives λ = 0 and W = d e₁, and then the
computation of Corollary 49, case (3), with Lemma 48 (J = {2, 3}) gives λ′ = 0 and W′₂ ≡ W′₃ ≡ 0, which is
excluded. ∎

So every limit of coverings has no translate of Q among its limit cubes, or at least two.

The limits with a translate of Q are not needed for the conjecture itself, because of the following simple fact.

**Lemma 60 (no cube parallel to Q).** In a covering of Q by three cubes of side s < 1 no cube has its axes along
e₁, e₂, e₃.

*Proof.* Such a cube is a box [a₁, a₁ + s] × [a₂, a₂ + s] × [a₃, a₃ + s]. An interval of length s < 1 does not contain
both 0 and 1, so for each j there is w_j ∈ {0, 1} outside [a_j, a_j + s], and the cube misses the face x_j = w_j. So
it misses the tripod T(w), w = (w₁, w₂, w₃), and the other two cubes would have to cover it, against Corollary 30
(5.12). ∎

**Corollary 61 (only limits without a translate matter).** If Q can be covered by three cubes of side s₀ < 1, then
there is a limit of coverings in which no limit cube is a translate of Q, and its limit cubes cover Q with a margin:
every point of Q lies in one of them shrunk by the factor s₀ about its centre. So the conjecture is equivalent to the
statement that no limit of coverings is free of translates of Q; Proposition 59 and the limits with two or three
translates are not needed for it.

*Proof.* Let c_i + R_i[−s₀/2, s₀/2]³ (i = 1, 2, 3) cover Q. For s_n ∈ (s₀, 1) with s_n → 1 the cubes
c_i + R_i[−s_n/2, s_n/2]³ cover Q as well, and they converge to L_i = c_i + R_i[−1/2, 1/2]³. L_i is a translate of Q
exactly when the columns of R_i are ±e's, that is, when the cube of side s₀ is parallel to Q, which Lemma 60
excludes. Conversely a limit of coverings exists only if coverings exist. ∎

So the open case of limits without a translate of Q is the whole conjecture, and the limit form adds to the problem
only the statements at s = 1 (Lemma 9, Corollary 42, Lemmas 34 and 35 and their consequences). What Propositions 37 to
59 add is that no covering with s close to 1 is close to a configuration with exactly one translate of Q. If the
limits with two or three translates were excluded as well, there would be a δ > 0 such that in every covering by
three cubes of side < 1 the frame of every cube is at distance at least δ from the signed permutation matrices: a
covering of side s is also one of every side s′ ∈ (s, 1) with the same centres and axes, every cube of a covering
meets Q (two cubes do not cover a tripod), so a sequence of coverings with a cube ever closer to a frame of Q would
have a limit with a translate of Q. This δ would not be explicit.

For the limits in which all three cubes tend to Q, where the best near-covers of the area search lie (6.6), the
first-order data already make the pigeonhole heuristic at the end of 6.6 precise. Call a point p of ∂Q *admissible*
for (W, λ) if W_j(p) ≤ −λ/2 whenever p lies on the face x_j = 0 and W_j(p) ≥ λ/2 whenever p lies on the face x_j = 1;
by Lemma 32 a point that lies in Kⁿ for infinitely many n is admissible.

**Lemma 62 (one x-edge at a height).** Let W(p) = D + Ω × (p − m) be an infinitesimal rigid motion and λ ≥ 0. If two
of the four points (t, a, b) (a, b ∈ {0, 1}) of the x-edges at a height t are admissible, then λ = 0, and
(i) if they are a diagonal pair (t, a, b), (t, 1 − a, 1 − b), then Ω₁ = 0 and W₂ = W₃ = 0 on the plane x = t;
(ii) if they are (t, a, 0), (t, a, 1), then W₃ = 0 on the segment {(t, a, z)}; if they are (t, 0, b), (t, 1, b), then
W₂ = 0 on the segment {(t, y, b)}.

*Proof.* Put α = 2a − 1, β = 2b − 1 and ε = αβ. On the x-edges, W₂ = c − βw and W₃ = d + αw with w = Ω₁/2,
c = D₂ + Ω₃(t − 1/2), d = D₃ − Ω₂(t − 1/2), and (t, a, b) is admissible exactly when αc − εw ≥ λ/2 and
βd + εw ≥ λ/2. For the diagonal partner α, β change sign and ε does not: adding the first conditions gives
εw ≤ −λ/2, adding the second gives εw ≥ λ/2, so λ = w = 0, and then c = d = 0. For (t, a, 1 − b) the second
condition reads −βd − εw ≥ λ/2; added to βd + εw ≥ λ/2 it gives λ = 0 and βd + εw = 0, i.e. W₃ = 0 at both points,
and W₃ does not depend on z. The last case is the same with the roles of y and z exchanged. ∎

**Corollary 63 (three cubes close to Q).** In a limit of coverings with K₁⁰ = K₂⁰ = K₃⁰ = Q and first-order data
(W_i, λ_i), for each direction e_j there is a cube i with λ_i = 0 such that W_i is a translation along e_j, or, for
some face x_k = c (k ≠ j, c ∈ {0, 1}), the third component W_{i,l} ({j, k, l} = {1, 2, 3}) vanishes on the plane
x_k = c. In the second case Ω_{i,k} = 0 and W_{i,l} = ±Ω_{i,j}(x_k − c), so either W_{i,l} ≡ 0 (the situation of
Lemma 48) or the admissible points of one of the two faces x_l = 0, x_l = 1 for cube i lie on the line x_k = c.

*Proof.* Take j = 1. For every t ∈ [0, 1] each of the four points (t, a, b) lies in some Kᵢⁿ for infinitely many n,
hence is admissible for some (W_i, λ_i), and some i gets two of them. One cube and one of the six pairs serve for
infinitely many t; in case (i) of Lemma 62, c and d vanish for two values of t, so Ω₂ = Ω₃ = D₂ = D₃ = 0 as well and
W_i = D₁e₁; in case (ii), W₃ (an affine function of x and y) vanishes on the line y = a for two values of x, hence on
the plane y = a, which means Ω₂ = 0 and W₃ = Ω₁(y − a). The other directions are the same. ∎

So at first order, for every direction one cube is in the "strip position" of 6.6 or translates along that direction,
and the decision on the tied sets is of second order (Lemma 48 for components that vanish identically). This is only
a first step for the limits with three translates, which by Corollary 61 matter only for the δ above.

The same counting restricts the limits with exactly two translates of Q. For a cube Kⁿ → Q + τ write (W, λ) for
the first-order data of Kⁿ − τ (Lemma 32), and call a point p ∈ ∂Q *admissible* for it if p ∈ Q + τ and p − τ
satisfies the face conditions of (W, λ) on the faces of Q that contain it; a point of ∂Q that lies in Kⁿ for
infinitely many n is admissible (Lemma 32 for Kⁿ − τ). Call the cube *tied* in the direction e_j if for some two of
the four j-edges there are two heights at which both points of these edges are admissible for it.

**Proposition 64 (two translates).** Suppose that exactly two limit cubes of a sequence of coverings, K₁⁰ = Q + τ₁ and
K₂⁰ = Q + τ₂, are translates of Q, and let E = K₃⁰. Then
(a) if two of the four points of the j-edges at one height are admissible for Kᵢⁿ, then λᵢ = 0;
(b) for every direction e_j in which neither K₁ⁿ nor K₂ⁿ is tied, E contains two j-edges of one face of Q and does not
meet the two j-edges of the opposite face, and the vertices of Q in E are exactly those of that face;
(c) one of K₁ⁿ, K₂ⁿ is tied in some direction, so λ₁ = 0 or λ₂ = 0; if neither is tied in two of the directions, say
e₁ and e₂, then E contains a face z = c of Q and does not meet the four edges of the face z = 1 − c, and one of K₁ⁿ,
K₂ⁿ is tied in the direction e₃.

*Proof.* (a) Take j = 1 and let (t, a, b) ≠ (t, a′, b′) be admissible for Kᵢⁿ, τ = τᵢ. Both lie in Q + τ, so a ≠ a′
forces τ₂ = 0 and b ≠ b′ forces τ₃ = 0. If τ₂ = τ₃ = 0, the shifted points are two points of x-edges of Q at one
height that satisfy the face conditions, and Lemma 62 gives λᵢ = 0. Otherwise, say τ₂ ≠ 0, so a = a′ and b ≠ b′, the
shifted points differ only in z and lie on the faces z = 0 and z = 1, and as W₃ does not depend on z the conditions W₃
≤ −λᵢ/2 and W₃ ≥ λᵢ/2 at them give λᵢ = 0.
(b) Take j = 1. A point of ∂Q outside E has a neighbourhood that misses K₃ⁿ for large n, so it lies in K₁ⁿ ∪ K₂ⁿ for
all large n and is admissible for K₁ⁿ or K₂ⁿ. If neither cube is tied in e₁, then for each of the six pairs of x-edges
and each cube there is at most one height at which both points are admissible; at every other height each cube has at
most one admissible point among the four, so E contains at least two of them. Hence the total length of E on the four
x-edges is at least 2. By the proof of Corollary 38, E meets each of the two diagonal pairs of x-edges in total length
at most 1, with equality only if it contains one edge of the pair and misses the other. So E contains one x-edge of
each diagonal pair and misses the other; the two edges in E lie in one face G of Q, and E contains the four vertices
of G. By Lemma 35 (a corner cube contains no four vertices of a face) the vertices of Q in E are exactly those of G.
(c) If neither cube is tied in e₁ or e₂, (b) gives a face G whose vertices are exactly the vertices of Q in E and
which contains x-edges and y-edges, so G = {z = c}; E contains its four edges, hence G, and misses the edges of the
opposite face. E contains no z-edge, since every z-edge has an endpoint outside G; so by (b) a cube is tied in e₃. If
no cube were tied in any direction, this would apply to every pair of directions. By (a) a tied cube has λ = 0. ∎

So in a limit with two translates of Q at least one of the cubes near them has λ = 0, and in a tied direction its
first-order data have the special form of Lemma 62 for two heights (for τ = 0 the conclusion of Corollary 63 in that
direction: a translation along e_j, or a component vanishing on a face plane); the decision is again at the next order
(Lemma 48). In case (c) more is known when the tied cube tends to Q (τ = 0). If it had W = d e₃ (a translation), then
for d > 0 all points of the four edges of the face z = 1, and for d < 0 those of z = 0, would satisfy its face
conditions weakly (λ = 0), so it would be tied in e₁ as well; and if it had W_l ≡ 0 for some l ∈ {1, 2}, then at every
height of the l′-edges (l′ = 3 − l) one of the faces z = 0, z = 1 would carry an admissible pair, so it would be tied
in e_l′. So in case (c), the tied cube has Ω_k = 0 and W_l = ±Ω₃(x_k − c′) with Ω₃ ≠ 0 for {k, l} = {1, 2} and some c′
∈ {0, 1}.

Back to the limits without a translate of Q. Example 41 covers Q at s = 1 with three cubes none of which is a
translate of Q, all with the axis e₃, and only Corollary 42 shows that it is not a limit; so a proof for these limits
has to use the conditions of a limit, not only the covering at s = 1. Lemma 9 itself restricts only aligned cubes: if
both ends of a chord lie in one limit cube, that cube contains the chord, and (a) holds unless the cube is aligned in
that direction. So for limit cubes none of which has a coordinate axis among its axes, Lemma 9 and Corollary 42 add
nothing to the covering. What remains are the conditions of first and higher order: the analogue of Lemma 32 in the
frame of each limit cube restricts how the points of Q on its boundary that no other limit cube contains in its
interior can be kept as the side drops below 1. Whether such a covering at s = 1 exists is open (numerical evidence
in 6.8).

Weights on a finite set of points settle the part of this case in which every cube is far from every coordinate axis:

**Proposition 65 (cubes far from the coordinate axes; computer-assisted).** Three closed unit cubes, each of whose
axes makes an angle of at least 32° with every coordinate axis, do not cover Q. Hence in every covering of Q by three
cubes of side at most 1, and in every limit of coverings, some cube has an axis that makes an angle of less than 32°
with a coordinate axis.

*Proof.* Let P be the 464 points of ∂Q with coordinates in {0, 1/16, 3/16, …, 15/16, 1} that carry the weights w > 0
stored in `configs/thick_weights_b32.json`, integer multiples of 2⁻²⁰ with total W = 3.14677…; with T = 1.04892… (also
stored) we have 3T < W. `thickcover.py --beta 32` checks that every closed unit cube K whose frame R satisfies |R_ij|
≤ cos 32° for all i, j (that is, all axes make angles of at least 32° with all coordinate axes) contains points of P
of total weight at most T. Write R as the rotation of the quaternion (1, x)/|(1, x)|. Replacing R by Rh for a rotation
h of the cube does not change K, and the element of the class with the largest first component has x in the region
|x_i| ≤ √2 − 1, |x₁| + |x₂| + |x₃| ≤ 1. With o the centre of Q, c the centre of K and c′ = Rᵀ(c − o), a point p lies
in K exactly when |t_k(p) − c′_k| ≤ 1/2 for k = 1, 2, 3, where t_k(p) = (p − o)·R_k with the columns R_k of R. The
branch and bound runs over pairs of a box of x and a cube of c′ (the first one [−2, 2]³, which contains every c′ for
which K meets Q). It encloses the entries of R over the box in intervals (outward-rounded double precision, as for
Lemma 25) and discards the box if some |R_ij| exceeds cos 32° on all of it. Over the box, t(p) lies in the box
Π_k[t_k^lo(p), t_k^hi(p)] obtained from these intervals, and also in the ball of radius 2h|p − o| about its value
t⁰(p) at the midpoint of the box, where h is half the diagonal of the box: the map x ↦ (1, x)/|(1, x)| to the unit
sphere does not increase distances, so the quaternions differ by an angle at most h, the two frames by a rotation
through at most 2h, and such a rotation moves a vector v by at most 2h|v|. A pair is accepted if the points p that can
lie in K for some x of the box and some c′ of the cube by both enclosures (c′ in
Π_k[t_k^lo(p) − 1/2, t_k^hi(p) + 1/2], and c′ within the distance 2h|p − o| of t⁰(p) + [−1/2, 1/2]³) have total weight
at most T (these sums are exact); otherwise it halves the cube of c′ or the box of x. The run takes about 2.4 hours on
four cores (`logs/thickcover_b32.log`: 1714736 boxes of x, 441796368 pairs); `verify.sh` runs the same check for 40°
with the weights `configs/thick_weights_b40.json` (about 13 minutes), and `logs/thickcover_b35.log` has it for 35°. So
three such cubes contain points of total weight at most 3T < W, and some point of P lies in none of them. A cube of
side s ≤ 1 lies in the unit cube with the same centre and axes. ∎

The weights come from the linear program for the fractional covering of P by such cubes, solved by column generation
(`thickweights.py`, not part of the proof; the columns are found by a search, so the values are only estimates). The
search has to be careful at the boundary |R_ij| = cos β: for 30° a plain search gave weights with LP value 3.12, and
the branch and bound then found a cube of weight 1.043 > T just inside that boundary. With columns enlarged point by
point (`--augment`) the value is about 3.15 for 32° and 3.08 for 30° (where the margin is about 2%), and with the
plain search about 3.30 for 35° and 3.48 for 40°; it is about 2.9 for 20°, also with points inside Q. So weights on
points do not reach much below 30°, while the search of 6.8 suggests that three cubes all of whose axes are 20° away
from the coordinate axes still leave a fixed area uncovered. After Proposition 65, the conjecture needs only the
coverings in which some cube has an axis within 32° of a coordinate axis, such as the cubes of Example 41, whose
common axis is e₃.

## 5. A cube containing a face (proved)

**Theorem 11 (F1).** Let K be a cube of side s < 1 that contains the face S = [0,1]² × {0} of Q. For each vertex v
of S, K meets the vertical edge {v + z e₃ : 0 ≤ z ≤ 1} in a segment {v + z e₃ : 0 ≤ z ≤ h_v}. Then

    h₀₀ + h₁₀ + h₀₁ + h₁₁ < 1.

Numerically the constant 1 is best possible: the largest sum is about 1 − 4.8√(1−s), attained by cubes that are almost
parallel to Q (6.1).

**Corollary 12 (pattern FF– is impossible).** If three cubes of side < 1 cover Q, no two of them contain opposite
faces of Q. In particular pattern 0 of Lemma 2 does not occur.

*Proof.* Let K₁ contain the face z = 0 and K₂ the face z = 1. By Theorem 11 (for K₂ after the reflection z ↦ 1 − z),
K₁ and K₂ each meet the four vertical edges in total length < 1, and by Corollary 7, K₃ meets them in total length
≤ 2. The four edges have total length 4, so they are not covered. ∎

### 5.1 Reduction to orthonormal frames

Write the axes of K as u_k = (a_k, b_k, c_k) in the coordinates of Q, oriented so that c_k ≥ 0, and let
W_k = |a_k| + |b_k|, the length of the projection of S on u_k. Since K lies in a slab of width s orthogonal to u_k
and contains S, W_k ≤ s; hence c_k² = 1 − a_k² − b_k² ≥ 1 − W_k² > 0. For a vertex v of S let
pos_k(v) = u_k·v − min_w u_k·w (minimum over the vertices w of S). The points v + h_v e₃ and w lie in K, so the slab
gives h_v c_k ≤ s − pos_k(v):

    h_v ≤ (s − pos_k(v)) / c_k        (k = 1, 2, 3).                                          (5.1)

*Sign normal form.* The vectors a = (a_k), b = (b_k), c = (c_k) are the columns of the orthogonal matrix M whose rows
are the u_k. As a·c = 0 and c > 0, a has a positive and a negative entry, and so has b. So there are signs ε, ε' and
indices r, r' with εa_r ≤ 0 ≤ εa_k (k ≠ r) and ε'b_{r'} ≤ 0 ≤ ε'b_k (k ≠ r'), and they can be chosen with r ≠ r':
if a has a zero entry, either of its non-zero entries can serve as r (likewise for b), and if neither a nor b has a
zero entry and r = r', then εε'(a·b) > 0, which is absurd. Replace x by 1 − x if ε = −1 and y by 1 − y if ε' = −1
(this permutes the vertices of S and the vertical edges) and renumber the axes so that r' = 2 and r = 3. Then

    u₁ = (p₁, q₁, c₁),   u₂ = (p₂, −q₂, c₂),   u₃ = (−p₃, q₃, c₃),    p_k, q_k ≥ 0,  c_k > 0,      (5.2)

and W_k = p_k + q_k. Along u₁ the vertex 11 is at position W₁; along u₂ the vertices 10 and 00 are at W₂ and q₂;
along u₃ the vertices 01 and 00 are at W₃ and p₃. By (5.1)

    Σ_v h_v ≤ G(s) := (s−W₁)/c₁ + (s−W₂)/c₂ + (s−W₃)/c₃ + min((s−q₂)/c₂, (s−p₃)/c₃).

Every term increases strictly with s, so G(s) < G(1), and Theorem 11 follows from

**Proposition 13.** Let D be the set of orthogonal matrices M with rows of the form (5.2) (p_k, q_k ≥ 0, c_k > 0) and
W_k ≤ 1 for k = 1, 2, 3. Put Σ := Σ_k (1−W_k)/c_k, G_A := Σ + (1−q₂)/c₂ and G_B := Σ + (1−p₃)/c₃. Then G_A ≤ 1 on
D ∩ {c₃ ≥ c₂} and G_B ≤ 1 on D ∩ {c₂ ≥ c₃}. Hence G(1) = min(G_A, G_B) ≤ 1 on D.

(Neither G_A nor G_B alone is ≤ 1 on all of D; numerically G_A reaches almost 2 where c₂ > c₃.)

### 5.2 Facts about D

(a) Since 1 − W_k² = c_k² − 2p_kq_k, the condition W_k ≤ 1 is the same as 2p_kq_k ≤ c_k².

(b) det M = −1. Indeed u₂ × u₃ = (−(q₂c₃+q₃c₂), −(p₃c₂+p₂c₃), p₂q₃−p₃q₂) = ±u₁. The sign + would give p₁ ≤ 0 and
q₁ ≤ 0, hence p₁ = q₁ = 0 and q₂ = q₃ = p₂ = p₃ = 0, and then u₂ and u₃ would both be multiples of e₃. Consequently
every entry of M is minus its cofactor:

    p₁ = q₂c₃ + q₃c₂,   q₁ = p₂c₃ + p₃c₂,   c₁ = p₃q₂ − p₂q₃,
    p₂ = q₁c₃ − q₃c₁,   q₂ = p₁c₃ + p₃c₁,   c₂ = p₁q₃ + p₃q₁,                                   (5.3)
    p₃ = q₁c₂ + q₂c₁,   q₃ = p₁c₂ − p₂c₁,   c₃ = p₁q₂ + p₂q₁.

(c) Exchanging x and y (a ↔ b) together with the axes 2 ↔ 3 maps D onto itself, exchanges c₂ and c₃ and turns G_A
into G_B. So it suffices to prove G_A ≤ 1 on D_A := D ∩ {c₃ ≥ c₂}.

**Lemma 14.** On D, c₁ ≥ 2c₂c₃.

*Proof.* By (5.3) and (a): c₁ ≤ p₃q₂, p₃q₁ ≤ c₂, q₂c₃ ≤ p₁, p₁q₂ ≤ c₃, p₃c₂ ≤ q₁ and 2p₁q₁ ≤ c₁². Hence

    2q₁²c₃·c₁ ≤ 2q₁(p₃q₁)(q₂c₃) ≤ 2q₁c₂p₁ ≤ c₂c₁²,      2p₁²c₂·c₁ ≤ 2p₁(p₁q₂)(p₃c₂) ≤ 2p₁c₃q₁ ≤ c₃c₁²,

i.e. 2q₁²c₃ ≤ c₁c₂ and 2p₁²c₂ ≤ c₁c₃. Divide by c₃ resp. c₂ and add; as p₁² + q₁² = 1 − c₁² = c₂² + c₃², this gives
2(c₂² + c₃²) ≤ c₁(c₂² + c₃²)/(c₂c₃). ∎

### 5.3 Coordinates and an identity

For M ∈ D write c = (sin θ cos φ, sin θ sin φ, cos θ) with θ, φ ∈ (0, π/2). By (b) the columns a = (p₁, p₂, −p₃) and
b = (q₁, −q₂, q₃) form an orthonormal basis of the plane c^⊥ with b = a × c. With f = (sin φ, −cos φ, 0) and
g = c × f = (cos θ cos φ, cos θ sin φ, −sin θ) there is an angle λ with a = sin λ·f + cos λ·g and
b = cos λ·f − sin λ·g. Then p₃ = sin θ cos λ and q₃ = sin θ sin λ, so λ ∈ [0, π/2]. With δ = φ − λ and
κ = 1 − cos θ:

    p₁ = cos δ − κ cos φ cos λ,   q₁ = sin δ + κ cos φ sin λ,
    p₂ = sin δ − κ sin φ cos λ,   q₂ = cos δ − κ sin φ sin λ.                                    (5.4)

Since p₂ ≥ 0, sin δ ≥ κ sin φ cos λ ≥ 0, and since |δ| < π/2 this gives 0 ≤ δ ≤ φ.

Put τ = tan(θ/2) ∈ (0, 1), σ = cos λ + sin λ ≥ 1 and A(δ) = sin δ + cos δ − 1, and note κ/sin θ = τ. Then

    G_A = 1 − τ[σ(1+τ²) − 2τ]/(1−τ²) − A(δ)/c₁ − p₂/c₂ + 2(1 − cos δ)/c₂.                         (5.5)

(The four terms of G_A are (1−W₁)/c₁ = −A/c₁ + τ(cos λ − sin λ), (1−W₂)/c₂ = −A/c₂ + τσ,
(1−q₂)/c₂ = (1−cos δ)/c₂ + τ sin λ and (1−W₃)/c₃ = (1 − σ sin θ)/cos θ; then use sin δ = p₂ + κ sin φ cos λ.)

### 5.4 The estimate

Let t = tan(δ/2) and T = tan(φ/2), so 0 ≤ t ≤ T < 1. A short computation gives

    2(1 − cos δ)/c₂ − A(δ)/c₁ = sin δ · [t(2cos φ + sin φ) − sin φ] / (sin θ sin φ cos φ).

The bracket increases with t and equals sin φ·T(1−T) at t = T, so the left side is at most sin δ·T(1−T)/c₁.
By (5.4), sin δ ≤ p₂ + κ sin φ. Hence (5.5) gives

    G_A − 1 ≤ −τ[σ(1+τ²) − 2τ]/(1−τ²) + p₂·[T(1−T)/c₁ − 1/c₂] + τ tan φ·T(1−T).

The middle term is ≤ 0 because T(1−T) sin φ ≤ cos φ (equivalent to 2T² ≤ 1 + T); moreover
tan φ·T(1−T) = 2T²/(1+T) and σ ≥ 1. Therefore

    G_A ≤ 1 − τ·[ (1−τ)/(1+τ) − 2T²/(1+T) ].                                                       (5.6)

### 5.5 End of the proof

On D_A, Lemma 14 gives 2cos θ tan φ ≤ 1, and c₂ ≤ c₃ gives sin θ sin φ ≤ cos θ. In terms of τ and T:

    (i) 4T(1−τ²) ≤ (1+τ²)(1−T²),         (ii) 4τT ≤ (1−τ²)(1+T²).

**Lemma 15.** If τ, T ∈ [0, 1) satisfy (i) and (ii), then h(τ,T) := (1−τ)(1+T) − 2T²(1+τ) ≥ 0.

With (5.6) this gives G_A ≤ 1 on D_A, which proves Proposition 13 and Theorem 11.

*Proof of Lemma 15.* h decreases in τ, is concave in T and h(τ,0) = 1 − τ > 0; so h(τ,T) ≥ 0 as soon as T ≤ T₀ and
h(τ₁,T₀) ≥ 0 for some τ₁ ≥ τ. Let P_i and P_ii be the left minus the right side of (i) and (ii). P_i decreases in τ
and increases in T; P_ii increases in τ, and in T as long as τ ≥ 1/2.
- τ ≤ 1/2: P_i(1/2, 37/100) > 0, hence T < 37/100; and h(1/2, 37/100) ≥ 0.
- τ in one of the six intervals [τ_a, τ_b] with end points 1/2, 11/20, 3/5, 13/20, 7/10, 3/4, 79/100: P_ii(τ_a,T₀) > 0,
  hence T < T₀, and h(τ_b,T₀) ≥ 0, where T₀ = 453/1000, 359/1000, 29/100, 59/250, 19/100, 151/1000 respectively.
- τ ≥ 79/100: (ii) and T ≤ 1 give 4τT ≤ 2(1−τ²), so 2T²(1+τ) ≤ (1−τ)·(1−τ)(1+τ)³/(2τ²) ≤ 1 − τ ≤ (1−τ)(1+T),
  because m(τ) = 2τ² − (1−τ)(1+τ)³ has m'(τ) = 4τ + (1+τ)²(4τ−2) > 0 on [1/2, 1] and m(79/100) > 0. ∎

**What the computer checks** (`f1proof.py`, about one second, run by `verify.sh`): the identities (5.3)–(5.5) and the
two small identities of 5.4, exactly, as identities between rational functions of tan(θ/2), tan(φ/2), tan(λ/2)
(sympy); and the finitely many numerical inequalities of the proof of Lemma 15, in exact rational arithmetic. As a
separate sanity check, not part of the proof, it also evaluates every inequality of 5.1–5.4 in floating point on random
frames.

*Remarks.* The margin in (5.6) tends to 0 as τ → 0 and as τ → 1. These limits are the two parallel positions of the
frame in D_A (c → e₃ and c → e₁), and numerically (6.1) they are where Σ h_v comes close to 1. Lemma 14 is what makes the limit τ → 0
work: there it forces tan φ ≤ 1/2. Only the four vertices of S and the three slabs of K enter the proof.

### 5.6 The opposite face

**Theorem 16 (F2).** Let K be a cube of side s < 1 that contains the face S = [0,1]² × {0} of Q. Then every point
(x, y, z) of K satisfies |z| < s. In particular K does not meet the opposite face z = 1 of Q.

*Proof.* Use the sign normal form (5.2) (the reflections x ↦ 1 − x, y ↦ 1 − y do not change z) with the vertex 00 of
S at the origin. Then K = {x : t_k ≤ u_k·x ≤ t_k + s, k = 1, 2, 3}, and since S ⊂ K, t_k ≤ min_{v ∈ S} u_k·v, which is
0, −q₂, −p₃ for k = 1, 2, 3. As e₃ = Σ_k c_k u_k and c_k > 0, every point of K satisfies

    z = Σ_k c_k u_k·x ≤ Σ_k c_k (t_k + s) ≤ s(c₁+c₂+c₃) − c₂q₂ − c₃p₃ = s − E − (1−s)(c₁+c₂+c₃−1),

where E := 1 + c₂q₂ + c₃p₃ − c₁ − c₂ − c₃. Since all c_k > 0 and Σ c_k² = 1, c₁ + c₂ + c₃ > 1, so z < s − E, and
Lemma 17 gives z < s. The mirror image of K in the plane z = 0 also contains S; applied to it, the same bound gives
z > −s. ∎

**Lemma 17.** E ≥ 0 on D.

*Proof.* E is invariant under the symmetry 5.2(c) (it exchanges c₂q₂ and c₃p₃), so we may assume c₃ ≥ c₂; then (i)
and (ii) of 5.5 hold. In the coordinates of 5.3 put L = tan(λ/2); as 0 ≤ λ ≤ φ, 0 ≤ L ≤ T < 1. Then

    E = 2τN / ((1+L²)(1+T²)²(1+τ²)²),     N = A L² + B L + C,

with B = 8T²(1 − τ²) ≥ 0, C = (τ³+τ+2)T⁴ − 4(τ²+1)T³ + 2(τ³−τ²+τ+1)T² + τ(1−τ)², and A a polynomial in τ, T
(written out in `f2proof.py`); moreover N = τQ at L = T, where

    Q = (τ+1)²T⁶ + T²·b + (1−τ)²,      b = (3τ²+2τ+3)T² − 16τT + (3τ²−2τ+3).

Since B ≥ 0, N is non-decreasing in L ≥ 0 if A ≥ 0 and concave in L if A < 0; either way its minimum on [0, T] is
min(C, τQ). So it suffices to show C ≥ 0 and b ≥ 0 when (i) and (ii) hold.
(a) (i) and (ii) imply T < 1/2: for τ ≤ 1/2 since P_i(1/2, 1/2) > 0, for τ ≥ 1/2 since P_ii(1/2, 1/2) > 0, with the
    monotonicity of P_i and P_ii used for Lemma 15.
(b) C ≥ 0 for T ≤ 1/2: C = (τ³+τ+2)T⁴ + 2T²[(τ³−τ²+τ+1) − 2(τ²+1)T] + τ(1−τ)², and for T ≤ 1/2 the bracket is at
    least (τ³−τ²+τ+1) − (τ²+1) = τ(1−τ)² ≥ 0.
(c) b > 0: as a quadratic in τ, b = 3(1+T²)τ² − (2(1−T²)+16T)τ + 3(1+T²) has a negative discriminant as long as
    2T² − 4T + 1 > 0, in particular for T ≤ 29/100. For 29/100 ≤ T < 1/2 the computer splits T into 42 intervals of
    length 1/200. On each it uses (i) for a lower bound and (ii) for an upper bound on τ. On 23 intervals no τ is
    left; on the others it checks b > 0 on boxes of width 1/200 in τ (smallest lower bound 0.165). ∎

**Corollary 18.** If three cubes of side s < 1 cover Q and K₁ contains the face x = 0, then K₂ ∪ K₃ covers the slab
{(x, y, z) ∈ Q : x ≥ s}, in particular the face x = 1 and its four edges. Together with Theorem 11: K₁ meets each of
the four x-edges in a segment [0, h] with h < s, and the four lengths add up to less than 1.

*Remark (pattern FDD).* If K₂ ∋ 100, 111 and K₃ ∋ 101, 110 cover the four edges of the face x = 1 (as Corollary 18
requires), they cover the whole face: each edge has one end in K₂ and the other in K₃, so it contains a point X of
K₂ ∩ K₃; the quadrilateral spanned by the four points X lies in K₂ ∩ K₃, and the four corner triangles it leaves lie in
the cube that contains their corner. So in FDD the face x = 1 adds nothing to its four edges.

*What the computer checks* (`f2proof.py`, about one second, run by `verify.sh`): the identities of Lemma 17 exactly
(sympy), and the inequalities in (a) and (c) in exact rational arithmetic. In floating point it also checks E ≥ 0 and
the bound of Theorem 16 on random frames and cubes; this is a sanity check only.

*Remarks.* For the highest placement (t_k = 0, −q₂, −p₃) the computation in the proof is exact: the highest point of
K is at height s − E − (1−s)(c₁+c₂+c₃−1). Both E and c₁+c₂+c₃−1 tend to 0 at the parallel positions, so the constant s
cannot be lowered by a fixed amount. Theorem 16 does not by itself exclude FLV, FEE or
FDD: in the stored FEE skeleton covers the face opposite to the face-cube is indeed covered by the other two cubes,
and the hole lies in a face adjacent to it (6.3).

### 5.7 A margin of order √(1−s) in F1

**Theorem 19.** In the situation of Theorem 11,

    h₀₀ + h₁₀ + h₀₁ + h₁₁ ≤ 1 − (2/5)·√(1−s).

Numerically the largest sum is about 1 − 4.8√(1−s) (6.1), so the order √(1−s) is the right one; the constant 2/5 is not
optimised. For example, in a configuration in which two cubes contain opposite faces of Q (pattern FF), at least
(4/5)√(1−s) of the four edges perpendicular to these faces is uncovered (proof of Corollary 12).

*Proof.* Put η = 1 − s. By the symmetry 5.2(c), which exchanges c₂ and c₃ and the two branches of the minimum, we may
assume c₃ ≥ c₂ and bound the minimum in G(s) by its first branch. Writing s = 1 − η in each term of 5.1,

    Σ_v h_v ≤ G_A − η·(1/c₁ + 2/c₂ + 1/c₃),

with G_A as in Proposition 13. By (5.6), G_A ≤ 1 − τ·m, where m := (1−τ)/(1+τ) − 2T²/(1+T). Since c₁ = sin θ cos φ and
c₂ = sin θ sin φ are at most sin θ = 2τ/(1+τ²) ≤ 2τ, and c₃ = cos θ = (1−τ²)/(1+τ²) ≤ 2(1−τ),

    1/c₁ + 2/c₂ + 1/c₃ ≥ 3/(2τ) + 1/(2(1−τ)).

Lemma 20 gives m ≥ κ(1−τ) with κ = 4/25. Hence Σ_v h_v ≤ 1 − Δ with Δ = κτ(1−τ) + η·[3/(2τ) + 1/(2(1−τ))].
If τ ≤ 1/2, then Δ ≥ κτ/2 + 3η/(2τ) ≥ √(3κη); if τ ≥ 1/2, then Δ ≥ κ(1−τ)/2 + η/(2(1−τ)) ≥ √(κη). So Δ ≥ √(κη) = (2/5)√η. ∎

**Lemma 20.** If τ, T ∈ [0, 1) satisfy (i) and (ii) of 5.5, then (1−τ)/(1+τ) − 2T²/(1+T) ≥ (4/25)(1−τ).

*Proof.* After multiplication by (1+τ)(1+T) the claim reads h_κ(τ,T) := (1−τ)(1+T)(1 − κ(1+τ)) − 2T²(1+τ) ≥ 0, κ = 4/25.
As in Lemma 15, h_κ decreases in τ (the derivative of (1−τ)(1 − κ(1+τ)) is 2κτ − 1 < 0), is concave in T and
h_κ(τ,0) > 0; so h_κ(τ,T) ≥ 0 as soon as T ≤ T₀ and h_κ(τ₁,T₀) ≥ 0 for some τ₁ ≥ τ.
- τ ≤ 1/2: P_i(1/2, 37/100) > 0 gives T < 37/100 (as in Lemma 15), and h_κ(1/2, 37/100) > 0.
- 1/2 ≤ τ ≤ 13/20: the computer splits this range into 60 intervals [τ_a, τ_b] of length 1/400. On each it gives a T₀
  with P_i(τ_b, T₀) > 0 or P_ii(τ_a, T₀) > 0, hence T < T₀ by the monotonicity of P_i and P_ii used for Lemma 15, and it
  checks h_κ(τ_b, T₀) ≥ 0 (smallest value 0.0326).
- τ ≥ 13/20: by Lemma 17(a), T < 1/2, so (ii) gives 4τT ≤ (5/4)(1−τ²), i.e. T ≤ 5(1−τ²)/(16τ), and therefore
  2T²(1+τ) ≤ 25(1−τ)²(1+τ)³/(128τ²). This is at most (1−τ)(1 − κ(1+τ)) ≤ (1−τ)(1+T)(1 − κ(1+τ)), because the polynomial
  n(τ) = 128τ²(1 − κ(1+τ)) − 25(1−τ)(1+τ)³ is positive on [13/20, 1]: it has no root there (Sturm count) and n(1) > 0. ∎

*What the computer checks* (`f1margin.py`, under a second, run by `verify.sh`): the inequalities of the proof of Lemma 20
in exact rational arithmetic, and the root count of n with sympy. Floating point is only used to choose the numbers T₀.

### 5.8 Path cubes: a margin of order (1−s)^{1/4}

**Lemma 21.** Let K be a cube of side s < 1 that contains the point B = (1,1,0) and the rectangle
R_w = [w,1] × [0,1] × {1}. Then w ≥ min(1/20, (6/5)(1−s)^{1/4}).

Numerically the smallest possible w is (8(1−s))^{1/4}(1 + o(1)) (6.5), so the exponent 1/4 is the right one.

**Corollary 22.** Let K be a cube of side s < 1 that contains three vertices B, C, D of a face of Q forming a path with
middle vertex C. Of the two edges of Q at C and at D perpendicular to that face, K meets one in a segment of length at
most 1 − min(1/20, (6/5)(1−s)^{1/4}).

*Proof.* After a symmetry of Q, B = (1,1,0), C = (1,1,1), D = (1,0,1), and the two edges are {(x,1,1)} and {(x,0,1)}.
K meets them in segments containing C and D; if both had length ≥ ℓ, K would contain (1−ℓ,1,1), (1−ℓ,0,1), C, D, hence
R_{1−ℓ}, and B. Apply Lemma 21. ∎

*Proof of Lemma 21.* Put η = 1 − s and W = 1 − w, and move C = (1,1,1) to the origin: K contains 0, −We₁, −e₂,
−We₁ − e₂ (the corners of R_w) and −e₃ (the point B). Let u = (a, b, c) be an axis of K in the coordinates of Q,
oriented so that c ≥ 0. The projections of the five points on u are 0, −Wa, −b, −Wa − b, −c, and they lie in an
interval of length s if and only if

    max(W a⁺ + b⁺, c) + W a⁻ + b⁻ ≤ s,      t⁺ = max(t, 0), t⁻ = max(−t, 0).                       (5.7)

So K contains R_w and B exactly when (5.7) holds for its three axes. The left side of (5.7) does not decrease when W
grows.

*The regime.* Suppose w ≤ 1/20. Then the axes of K satisfy (5.7) also with W = 19/20 and s = 1. The computer checks
(`pathcube.py`, part (a)) that every frame with this property is close to the coordinate frame: after a permutation of
the axes, all off-diagonal entries have absolute value at most ε := 1/10. Number the axes accordingly as
u_k = (a_k, b_k, c_k) and orient them so that c_k ≥ 0. Then |b₁|, |c₁|, |a₂|, |c₂|, |a₃|, |b₃| ≤ ε, and |a₁|, |b₂|,
c₃ ≥ d := √(1 − 2ε²) > 0.9899. The matrix with rows u_k is orthogonal, so its rows and its columns are orthonormal; in
particular (O12) a₁a₂ + b₁b₂ + c₁c₂ = 0, (O13) a₁a₃ + b₁b₃ + c₁c₃ = 0, (O23) a₂a₃ + b₂b₃ + c₂c₃ = 0. Below, W ≥ 9/10
is all we use about W, and the numerical constants are recomputed in exact arithmetic by `pathcube.py`, part (b). Put
k₁ = (1 + ε²/d)/d < 1.0204 and k₂ = ε/d² < 0.1021.

*Step 1: b₂ > 0.* Suppose b₂ < 0. Then (5.7) for u₂ gives |b₂| + W|a₂| ≤ s and |b₂| + c₂ ≤ s, and the first gives
b₁² + b₃² = 1 − b₂² ≥ 1 − |b₂| ≥ η + W|a₂|. From (O12), |b₁| ≤ (|a₂| + εc₂)/|b₂|.
If b₃ < 0, (O23) and c₂ ≥ 0 give |b₂||b₃| ≤ |a₂a₃| ≤ ε|a₂| and c₂ ≤ ε|a₂|/d, hence |b₃| ≤ (ε/d)|a₂|, |b₁| ≤ k₁|a₂| and
b₁² + b₃² ≤ (k₁² + ε²/d²)ε|a₂| < 0.106|a₂| < W|a₂|, a contradiction.
If b₃ ≥ 0, (O23) gives c₂ ≤ (ε|a₂| + b₃)/d, so |b₁| ≤ k₁|a₂| + k₂b₃ and, with a₂² ≤ ε|a₂|,
b₁² + b₃² ≤ 2k₁²ε|a₂| + (1 + 2k₂²)b₃². Comparing with the lower bound, (1 + 2k₂²)b₃² ≥ η + (W − 2k₁²ε)|a₂|, so
|a₂| ≤ 1.476b₃². (O23) also gives c₂ ≥ |b₂|b₃ − ε|a₂|/d; inserting this and |b₂| ≥ 1 − b₁² − b₃² into |b₂| + c₂ ≤ s
gives b₃ + η ≤ (1 + ε)(b₁² + b₃²) + (ε/d)|a₂| ≤ 1.61b₃² ≤ 0.161b₃, a contradiction since η > 0.

*Step 2.* Now (5.7) for u₂ gives b₂ + W|a₂| ≤ s, so b₁² + b₃² = 1 − b₂² ≥ 1 − b₂ ≥ η + W|a₂|.

*Step 3: b₃ < 0.* (O23) and c₂c₃ ≥ 0 give b₂b₃ ≤ ε|a₂|, so b₃ ≤ (ε/d)|a₂|, and c₂ ≤ (ε|a₂| + |b₃|)/d, so
|b₁| ≤ k₁|a₂| + k₂|b₃| by (O12). As in Step 1, (1 + 2k₂²)b₃² ≥ η + (W − 2k₁²ε)|a₂|; hence b₃ ≠ 0 and
|a₂| ≤ 1.476b₃², and then b₃ ≤ (ε/d)·1.476b₃² ≤ 0.015|b₃|, so b₃ < 0. Put β = −b₃ ≤ ε. Then β² ≥ η/(1 + 2k₂²) and
|a₂| ≤ 1.476β², |b₁| ≤ 0.253β, c₂ ≤ 1.026β.

*Step 4.* (5.7) for u₃ gives c₃ + β + W a₃⁻ ≤ s, i.e. 1 − c₃ ≥ η + β + W a₃⁻. As c₁² = (1 − c₃)(1 + c₃) − c₂² and
c₃ ≥ d, this gives c₁² ≥ (1 + d)(β + W a₃⁻) − 1.051β² ≥ 1.884β + (1 + d)W a₃⁻. In particular c₁ ≥ 1.372√β ≥ 4.34β.

*Step 5: a₁ < 0.* Otherwise a₁ ≥ d, and (O13) gives a₁a₃ = βb₁ − c₁c₃ ≤ 0.026β − dc₁ < 0, so a₃⁻ ≥ dc₁ − 0.026β ≥ 0.98c₁.
Step 4 then gives c₁² ≥ (1 + d)·(9/10)·0.98c₁, i.e. c₁ ≥ 1.75 > ε, a contradiction.

*Step 6.* (5.7) for u₁ gives c₁ + W|a₁| ≤ s. Hence w = 1 − W ≥ (|a₁| − s + c₁)/|a₁| ≥ |a₁| − s + c₁, because the
numerator N = c₁ + η − (1 − |a₁|) ≥ c₁ − b₁² − c₁² ≥ 0.898c₁ is positive (1 − |a₁| ≤ 1 − a₁² = b₁² + c₁²). So
w ≥ 0.898c₁ ≥ 1.233√β ≥ 1.233 (η/(1 + 2k₂²))^{1/4} ≥ 1.227η^{1/4}.

Together: if w ≤ 1/20 then w ≥ 1.227(1−s)^{1/4}. ∎

*What the computer checks* (`pathcube.py`, about ten seconds, run by `verify.sh`). (a) A branch and bound over all
rotations, in exact rational arithmetic. A rotation is given by a quaternion with one component equal to 1 and the
other three in [−1, 1] (four charts). Boxes of these three coordinates are bisected until each box is excluded (a lower
bound of one of the three left sides of (5.7), at W = 19/20, exceeds 1) or lies in the regime (upper bounds of the
off-diagonal entries are at most 1/10 for some numbering of the axes). The result is 30833 excluded boxes and 1157
boxes in the regime, the smallest of side 1/128. (b) The constants of Steps 1–6, as rational bounds.

*Remarks.* The proof uses only three of the fifteen slab conditions: the extent along the axis nearest e₂ of the
diagonal of R_w (Step 2), the extent along the axis nearest e₃ of {B, D} (Step 4), and the extent along the axis nearest
e₁ of {B, (w,0,1)} (Step 6). This is the heuristic of 6.5 made rigorous, with constant 1.227 instead of 8^{1/4} ≈ 1.68.
The signs forced in Steps 1, 3 and 5 are what turns a first-order cost into the fourth root. A corner of three
unit-length segments alone would not do: the cube can contain C, C − We₁, C − e₂ and C − e₃ with w of order √(1−s)
(numerically, explicit frames give w = 3.6√(1−s)); the fourth corner (w,0,1) of R_w is needed.

### 5.9 Pattern FDD: the two cubes at the face x = 1

In pattern FDD let K₁ contain the face x = 0, K₂ the vertices A = 100, C = 111 and K₃ the vertices B = 110, D = 101 of
the face x = 1. For v ∈ {A, B, C, D} let e_v be the x-edge that ends at v. The cube of the pair that contains v meets
e_v in a segment ending at v; call its length ρ_v. Let ℓ_v be the length of the longest segment of e_v ending at v
that lies in K₂ ∪ K₃. By Corollary 18 and Theorem 19, a covering needs ℓ_v ≥ 1 − h_v with Σh_v ≤ 1 − (2/5)√(1−s), so

    ℓ_A + ℓ_B + ℓ_C + ℓ_D ≥ 3 + (2/5)√(1−s).                                                           (5.8)

**Lemma 23 (crossing).** If ℓ_A + ℓ_B + ℓ_C + ℓ_D > 2 + s, then ℓ_v > ρ_v for some v ∈ {A, C} and for some v ∈ {B, D}.
So in an FDD covering K₃ continues the segment of K₂ on e_A or on e_C towards x = 0, and K₂ continues the segment of K₃
on e_B or on e_D. More precisely, (ℓ_A − ρ_A) + (ℓ_C − ρ_C) ≥ (1−s) + (2/5)√(1−s) + h_B + h_D, and symmetrically.

*Proof.* K₂ contains A and C, so its segments on e_A and e_C both contain the points with x = 1, and Lemma 6 (the two
edges differ by (0,1,1)) gives ρ_A + ρ_C ≤ s. If ℓ_A = ρ_A and ℓ_C = ρ_C, then Σℓ_v ≤ s + ℓ_B + ℓ_D ≤ s + 2. The
same argument applies to K₃, B, D. For the quantitative form: ℓ_A + ℓ_C ≥ 2 − h_A − h_C ≥ 1 + (2/5)√(1−s) + h_B + h_D
by Theorem 19, and ρ_A + ρ_C ≤ s. ∎

Up to the symmetries of the square A B C D that keep the two diagonals, K₃ continues the segment on e_A and K₂ the one
on e_D; the two cubes then cross in the face y = 0. A cube that continues an edge of the other cube must reach far
towards x = 0 on an edge whose far end it does not contain. The next lemma limits such reaches.

**Lemma 24 (reach past a face diagonal).** Let K be a cube of side s with 2/3 ≤ s² ≤ 1 that contains B = (1,1,0),
D = (1,0,1) and the point (1 − r, 0, 0), r ≥ 0. Then

    r² ≤ s² − √2·s·√(1 − s²),      in particular  r ≤ 1 − √(1 − s).

The same holds for the point (1 − r, 1, 1) on the line of e_C, and, after a symmetry of Q, for any face, any diagonal
of it and either of the two edges perpendicular to the face at the other two vertices.

*Proof.* Let u_k = (a_k, b_k, c_k), k = 1, 2, 3, be the axes of K. They are the rows of an orthogonal matrix, so the
columns a = (a_k), b = (b_k), c = (c_k) are orthonormal vectors of ℝ³. The differences (r, 1, 0), (r, 0, 1) and
(0, 1, −1) of the three points have components of absolute value at most s along each axis: x_k = ra_k + b_k and
y_k = ra_k + c_k satisfy |x_k|, |y_k|, |x_k − y_k| ≤ s. Put ζ_k = (x_k − y_k)/√2 = (b_k − c_k)/√2 and
ξ_k = (x_k + y_k)/√2. Then |ζ_k| ≤ m := s/√2 and |ξ_k| + |ζ_k| = √2·max(|x_k|, |y_k|) ≤ √2 s, while
Σ_k ζ_k² = |b − c|²/2 = 1 and Σ_k ξ_k² = |2ra + b + c|²/2 = 1 + 2r². Hence

    1 + 2r² ≤ Σ_k (√2 s − |ζ_k|)² = 6s² + 1 − 2√2 s Σ_k |ζ_k|.

Each |ζ_k| lies in [τ₀, m], τ₀ := √(1 − 2m²) = √(1 − s²), because the other two squares add up to at most 2m²; and
τ₀ ≤ m since 3m² ≥ 1. On [τ₀, m], (t − τ₀)(m − t) ≥ 0 gives t ≥ (t² + mτ₀)/(m + τ₀), so
Σ_k |ζ_k| ≥ (1 + 3mτ₀)/(m + τ₀) = 2m + τ₀ = √2 s + √(1 − s²). Inserting this gives r² ≤ s² − √2 s √(1 − s²).
For the second form put u = √(1 − s); with √(2 − u²) ≥ √2 (1 − u²/2),
(1 − u)² − s² + √2 s √(1 − s²) ≥ u[3u − 3u² − u³ + u⁴] = u²(1 − u)(3 − u²) ≥ 0. ∎

*Remarks.* For three points the sum of squared distances, the argument of Lemma 1 (ii), only gives r² ≤ 3s² − 2,
i.e. r ≤ 1 − 3(1−s) roughly; the hexagon |x|, |y|, |x − y| ≤ s in each axis is what produces the order √(1−s). The
bound is not sharp: numerically the largest r is about 1 − 4.8√(1−s) (6.5), reached by cubes that contain the whole
face x = 1 with one long segment on e_A, the extreme cubes of Theorem 11. At s = 1 the cube Q gives r = 1, so the
statement is of the same rigid kind as Theorem 11. Lemma 24 limits the reach of one cube on one edge. For two edges
the searches of 6.5 find much more: no cube containing B, D, (1 − r, 0, 0) and (1 − r', 1, 1) with r + r' more than
2·10⁻⁴ above the largest single reach. The next lemma proves the weaker bound r + r' < 1, which is what FDD needs.

**Lemma 25 (two reaches past a face diagonal).** Let K be a cube of side s < 1 that contains B = (1,1,0), D = (1,0,1),
P = (1 − r, 0, 0) and P' = (1 − r', 1, 1), where r, r' ∈ [0, 1]. Then r + r' < 1. The same holds, after a symmetry of
Q, for any face, either diagonal of it and the two edges perpendicular to the face at the other two vertices.

*Proof.* Let u_k = (a_k, b_k, c_k) be the axes of K. The six differences B − D = (0,1,−1), B − P = (r,1,0),
D − P = (r,0,1), P' − D = (−r',1,0), P' − B = (−r',0,1) and P' − P = (r − r',1,1) of the four points give, for k = 1, 2, 3,

    (BD) |b_k − c_k| ≤ s,     (BP) |ra_k + b_k| ≤ s,     (DP) |ra_k + c_k| ≤ s,
    (DP') |r'a_k − b_k| ≤ s,   (BP') |r'a_k − c_k| ≤ s,   (PP') |(r − r')a_k + b_k + c_k| ≤ s,

and K contains the four points exactly when these eighteen inequalities hold. They get weaker when s grows. Since
|B − D| = √2 is at most the diameter s√3 of K, s ≥ √(2/3) > 0.81. As in the proof of Lemma 21, Reg(ε) denotes the set
of rotations whose matrix, after a permutation of the axes, has all off-diagonal entries of absolute value at most ε.

*Far from the parallel positions.* The computer checks (`twoedge.py`, part (a)) that for every rotation outside
Reg(3/16) the eighteen inequalities with s = 1 have no solution (r, r') ∈ [0,1]² with r + r' ≥ 1. Since the
inequalities for s < 1 imply those for s = 1, this proves the lemma for these rotations.

*Near the parallel positions.* Let the rotation lie in Reg(ε), ε = 3/16. Number the axes so that the matrix M with rows
u_k has off-diagonal entries of absolute value at most ε, and orient them so that a₁, b₂, c₃ > 0. Then a₁, b₂, c₃ ≥
d := √(1 − 2ε²) > 0.964, and det M ≥ d³ − 3ε² − 2ε³ > 0, so det M = 1 and every row is the cross product of the next
two (cyclically). The reflection (y, z) ↦ (1 − y, 1 − z) exchanges B and D and the roles of r and r'; the reflection
y ↔ z exchanges B and D and fixes P and P'. Both map Reg(ε) to itself, so we may assume r ≥ r' and |a₂| ≥ |a₃|.
Put η = 1 − s and x₂ = 1 − b₂, so that x₂(1 + b₂) = a₂² + c₂².

*Step A: if a₂ ≥ 0, then r + r' < 1/5.* By (PP')₂ and r ≥ r', c₂ ≤ s − b₂ − (r − r')a₂ ≤ x₂ − η, and by (BD)₂,
c₂ ≥ b₂ − s = η − x₂. So |c₂| ≤ x₂ − η; in particular x₂ ≥ η, and x₂(1 + b₂) ≤ a₂² + (x₂ − η)² ≤ a₂² + x₂² − η²,
i.e. 2b₂x₂ ≤ a₂² − η² < a₂². Hence a₂ > 0, and (BP)₂ gives r ≤ (s − b₂)/a₂ < x₂/a₂ < a₂/(2b₂) ≤ ε/(2d) < 0.098.
So r + r' ≤ 2r < 1/5.

*Step B: a₂ = −α < 0.* (i) |c₂| ≤ γα with γ < 0.347. If c₂ < 0, (BD)₂ gives |c₂| ≤ s − b₂ < x₂ ≤ (α² + ε|c₂|)/(1 + d),
so |c₂| ≤ εα/(1 + d − ε). If c₂ ≥ 0, the cofactor b₃ = c₁a₂ − a₁c₂ = −αc₁ − a₁c₂ (from u₃ = u₁ × u₂) gives
−b₃ ≥ dc₂ − εα and |b₃| ≤ εα + c₂, while (BD)₃ gives −b₃ ≤ s − c₃ < 1 − c₃ = (a₃² + b₃²)/(1 + c₃)
≤ (εα + ε(εα + c₂))/(1 + d), because a₃² ≤ α² ≤ εα and b₃² ≤ ε|b₃|. Hence
c₂ ≤ α·(ε + (ε + ε²)/(1 + d))/(d − ε/(1 + d)).
(ii) From u₁ = u₂ × u₃, b₁ = αc₃ + a₃c₂ and c₁ = −αb₃ − b₂a₃; with |a₃| ≤ α and |b₃| ≤ α|c₁| + |c₂| ≤ α(ε + γ) this
gives b₁ ≥ α(d − γε) > 0 and f := b₁² + c₁² ≤ Fα² with F := (1 + γε)² + (1 + ε(ε + γ))² < 2.35.
(iii) By (BP)₁, r ≤ (s − b₁)/a₁ = (s − b₁)(1 − f)^{−1/2} ≤ (s − b₁)(1 + κ'f) ≤ s − α(d − γε) + κ'Fεα, where
f₀ := Fε², κ' := ((1 − f₀)^{−1/2} − 1)/f₀ < 0.534 (the chord of the convex function (1 − f)^{−1/2} on [0, f₀]), and
0 < s − b₁ ≤ 1.
(iv) (DP')₂ reads r'α + b₂ ≤ s, so r' ≤ (x₂ − η)/α, and x₂ = (α² + c₂²)/(1 + b₂) ≤ α²(1 + γ²)/m, where
m := 2 − ε²(1 + γ²)/(1 + d) ≤ 2 − x₂ = 1 + b₂.
Adding (iii) and (iv),

    r + r' ≤ s − α·[d − (γ + κ'F)ε − (1 + γ²)/m] − η/α ≤ s − 0.099α − η/α < s.

So in Reg(3/16) even r + r' < s. ∎

*What the computer checks* (`twoedge.py`, about a minute, run by `verify.sh`). (a) A branch and bound over all
rotations at s = 1, with the four quaternion charts of `pathcube.py`. For a box of rotations, interval bounds of the
entries give, from the axes whose first component a_k has a fixed sign, intervals for r (from (BP), (DP)), for r'
(from (DP'), (BP')) and for r − r' (from (PP')); (BD) and (PP') are then checked on all three axes. The box is excluded
if these intervals are inconsistent or show r + r' < 1 (using r + r' ≤ r_max + r'_max, 2r_max − (r − r')_min and
2r'_max + (r − r')_max), accepted if it lies in Reg(3/16), and bisected otherwise. The interval arithmetic is in double
precision with every result rounded outwards (`math.nextafter`); the box corners are dyadic and exact. The result is
653760 excluded boxes and 11980 boxes in Reg(3/16), the smallest of side 2⁻⁸. The same branch and bound in exact
rational arithmetic (`twoedge.py exact 3/16`, about 15 minutes, not part of `verify.sh`) gives exactly the same
numbers (`logs/twoedge_exact.log`). (b) The constants of Steps A and B, as rational bounds.

*Remarks.* The local step uses only (BD)₂, (BD)₃, (PP')₂, (BP)₁, (BP)₂ and (DP')₂. Lemma 25 is far from sharp in the
middle: numerically the largest r + r' is the largest single reach plus at most 2·10⁻⁴, and for r = r' = 0.3 no cube
of side below 1 was found (6.5). What the lemma gives for FDD is:

**Corollary 26.** In an FDD covering, K₃ continues the segment of K₂ on exactly one of the edges e_A, e_C, and K₂ the
segment of K₃ on exactly one of e_B, e_D. Up to the symmetries of the square A B C D that keep its two diagonals, K₃
continues the segment on e_A and K₂ the one on e_D; then ℓ_B = ρ_B, ℓ_C = ρ_C and

    ρ_C + ℓ_D + ℓ_A + ρ_B ≥ 3 + (2/5)√(1−s),    ℓ_A, ℓ_D ≤ 1 − √(1−s),    ρ_B + ρ_C ≥ 1 + (12/5)√(1−s),

and the two pieces that each cube adds to the segment of the other have total length

    (ℓ_A − ρ_A) + (ℓ_D − ρ_D) ≥ 1 + (2/5)√(1−s) + 2(1−s).

*Proof.* If K₃ continued both segments, the far ends (1 − ℓ_A, 0, 0) and (1 − ℓ_C, 1, 1) of the two longest segments
would lie in K₃: if such an end were in K₂, then K₂, which contains A and C, would contain the whole segment, and
ℓ_v = ρ_v. Lemma 25 would give ℓ_A + ℓ_C < 1, so Σℓ_v < 3, against (5.8). With Lemma 23, K₃ continues exactly one of
the two segments, and in the same way K₂. The reflection y ↔ z exchanges B and D and fixes A and C; the reflection
(y, z) ↦ (1 − z, 1 − y) exchanges A and C and fixes B and D; they bring the two continued segments to e_A and e_D.
Then ℓ_B = ρ_B and ℓ_C = ρ_C, and (5.8) is the first inequality. Lemma 24 for K₃ (diagonal B, D, point (1 − ℓ_A, 0, 0))
and for K₂ (diagonal A, C, point (1 − ℓ_D, 0, 1)) gives the second, and the first two give the third. For the last,
Lemma 6 gives ρ_A + ρ_C ≤ s (segments of K₂ on e_A and e_C, both containing the points with x = 1) and ρ_B + ρ_D ≤ s
(segments of K₃ on e_B and e_D), so the first inequality gives
(ℓ_A − ρ_A) + (ℓ_D − ρ_D) = Σℓ_v − (ρ_A + ρ_C) − (ρ_B + ρ_D) ≥ 3 + (2/5)√(1−s) − 2s. ∎

So in an FDD covering, after a symmetry: K₂ contains A, C and the segment [1 − ρ_C, 1] of e_C and covers e_D from
1 − ℓ_D up to the point 1 − ρ_D where the segment of K₃ begins; K₃ contains B, D and the segment [1 − ρ_B, 1] of e_B and
covers e_A from 1 − ℓ_A up to 1 − ρ_A; K₂ ∪ K₃ covers the four edges of the face x = 1 (Corollary 18). Since each of the
four numbers ρ_C, ℓ_D, ℓ_A, ρ_B is at most 1, every two of them add up to at least 1 + (2/5)√(1−s); and the piece
[1 − ℓ_A, 1 − ρ_A] of e_A covered by K₃ and the piece [1 − ℓ_D, 1 − ρ_D] of e_D covered by K₂, which lie on the two
opposite edges of the face y = 0, have total length more than 1. We call this the *remaining case* of FDD; Theorem 28
below shows that it does not occur. The edges of the face x = 1 are essential: two cubes of Lemma 21 type, K₂ with
its rectangle on the face z = 1 and extra vertex A and K₃ with its rectangle on the face z = 0 and extra vertex D,
satisfy all the other conditions above, with Σℓ_v = 3.376 at s = 0.9999, but each meets the edge BC only in its own
end point (`twopath.py`, variant 3).

### 5.10 Pattern FDD is impossible

The edge BC of the face x = 1 is covered by K₂ ∪ K₃, so its midpoint lies in K₂ or in K₃. The next lemma says what
this costs the cube that contains it.

**Lemma 27 (half an edge of the face).** Let K be a cube of side s < 1 that contains A = (1,0,0), C = (1,1,1), the
midpoint M = (1,1,1/2) of the edge from C to B, the segment {(x,1,1) : 1 − ρ ≤ x ≤ 1} of e_C and a segment
{(x,0,1) : 1 − ℓ ≤ x ≤ 1 − m} of the line of e_D, where 0 ≤ ρ ≤ 1 and 0 ≤ m ≤ ℓ ≤ 1. Then

    ρ + (ℓ − m) < 1.

So a cube that contains a face diagonal AC and the half of the edge CB next to C meets the two x-edges e_C, e_D of the
side face z = 1 in total length less than 1, as long as its piece of e_C ends at C.

*Proof.* Put P = (1 − ρ, 1, 1), D₁ = (1 − ℓ, 0, 1), D₂ = (1 − m, 0, 1), T = ρ + ℓ − m and η = 1 − s. K contains the six
points A, C, M, P, D₁, D₂ exactly when |u·(X − Y)| ≤ s for every axis u = (a, b, c) and every pair X, Y; for a pair,
u·(X − Y) = ±aF + b·Δy + c·Δz, where F is one of ρ, ℓ, m, ℓ − ρ, m − ρ, ℓ − m. The conditions get weaker when s grows.

*Far from the parallel positions* (computer, `halfedge.py`, part (a)). Every rotation satisfies one of: (i) at s = 1
the conditions have no solution, or all solutions have T < 1; (ii) the rotation lies in Reg(1/8); (iii) it has an
axis u = (a, b, c) with |a|, |c| ≤ δ := 1/30, and all solutions at s = 1 have max(ρ, ℓ) + C_δδ < 1, where C_δ < 2.72 is
the constant of the next paragraph. In case (i) the lemma follows by monotonicity in s, in case (iii) from the next
paragraph (max(ρ, ℓ) can only decrease when s decreases), in case (ii) from the local step below.

*An axis near ±e₂.* Let u = (a, b, c) be an axis with |a|, |c| ≤ δ, oriented so that b > 0; then b ≥ d_δ := √(1 − 2δ²).
Put x = 1 − b, so that x(1 + b) = a² + c². The pairs C − A, M − D₁, M − D₂, C − D₁ and P − D₂, which have Δy = 1, give

    c ≤ x − η,   aℓ − c/2 ≤ x − η,   am − c/2 ≤ x − η,   aℓ ≤ x − η,   a(m − ρ) ≤ x − η.               (5.9)

If a = 0, then x ≥ η > 0 and |c| ≤ 2(x − η) < 2x, so x(1 + b) = c² < 4x², i.e. 1 + b < 4x, which is absurd. If a > 0,
then |c| ≤ 2x, so x(1 + b) ≤ a² + 4x², i.e. x(2 − 5x) ≤ a², hence x ≤ a²/(5d_δ − 3) and ℓ ≤ x/a ≤ δ/(5d_δ − 3) < 0.52δ.
If a < 0, then |c| ≤ 2x + 2|a| and x ≤ (a² + δ|c|)/(1 + d_δ) give |c| ≤ K|a| with K = (q + 2)/(1 − q), q = 2δ/(1 + d_δ),
and ρ − m ≤ x/|a| ≤ C_δδ with C_δ := (1 + K²)/(1 + d_δ) < 2.72. In both cases T = ρ + ℓ − m ≤ max(ρ, ℓ) + C_δδ.

*Near the parallel positions.* Let the rotation lie in Reg(ε), ε = 1/8. Number the axes so that the matrix with rows
u_k = (a_k, b_k, c_k) has off-diagonal entries of absolute value at most ε, and orient them so that a₁, b₂, c₃ > 0.
As in Lemma 25, a₁, b₂, c₃ ≥ d := √(1 − 2ε²) > 0.984, the determinant is 1, and every row is the cross product of the
next two; f := b₁² + c₁² ≤ 2ε² and 1/a₁ = (1 − f)^{−1/2} ≤ 1 + κ'f with κ' := ((1 − 2ε²)^{−1/2} − 1)/(2ε²) < 0.513.
Put x₂ = 1 − b₂ and x₃ = 1 − c₃. Besides (5.9) for u = u₂ we use

    b₃ ≤ x₃ − η (C − A),   −a₃ℓ ≤ x₃ − η (D₁ − A),   −a₃m ≤ x₃ − η (D₂ − A),   b₃ − a₃ρ ≤ x₃ − η (P − A)   on u₃,
    a₁ρ ≤ s + b₁ + c₁ (P − A),   a₁ℓ ≤ s − b₁ (C − D₁),   a₁ℓ ≤ s + c₁ (D₁ − A)   on u₁,

the relations b₁ = c₂a₃ − a₂c₃, c₁ = a₂b₃ − b₂a₃, b₃ = c₁a₂ − a₁c₂ and u₂·u₃ = 0, and T ≤ ρ + ℓ, T = (ρ − m) + ℓ.
In the bounds below for ρ and ℓ via u₁, the right sides lie in [0, 1], so dividing by a₁ costs at most κ'f. By the
previous paragraph a₂ ≠ 0.

Case I: a₂ > 0. As there, |c₂| ≤ 2x₂, x₂ ≤ k₂a₂² with k₂ := 1/(5d − 3) < 0.521, and ℓ ≤ k₂a₂.
(I-A) a₃ ≥ 0. Then b₁ + c₁ = −a₂(c₃ − b₃) − a₃(b₂ − c₂) ≤ −(d − ε)(a₂ + a₃), and |b₁| ≤ a₂(1 + 2k₂ε²), |c₁| ≤ εa₂ + a₃
give f ≤ F₁(a₂ + a₃)² with F₁ = (1 + 2k₂ε²)² + ε². So T ≤ ρ + ℓ ≤ s − (a₂ + a₃)(d − ε − 2εκ'F₁ − k₂) < s.
(I-B) a₃ = −β < 0. From u₂·u₃ = 0, b₃ = (a₂β − c₂c₃)/b₂, so b₃ ≥ a₂β − 2k₂a₂²/d and |b₃| ≤ (a₂β + 2k₂a₂²)/d, and the
bound for P − A on u₃ becomes βρ ≤ x₃ − b₃ ≤ (β² + b₃²)/(1 + d) − a₂β + 2k₂a₂²/d. If β ≥ a₂, this gives ρ < 0.075 and
T ≤ ρ + ℓ < 0.14. If β ≤ a₂/4, then b₁ + c₁ = −a₂(c₃ − b₃) + β(b₂ − c₂) ≤ −a₂(d − ε²(1/4 + 2k₂)/d − (1 + 2k₂ε²)/4) and
f ≤ F₄a₂² with F₄ = (1 + k₂ε²/2)² + (ε + 1/4)², so T ≤ s − a₂(d − ε²(1/4 + 2k₂)/d − (1 + 2k₂ε²)/4 − κ'F₄ε − k₂) < s.
If a₂/4 < β < a₂, the bound for βρ gives ρ < 0.49 and T < 0.55.
Case II: a₂ = −α < 0. By (5.9) for u₂, ρ − m ≤ (x₂ − η)/α, c₂ ≤ x₂ − η and −c₂ ≤ 2(x₂ − η) + 2αm.
(II-A) c₂ ≥ −α/2. Then |c₂| ≤ α/2 (if c₂ > 0, then c₂ < x₂ ≤ (α² + c₂²)/(1 + d) gives c₂ < α²/(1 + d − ε)), so
x₂ ≤ (5/4)α²/(1 + d) and ρ − m ≤ (5/4)α/(1 + d). If |a₃| ≤ α: b₁ = c₂a₃ + αc₃ ≥ α(d − ε/2) and f ≤ F₂α² with
F₂ = (1 + ε/2)² + (1 + ε)², so T ≤ s − α(d − ε/2 − (5/4)/(1 + d) − κ'F₂ε) < s. If a₃ > α: c₁ = −αb₃ − b₂a₃ ≤ αε − da₃
and f ≤ F₂a₃², so T ≤ s − a₃(d − (5/4)/(1 + d) − ε − κ'F₂ε) < s. If a₃ < −α: |b₃| = |αc₁ + a₁c₂| ≤ α(ε + 1/2), and
the bound for D₁ − A on u₃ gives ℓ ≤ x₃/|a₃| ≤ |a₃|(1 + (ε + 1/2)²)/(1 + d) < 0.09, so T < 0.17.
(II-B) c₂ < −α/2. From −c₂ ≤ 2x₂ + 2αm and x₂ ≤ (α² + ε|c₂|)/(1 + d) we get |c₂| ≤ α(q₂ + 2m)/(1 − q₂), q₂ = 2ε/(1 + d),
hence m > m₀ := ((1 − q₂)/2 − q₂)/2 > 0.155, and also |c₂| ≤ K₁α with K₁ = (q₂ + 2)/(1 − q₂). Next
b₃ = −αc₁ − a₁c₂ ≥ α(d/2 − ε) > 0, and b₃ < x₃ ≤ (a₃² + b₃²)/(1 + c₃) gives a₃² > b₃(1 + d − ε) ≥ q'α with
q' := (d/2 − ε)(1 + d − ε). If a₃ < 0, the bound for D₂ − A on u₃ gives |a₃|m < (a₃² + b₃²)/(1 + d), hence
m < |a₃|/(1 + d) + b₃^{3/2}/((1 + d)√(1 + d − ε)) ≤ ε/(1 + d) + ε^{3/2}/((1 + d)√(1 + d − ε)) < 0.08 < m₀, a
contradiction. If a₃ > 0, then c₁ ≤ −da₃, α < a₃²/q' ≤ (ε/q')a₃, ρ − m ≤ α(1 + K₁²)/(1 + d) and
f ≤ F₅a₃² with F₅ = (ε + ε/q')² + (1 + ε²/q')², so T ≤ s − a₃(d − κ'F₅ε − (1 + K₁²)ε/((1 + d)q')) < s.

In every case the bracket is positive and the small values are below 4/5 < √(2/3) ≤ s (the diameter of K is at least
|A − C| = √2); `halfedge.py`, part (c), recomputes all these constants as rational bounds. So T < s in Reg(1/8). ∎

*What the computer checks* (`halfedge.py`, about five minutes, run by `verify.sh`). (a) The branch and bound of
`twoedge.py` with six forms instead of two: for a box of rotations, the axes whose first component a has a fixed
sign give intervals for the six forms; T is bounded by its six expressions ρ + ℓ − m, ρ + (ℓ − m), ℓ − (m − ρ),
(ℓ − ρ) + 2ρ − m, 2ℓ − m − (ℓ − ρ), 2(ℓ − m) − (ℓ − ρ) + m; on the axes where a may vanish every pair is checked with
the forms in their intervals; and an axis with |a|, |c| ≤ 1/30 on the whole box allows the test of case (iii).
Outward-rounded double precision as in `twoedge.py`. Result: 841994 excluded boxes, 9195 boxes in Reg(1/8), 849141
splits, smallest box side 2⁻¹⁰. The same branch and bound in exact rational arithmetic (`halfedge.py exact`, about 40 minutes,
not part of `verify.sh`) also decides every box: 841989 excluded, 9196 in Reg(1/8), 849137 splits, smallest side 2⁻¹⁰
(`logs/halfedge_exact.log`); the counts differ slightly from the floating-point run because the exact bounds are a
little sharper. (b), (c): the constants above.

*Remarks.* Numerically the largest T is about 1 − 2.7√(1−s) (`logs/remlp.log`-type searches, 6.5): a cube that
almost contains the face x = 1 with a long segment at C. So the bound 1 is sharp as s → 1, as in Theorem 11. At s = 1
the lemma fails in two ways: the cube Q itself, and the cubes with one axis along e₂ and the other two turned by θ in
the plane y = 0, which give T = 2(1 − sin θ)/cos θ > 1 for θ < 36.87°, because both e_C and e_D then lie in the same
slab of width 1. For s < 1 the axis near e₂ must tilt, and the tilt costs one of ℓ and ρ − m (the paragraph on an
axis near ±e₂). Without M the statement is false: a path cube on the face z = 1 has T close to 2.

**Theorem 28 (pattern FDD is impossible).** If three cubes of side < 1 cover Q, no two of them contain the two
diagonals of one face while the third contains the opposite face. In particular pattern 3 of Lemma 2 does not occur.

*Proof.* Suppose K₁ contains the face x = 0, K₂ contains A and C, and K₃ contains B and D. By Corollary 26, after a
symmetry, K₃ continues the segment of K₂ on e_A, K₂ continues that of K₃ on e_D, and

    ρ_C + ℓ_D + ℓ_A + ρ_B ≥ 3 + (2/5)√(1−s),   ρ_A + ρ_C ≤ s,   ρ_B + ρ_D ≤ s                         (5.10)

(the last two by Lemma 6). By Corollary 18, K₂ ∪ K₃ covers the edge BC; K₂ ∩ BC and K₃ ∩ BC are segments that contain
C and B, so the midpoint M = (1,1,1/2) lies in K₂ or in K₃.
If M ∈ K₂: K₂ contains A, C, M, the segment [1 − ρ_C, 1] of e_C and the segment [1 − ℓ_D, 1 − ρ_D] of e_D, so
Lemma 27 gives ρ_C + ℓ_D − ρ_D < 1. But by (5.10) and ℓ_A ≤ 1,
ρ_C + ℓ_D − ρ_D ≥ ρ_C + ℓ_D + ρ_B − s ≥ 3 + (2/5)√(1−s) − ℓ_A − s ≥ 2 − s > 1.
If M ∈ K₃: the reflection z ↦ 1 − z maps K₃ to a cube that contains C, A, M, the segment [1 − ρ_B, 1] of e_C (the
image of e_B) and the segment [1 − ℓ_A, 1 − ρ_A] of the line of e_D (the image of e_A). Lemma 27 gives
ρ_B + ℓ_A − ρ_A < 1, while ρ_B + ℓ_A − ρ_A ≥ ρ_B + ℓ_A + ρ_C − s ≥ 3 + (2/5)√(1−s) − ℓ_D − s ≥ 2 − s > 1. ∎

Together with Corollary 12, two of the seven patterns of Lemma 2 are now excluded: FF and FDD. The proof of
Theorem 28 uses Corollary 18, Theorem 19 (through (5.8)), Lemma 6, Lemma 23, Lemma 25 and Lemma 27; Lemmas 21 and 24
are not needed for it.

### 5.11 Traces on opposite faces

Lemma 9 is a statement about limits. At a fixed side s < 1 its content is the following elementary bound, which
explains the holes of 6.3 but is not used in any exclusion so far.

**Lemma 29 (traces on opposite faces).** Let K be a cube of side s < 1 and j ∈ {1, 2, 3}. Let τ be the angle between
e_j and the axis of K closest to it, and put w = (s − cos τ)/sin τ if cos τ ≤ s and w = 0 otherwise (so w < tan(τ/2)).
Identify the two faces of Q perpendicular to e_j with [0,1]², and let T⁰, T¹ be the traces of K on them. Then
(a) T⁰ ∩ T¹ lies in a strip of width w (it is empty if w = 0), and the areas satisfy |T⁰| + |T¹| ≤ 1 + √2·w;
(b) if K contains the rectangle {(x, 0, z) : a ≤ x ≤ b, 0 ≤ z ≤ 1} (j = 3, ℓ = b − a > 0) and w ≤ (√3/2)ℓ, then T⁰ or
    T¹ lies in the strip {y ≤ 2w/ℓ} along the edge y = 0 of the square.

*Proof.* (a) A point q lies in T⁰ ∩ T¹ exactly when K contains both ends of the chord of Q over q, hence, by convexity,
the whole chord; by Lemma 8 these q lie in a strip of width w. The strip meets [0,1]² in area at most √2·w, so
|T⁰| + |T¹| = |T⁰ ∪ T¹| + |T⁰ ∩ T¹| ≤ 1 + √2·w. (b) Both traces contain the segment [a, b] × {0}. Suppose p ∈ T⁰ and
q ∈ T¹ have y-coordinates p_y, q_y > 0. The triangle with base [a, b] × {0} and apex p lies in T⁰ (convexity), and over
the midpoint m of the base it has height at least p_y·ℓ/2 (if the apex lies over the base, at least p_y/2; otherwise
the apex is at horizontal distance at most 1 from the far end of the base). The same holds for q and T¹. So T⁰ ∩ T¹
contains the base and the vertical segment of height h = min(p_y, q_y)·ℓ/2 over m, hence the triangle they span. Its
smallest width is h if h ≤ (√3/2)ℓ and larger than (√3/2)ℓ otherwise; since it lies in a strip of width w ≤ (√3/2)ℓ,
h ≤ w, i.e. min(p_y, q_y) ≤ 2w/ℓ. So T⁰ or T¹ has no point with y > 2w/ℓ. ∎

For a cube close to Q (τ of order √(1−s)) the strip has width of order √(1−s), so such a cube covers, up to this width,
at most one unit of area on each pair of opposite faces, and by (b) it covers essentially only one of the two faces
next to a long rectangle it contains. `traces.py` lists, for the six covers of Proposition 5, the traces of every
cube (6.3).

### 5.12 Two cubes and the three faces at a vertex

For a vertex w of Q let T(w) be the union of the three faces of Q that contain w (a "tripod" of faces). Its seven
vertices are all vertices of Q except the one opposite to w.

**Corollary 30 (tripod).** Two cubes of side s < 1 do not cover T(w). More precisely, if they contain the seven
vertices of T(w), then T(w) contains three parallel edges of Q of which the two cubes leave uncovered a total length
of more than (1 − s) + (2/5)√(1−s).

*Proof.* By symmetry w = 000. Let K_a, K_b contain the seven vertices other than 111. By Lemma 1 each cube contains at
most four vertices, and four only if they are the vertices of a face, so one of them, say K_a, contains the four
vertices of a face that does not contain 111, i.e. of one of the three faces of T(000). T(000) is invariant under
permutations of the coordinates, so we may assume that this face is x = 0; by convexity K_a contains it, and K_b
contains the other three vertices 100, 110, 101. The x-edges e₀₀, e₁₀, e₀₁ at (y, z) = (0,0), (1,0), (0,1) lie in
T(000). By Theorem 19, K_a meets the four x-edges in total length at most 1 − (2/5)√(1−s). K_b meets e₁₀ and e₀₁ in
segments that both contain the points with x = 1, and these two edges are diagonally opposite (offset (0, −1, 1)), so
by Lemma 6 the two segments have total length at most s; K_b ∩ e₀₀ has length at most 1. So the two cubes cover at
most 2 + s − (2/5)√(1−s) of the total length 3 of e₀₀ ∪ e₁₀ ∪ e₀₁. ∎

So in a covering of Q by three cubes of side < 1, each of the eight tripods T(w) needs all three cubes. The point of
the statement is how it fails when the closed tripod is replaced by a slightly smaller set: the next corollary shows
that a cube that contains a face and is close to Q leaves exactly such a set to the other two cubes.

**Corollary 31 (a face cube leaves a tripod to the other two cubes).** Let K₁ be a cube of side s < 1 that contains
the face x = 0, and for j = 2, 3 let w_j be the width of Lemma 29 for K₁ and the direction e_j. Then there are
y₀, z₀ ∈ {0, 1} such that every point of K₁ on the face y = y₀ has x ≤ 2w₂, every point of K₁ on the face z = z₀ has
x ≤ 2w₃, and (Theorem 16) K₁ does not meet the face x = 1. Consequently, if K₁, K₂, K₃ cover Q, then K₂ ∪ K₃ covers
the face x = 1, the part of the face y = y₀ with x > 2w₂ and the part of the face z = z₀ with x > 2w₃: the tripod
T((1, y₀, z₀)) without two strips along the face x = 0.

*Proof.* The closest axis to e_j makes an angle τ ≤ arccos(1/√3) with e_j, so w_j < tan(τ/2) < 0.52 < √3/2. Apply
Lemma 29(b) to K₁, with the coordinates permuted so that the rectangle is the face x = 0 itself (ℓ = 1): for j = 3
one of the traces of K₁ on z = 0, z = 1 lies in {x ≤ 2w₃}, and for j = 2 one of the traces on y = 0, y = 1 lies in
{x ≤ 2w₂}. The rest is Theorem 16. ∎

For a cube that contains a face and is tilted against Q by an angle of order √(1−s), w₂ and w₃ are of order √(1−s)
(Lemma 29), so the other two cubes must cover the tripod at a vertex of the opposite face up to two strips of width
O(√(1−s)); by Corollary 30 they cannot cover the whole closed tripod, so they depend on these strips. In the best
near-cover with three cubes close to Q (6.6, s = 0.9999) the cube that contains the face x = 0 is of this kind, and
its uncovered edge length (about 3.2√(1−s)) lies on the face x = 1 of that tripod. In the skeleton covers of
Proposition 5 the cube close to Q does not contain a face, but it covers the three faces at a vertex up to thin strips
in the same way, and the large hole lies on a face of the opposite tripod (6.6).

## 6. Numerical evidence (not proved)

All numbers in this section come from floating-point computations and from searches that can miss solutions.

### 6.1 Sharpness of F1

The sum in Theorem 11 comes close to 1 only when the cube is almost parallel to Q, with one long segment and three
short ones (`f1num.py` with its default 400000 samples: largest sums found 0.98 for s = 1, 0.84 for s = 0.999,
0.55 for s = 0.99). Local maximisation (`f1opt.py`, `logs/f1opt.log`) gives 0.562, 0.853, 0.952, 0.985 for
s = 0.99, 0.999, 0.9999, 0.99999, each time with three of the four heights equal to 0, so the largest sum seems to be
about 1 − 4.8√(1−s). `f1check.py` evaluates the bound G(1) of 5.1 on random frames (it also allows 1/c₁ inside the
minimum, which changes nothing).

### 6.2 Which patterns allow a covering of the skeleton

Pattern-constrained minimisation of the exact uncovered skeleton length (`pat_skel.py`, `deep.py`; raw output in
`logs/`). The vertex condition of a pattern is enforced by a penalty, so the best point of a run may violate it
slightly. Smallest uncovered length found:

| pattern | s = 0.9995 | remark |
|---|---|---|
| 0 FF– | 0.063 | impossible (Corollary 12) |
| 1 FLV | 0.063 | **0**: exact certificate, Proposition 5(c) (built by `flvcover.py`; this search did not find it) |
| 2 FEE | **0** | exact certificate, Proposition 5(a) |
| 3 FDD | 0.71 | impossible (Theorem 28) |
| 4 LLE(a) | 0.0075 | **0** at s = 0.9999, exact certificate, Proposition 5(b); at s = 0.9995 the search also returned skeleton covers of type FEE |
| 5 LLD | 0.036 | **0**: exact certificate, Proposition 5(d) (found by `skelsearch.py`) |
| 6 LLE(b) | 0.063 | **0** at s = 0.9999: exact certificate, Proposition 5(e) (found by `lleblp.py`; not by this search) |

The value 0.063 = 2√(2(1−s)) belongs to a family that recurs in all searches: two flat cubes almost parallel to Q and
a third cube containing a face (`configs/near_degenerate_s0.9995.json`). Its gap tends to 0 with 1−s but is not 0.

**Caution: the table does not give the gap of each pattern.** With the weight 20 of `pat_skel.py`, the best points
may leave prescribed vertices slightly outside their cubes, and the searches then drift to other patterns. The
near-degenerate family above, for instance, has vertex sets of sizes 4, 2, 2 (pattern FEE), yet it is what the FF
search returns. For FF the table value is provably not the gap of the pattern. By Theorem 11 and Corollary 7, any FF
configuration leaves at least 2(1 − m) of the four perpendicular edges uncovered, where m is the largest sum in
Theorem 11; numerically m ≈ 0.893 at s = 0.9995 (6.1), so the gap is at least about 0.21.
`pat_strict.py` repeats the searches with weight 10⁴; all best points then contain their prescribed vertices
(`logs/pat_strict_s0.9995.log`, 30 runs per pattern, s = 0.9995). A cube may contain further vertices, and the
configuration then belongs to other patterns as well:

| pattern | weight 20 (table above) | weight 10⁴ |
|---|---|---|
| 0 FF– | 0.063 | 0.214 |
| 1 FLV | 0 | 0.225; 0.104 from a targeted start (`configs/flv_strict_s0.9995.json`); **0** by Proposition 5(c) |
| 2 FEE | 0 | 0.022 (0 exists, Proposition 5(a)) |
| 3 FDD | 0.71 | 1.036 (far from the smallest gap: see 6.5; impossible by Theorem 28) |
| 5 LLD | 0 | 0.030; **0** by Proposition 5(d) |
| 6 LLE(b) | 0 | 0.292 (one cube contains the face z = 1, so this is also an FEE configuration); 0.218 with `skelsearch.py`; **0** at s = 0.9999 by Proposition 5(e) |

The FF value 0.214 agrees with the lower bound above, so for FF the argument of Corollary 12 is sharp on the edges.
For FLV and LLD the searches missed the skeleton covers of Proposition 5(c), (d), so none of these values should be
read as a lower bound. In both covers a cube contains a vertex outside its part of the pattern: in (c) the cube of the
vertex 111 also contains 110, which makes the configuration one of type FEE as well; in (d) the path cube 100, 110, 111
also contains 101, i.e. the face x = 1, which makes it one of type FLV as well. The FDD value is far off: 6.5 gives FDD
configurations with uncovered skeleton length 0.744, 0.380, 0.202, 0.111 at s = 1 − 10⁻³, 1 − 10⁻⁴, 1 − 10⁻⁵, 1 − 10⁻⁶,
about 3.5(1−s)^{1/4}. Apart from FF and FDD, which are excluded, no pattern is known to keep a gap as s → 1: FEE,
LLE(a), FLV, LLD and LLE(b) have skeleton covers. For LLE(b) the cover was hard to find: `skelsearch.py` (150 runs)
gives 0.218 at s = 0.9995. `lleblp.py` fixes the natural covering structure: the x-edges at (y,z) = (0,0), (0,1), (1,0)
are covered by the two path cubes from their ends and by the third cube in the middle of one of them (the third cube
cannot meet the x-edge at (0,0) at all, by Lemma 6, since it contains the whole x-edge at (1,1)), and the edges at 011
and 111 by the third cube from 011, 111 and by a path cube from the other end. For given rotations it solves a linear
program for the largest common overlap m, and it searches the rotations. At s = 0.9995 the best m found is −0.0115
(40 runs, `logs/lleblp_s0.9995.log`; a local refinement gives −0.0114): with those rotations every placement leaves a
gap of at least 0.0114 on some edge, and the best one leaves gaps of that size on seven edges at once. Started from
these rotations at s = 0.9999, the search finds m = +0.0086, i.e. a skeleton cover; rebuilt with room for an exact
check, this is Proposition 5(e) (the steps are listed in the docstring of `lleblp.py`). (In the cover the third cube is a path cube 001, 011, 111, so it is also an LLE(a) configuration.)
For FF, Theorem 19 proves a gap of at least (4/5)√(1−s); the value found, 0.214, is about 9.6√(1−s).

### 6.3 The holes

The skeleton covers (a), (b) of Proposition 5 leave one macroscopic hole in a face (uncovered area computed by polygon clipping, `exact.py`):

- FEE, s = 0.9995: 8.6 % of the face z = 1 (`figures/fee-hole.png`). Minimising the area from there gives 6.35 %,
  at the price of a gap of 7·10⁻⁶ in the skeleton (`configs/fee_area_polished_s0.9995.json`).
- LLE(a), s = 0.9999: 8.4 % of the face y = 1 (`figures/lle-hole.png`).

In both cases the hole is a triangle between an edge of the face, the straight boundary of the trace of a prism-like
cube, and a slanted side of the trace of another cube. In both cases one of the three cubes is almost parallel to Q,
and over most of the hole no other cube reaches either end of the chords perpendicular to the holed face, while the
almost parallel cube covers only one of the two ends — the situation that Lemma 9 forbids in a limit of coverings.
The hole does not close as s approaches 1: for the stored FEE configurations it is 8.6 % at s = 0.9995 and 8.2 % at
s = 0.9998 (`configs/fee_skeleton_cover_s0.9998.json`).
At fixed s this is Lemma 29: in the FEE cover the cube near Q covers 95.6 % of the face z = 0, so by Lemma 29(a) it can
cover at most 1 + √2·w − 0.956 = 0.048 of the face z = 1 (w = 0.003 for it); it covers 0.3 %. In all six covers of
Proposition 5 a cube near Q covers almost all of one face of each pair and almost nothing of the opposite one
(`traces.py`).

### 6.4 Search for a full covering

`camp.py` minimises (uncovered boundary area) + (uncovered skeleton length) from structured random starts:
84 runs at s = 0.9995 and 84 at s = 0.9999. No covering was found. The best values, 0.086 (area 0.012 + skeleton
0.074) and 0.036 (0.005 + 0.032), are about 3.6–4 times √(1−s) and belong to nearly degenerate families (two cubes
almost equal to Q).
As a check of the tools, the same objective with four cubes of side 0.95 reaches 0, and an interior grid confirms the
covering (`configs/four_cubes_cover_s0.95.json`).

### 6.5 Other observations

- The skeleton covers of Proposition 5(a), (b) are built from cubes of "two-dimensional type": a square containing a
  unit chord (for which the two reaches h, h' at the ends of the chord satisfy h + h' + hh' ≤ 1), times an interval,
  with the three intervals along three different coordinate axes. In (c) and (d) the cubes are close to this type.
- **A face cube can reach about √2 − 1 along two adjacent edges.** Theorem 11 bounds the sum of the four heights of a
  cube containing a face by 1, and its extreme cubes have one long height and three short ones. Two adjacent heights
  can both be large: `adjheight.py` finds cubes containing the face x = 0 and the points (h,0,0), (h,0,1) with
  h = 0.382 at s = 0.9995 and h = 0.400 at s = 0.9999, close to √2 − 1 = 0.414. They are turned by about 45° about an
  axis close to e₂, and their heights on the x-edges at y = 1 are almost 0. The face cube of Proposition 5(c) is of this
  kind (heights 0.379 at y = 0 and 0.0026 at y = 1); the earlier FLV searches never reached this position.
- Linear certificates on the edges (weights w_e ≥ 0 with Σ_i max_K Σ_e w_e·|K ∩ e| < Σ_e w_e) are too weak: they only
  see the convex hull of what a single cube can do.
- **The x-edges alone do not exclude FDD.** In an FDD configuration that admits no FLV assignment, K₂ contains
  exactly the vertices 100, 111 and K₃ exactly 101, 110 (Lemma 1). By Theorem 11, K₁ covers less than 1 of the four
  x-edges, so an argument with the x-edges alone would need each of K₂, K₃ to cover at most 3/2 of them. That fails:
  `diagcov.py` finds cubes containing 100 and 111, with no other vertex in their interior, that cover 1.688 of the
  x-edges for s = 0.9999 and 1.896 for s = 0.999999 (`logs/diagcov_*.log`). A third vertex of the face x = 1 (101
  or 110) lies on their boundary, so they are limits of cubes containing a path of three vertices; they cover most of
  two x-edges, and their cover seems to tend to 2 as s → 1. (A first Nelder–Mead search of ours reported 1.39; that
  was a failure of the search.) The same cubes also cover about 3 of the 4 edges of the face x = 1, so a linear
  certificate with weights on the x-edges and on the edges of the face x = 1 fails as well. In them an x-edge lies in
  a face plane of the cube, so the value is not robust: rounding the printed centre and rotation vector to 8 digits
  makes that edge drop out.
- **Two cubes for FDD.** In FDD, K₂ ∪ K₃ cover the edges of the face x = 1 (Corollary 18), and K₁ covers less than 1
  of the x-edges (Theorem 11). So FDD would be excluded by the two-cube statement: *if cubes K₂ ∋ 100, 111 and
  K₃ ∋ 101, 110 of side s < 1 cover the four edges of the face x = 1, then K₂ ∪ K₃ covers at most 3 of the four
  x-edges* (by Theorem 19, 3 + (2/5)√(1−s) would be enough). `fddpair.py` maximises the length covered by the union
  under these conditions (`logs/fddpair.log`, 18 runs per side). The largest values found are 2.401, 2.667, 2.813 and
  2.895 for s = 1 − 10⁻³, 1 − 10⁻⁴, 1 − 10⁻⁵ and 1 − 10⁻⁶, that is 3 − 3.3(1−s)^{1/4} each time. So the statement
  looks true, but with a margin that tends to 0. In the maximisers one cube almost contains the whole face x = 1 and
  covers about 1 of the x-edges, as in Theorem 11. The other is a path cube that almost contains a side face of Q
  (y = 0 or z = 0) and covers almost 2. (Theorem 28 excludes FDD without proving this two-cube statement.)
- **FDD is not separated from coverings by a fixed amount.** `fddfam.py` adds to these pairs a cube containing the
  face x = 0 that reaches as far as possible into what the pair leaves of the x-edges, and polishes the three cubes on
  the whole skeleton. The resulting FDD configurations leave 0.744, 0.380, 0.202 and 0.111 of the skeleton uncovered at
  the same four sides, 4.2, 3.8, 3.6 and 3.5 times (1−s)^{1/4} (`configs/fdd_family_s*.json`, `logs/fddfam.log`); only
  x-edges stay uncovered. At s = 0.9999 the vertex sets are exactly those of FDD. In the other three configurations one
  cube also has a third vertex of the face x = 1 on its boundary (margin above −3·10⁻⁸), so they are limits of
  configurations with exactly the FDD vertex sets. The path cube is tilted by about 1.7(1−s)^{1/4} radians (9.6°,
  5.4° and 3.05° at s = 1 − 10⁻⁴, 1 − 10⁻⁵, 1 − 10⁻⁶), the other two by angles of order √(1−s).
- **Where (1−s)^{1/4} comes from: the path cube.** In the family above, the path cube contains a vertex of the face
  x = 1 and almost all of an adjacent side face. In coordinates where the vertex is B = (1,1,0), it contains B and the
  rectangle R_w = [w,1] × [0,1] × {1}. `lrect.py` computes the smallest w for which a cube of side s contains R_w and B
  (`logs/lrect.log`): w_min = 0.157, 0.0906, 0.0519, 0.0295, 0.0167 for s = 1 − 10⁻⁴, …, 1 − 10⁻⁸. That is
  1.57, …, 1.67 times (1−s)^{1/4}, approaching (8(1−s))^{1/4} = 1.682(1−s)^{1/4}. The optimal cubes are turned by
  9.6°, 5.4° and 3.0° at s = 1 − 10⁻⁴, 10⁻⁵, 10⁻⁶, like the path cubes of the family. The family leaves two strips of
  about this width uncovered, which matches its gap of about 3.4(1−s)^{1/4} ≈ 2·w_min.
  Lemma 21 (5.8) proves w_min ≥ (6/5)(1−s)^{1/4}; a heuristic expansion gives the constant 8^{1/4}. First, the unit
  side of R_w in the y-direction fits only if the cube turns about the x-axis by an angle α with α²/2 ≥ 1 − s. Second, this tilts the z-axis of the cube
  against the y-direction, so the extent of R_w ∪ {B} along that axis grows by α, which must be paid by a turn ψ about
  the y-axis with ψ²/2 ≥ α + (1 − s). Third, that turn costs ψ along the x-axis, so w ≥ ψ. Together,
  w ≳ (2√(2(1−s)))^{1/2} = (8(1−s))^{1/4}; equivalently, the smallest side of a cube that contains R_w and B is
  1 − w⁴/8 + o(w⁴). A turn about the z-axis does not help in the first step, because it makes the x-side of R_w count
  against the y-extent at first order.
- **Two simpler statements that would give the two-cube statement are false.** For an x-edge v let ℓ_v be the length
  of the segment of e_v ending at the face x = 1 that K₂ ∪ K₃ cover without gap; FDD needs Σℓ_v > 3 (Theorem 11).
  (i) "For one of the diagonal pairs (e_A, e_C), (e_B, e_D) the two values ℓ add up to at most 1" fails: at
  s = 0.9999, a cube K₂ that contains the face x = 1 and meets e_A and e_D in segments of length 0.4 (F1 allows this),
  together with a path cube K₃ that contains D and the part x ≥ 0.157 of the face y = 1 (as in Lemma 21), covers the
  four edges of the face x = 1 and gives 1.243 for both pairs (Σℓ = 2.49). Without the face-edge condition both pairs
  can even reach 1.688 (Σℓ = 3.38). (ii) "One of K₂, K₃ meets the x-edges in total length at most 1" fails as well:
  both can meet them in 1.688 while the edges of the face x = 1 are covered (sum 3.38 > 3); the two cubes then lie
  along the same side face and cover the same two x-edges, so their union is only 1.69. So a proof has to bound the
  union, not the sum of the two lengths, and has to use the edges of the face x = 1 (numerical; `fddpair.py`-type
  searches and direct constructions).
- **Two path cubes do not beat a face cube plus a path cube.** Two cubes of Lemma 21 type, one with extra vertex A
  and its rectangle on e_C, e_D, the other with extra vertex D and its rectangle on e_B, e_C, give Σℓ = 2.53 at
  s = 0.9999 but leave a piece of length 0.014 ≈ √(2(1−s)) of the face edge AB uncovered next to B; B is a corner of
  the rectangle of K₃, and covering even a short piece from a corner of the rectangle is expensive (next bullet).
  Replacing the first cube by one with extra vertex C and its rectangle on e_A, e_B leaves the same piece of AD
  uncovered next to A (`twopath.py`, `logs/twopath.log`). The largest values of Σℓ found remain those of the face cube
  plus a path cube. A third pair, K₂ with extra vertex A and its rectangle on e_C, e_D and K₃ with extra vertex D and
  its rectangle on e_A, e_B, gives Σℓ = 3.376, but the edge BC is then uncovered except for its end points; this is
  the configuration of the remaining case of Corollary 26 without the face edges.
- **Covering from a corner of the rectangle.** If the path cube of Lemma 21 must also contain (1, 0, 1 − h), i.e.
  cover a piece of length h of the edge of the face x = 1 that leaves the corner (1,0,1) of R_w towards the fourth
  vertex (1,0,0), the smallest w found grows quickly with h: 0.157, 0.162, 0.213, 0.394, 0.537 for h = 0, 0.001, 0.01,
  0.05, 0.1 and 0.593 for h = 0.25 and 0.5 (`transverse.py`, `logs/transverse.log`, s = 0.9999). From the extra vertex B, in contrast, the optimal cube of `lrect.py` itself already covers the
  edge towards (1,0,0) except a piece of length 0.014 ≈ √(2(1−s)) at the far end (`logs/twopath.log`); this is the
  non-robustness of F1 described below.
- **Reach past a face diagonal (Lemma 24).** `diagreach.py` (`logs/diagreach.log`) maximises, over cubes containing
  B and D, the reach r on the line of e_A and the sum r + r' of the reaches on the lines of e_A and e_C. The largest
  r found is 0.853 = 1 − 4.7√(1−s) at s = 0.999 and 0.952 = 1 − 4.8√(1−s) at s = 0.9999 (the extreme cubes of
  Theorem 11), against the bounds 0.967 and 0.990 of Lemma 24. The largest r + r' found exceeds it by at most 2·10⁻⁴
  and is reached with one of r, r' almost 0. Reaching on both lines is much harder than the sum suggests: the smallest
  cubes found that contain B, D, (1 − r, 0, 0) and (1 − r, 1, 1) have sides 0.954, 0.965, 0.987 and 1 for
  r = 0.05, 0.1, 0.2 and 0.3 (for r = 0.3 no cube of side below 1 was found). Lemma 25 proves the weaker bound
  r + r' < 1; with Lemma 23 it leaves only the case in which each cube continues exactly one segment of the other,
  with Σℓ = ρ_C + ℓ_D + ℓ_A + ρ_B after a symmetry (Corollary 26).
- **F1 is robust if the cube keeps a fixed part of every edge of the face.** `robustf1.py` (`logs/robustf1.log`,
  s = 0.9999) maximises the length in which a cube meets the four x-edges when it contains only A, C and the points at
  distance θ from A and from C on the four edges of the face x = 1 (for θ = 1/2: the four midpoints of these edges).
  Largest values found: 0.975, 0.979, 1.009 and 1.252 for θ = 1/2, 0.2, 0.1 and 0.05. The maximisers are cubes of the
  family of `transverse.py` with h = h2 = θ (rectangle on two x-edges, plus pieces of length θ of both face edges
  towards the fourth vertex); for θ ≥ 0.2 they have w ≈ 0.595. So, numerically, a cube that covers at least 1/5 of
  every edge of the face from its own two vertices covers less than 1 of the x-edges, as if it contained the whole
  face; the failure of robustness below needs a face edge that is left almost entirely to the other cube.
- **F1 is not robust.** The path cube of the family at s = 1 − 10⁻⁶ contains three vertices B, C, D of the face
  x = 1 and the edge from B to the fourth vertex A except a piece of length 0.0014 ≈ √(2(1−s)) next to A, yet it
  covers 1.896 of the four x-edges. Theorem 11 gives less than 1 when A is in the cube too. So any argument that uses
  F1 for cubes which only nearly contain a face has to work at the scale √(1−s).
- **The remaining case of FDD (Corollary 26; Theorem 28 settles it, the numbers are kept as a check).** `remlp.py`
  (`logs/remlp.log`) writes this case as a linear programme for fixed rotations of K₂ and K₃ (the containments listed
  after Corollary 26, a common point of K₂ and K₃ on each edge of the face x = 1, ρ_A ≤ ℓ_A and ρ_D ≤ ℓ_D) and
  searches the two rotations with CMA-ES. At s = 0.9999 the largest Σ = ρ_C + ℓ_D + ℓ_A + ρ_B found is 2.658 = 3 −
  3.4(1−s)^{1/4}: K₂ is a path cube on the face z = 1 and K₃ almost contains the face x = 1 with a long segment at B,
  and K₃ hardly continues e_A (ℓ_A ≈ 0). A covering needs every two of the four numbers to add up to more than 1. With
  ρ_B + ρ_C ≥ 1 the largest Σ found is still 2.658; with ρ_B + ρ_C ≥ 1 and ℓ_A + ℓ_D ≥ 1 it is 2.539 (2.842 = 3 −
  5.0(1−s)^{1/4} at s = 1 − 10⁻⁶; there the search without extra conditions found only 2.832, so the searches at s = 1
  − 10⁻⁶ are less reliable); with ρ_C + ℓ_D ≥ 1 and ℓ_A + ρ_B ≥ 1 it is 2.536. With all six conditions no feasible
  pair of rotations was found at s = 0.999 and 0.9999; the smallest violation found is (1 − s)/2, the violation of K₂
  = K₃ = Q. The largest value found of the smallest of the six sums is 0.916 = 1 − 0.84(1−s)^{1/4} at s = 0.9999 and
  0.947 = 1 − 1.67(1−s)^{1/4} at s = 1 − 10⁻⁶. In these configurations K₃ is a path cube on the face z = 0 and K₂ is
  turned about the z-axis by an angle φ (sin φ ≈ 0.18 at s = 0.9999) and covers almost all of the edges BC and CD,
  which the path cube cannot cover from the corner B of its rectangle. The constraints with non-zero dual values are
  only the slabs of the two axes of K₂ nearest to e₁ and e₂ at the four points A, C, (1 − ρ_C, 1, 1), (1 − ℓ_D, 0, 1).
  For the axes (cos φ, −sin φ, 0) and (sin φ, cos φ, 0) these slabs give ρ_C ≤ (s − sin φ)/cos φ and ℓ_D ≤ (s − cos
  φ)/sin φ, whose sum is at most (1 + t²)/(1 + t) < 1, t = tan(φ/2): a two-dimensional form of F1. Heuristically ℓ_D ≈
  φ/2, ρ_C ≈ 1 − φ and ρ_B ≈ 1 − w with w the cost of the path cube; balancing ρ_C + ℓ_D against ℓ_D + ρ_B gives φ ≈ w
  and a smallest pair sum of about 1 − w/2 ≈ 1 − 0.85(1−s)^{1/4}, which fits s = 0.9999 (at s = 1 − 10⁻⁶ the search is
  again less reliable). So, numerically, the remaining case is impossible, but the smallest pair sum seems to tend to
  1 as s → 1. The proof of Theorem 28 does not go through these pair conditions: the midpoint of BC puts one of the
  two cubes into the rigid situation of Lemma 27.

### 6.6 How the near-covers are built

`frames.py` prints, for a stored configuration, the angle between each cube's frame and the nearest frame of Q (the
minimum over the 24 rotations of the cube), the vertices each cube contains, the faces on which its trace has area at
least 0.9, and the uncovered area of each face. For the six skeleton covers of Proposition 5 (floating-point
configurations; angles in units of √(1−s) in brackets):

| cover | cube near Q | cube turned ≈ 45° | third cube | main hole |
|---|---|---|---|---|
| FEE, s = 0.9995 | 2.0° (1.6): 110, 111; traces x=1, y=1, z=0 | 43.0°: face y=0 | 24.9°: 010, 011 | z=1, 8.6 % |
| LLE(a), s = 0.9999 | 1.8° (3.2): 000, 001, 010; x=0, y=0, z=1 | 43.9°: 100, 110; trace z=0 1.000 | 25.1°: 011, 101, 111 | y=1, 8.4 % |
| FLV, s = 0.9995 | 1.8° (1.4): 110, 111; x=1, y=1, z=1 | 45.0°: face x=0 | 22.7°: 100, 101, 110 | z=0, 7.4 % |
| LLD, s = 0.9995 | 2.0° (1.6): 011, 101; x=0, y=1, z=1 | 42.9°: face x=1 | 25.3°: 000, 001, 010 | y=0, 8.9 % |
| LLE(b), s = 0.9999 | 1.8° (3.2): 001, 011, 111; x=1, y=1, z=1 | 42.4°: 000, 001, 010; trace x=0 1.000 | 25.4°: 100, 101, 110 | y=0, 8.7 % |
| FLV strict, s = 0.9999 | 2.2° (3.8): 111; x=1, y=1, z=1 | 36.7°: face x=0 | 16.1°: 100, 101, 110 | y=0, 4.5 % |

So every skeleton cover found has the same structure. Exactly one cube is close to Q (tilted by 1.4–3.8 √(1−s)); its
traces cover at least 94 % of each of the three faces at some vertex v. A second cube is turned by 37–45° and covers
(at least 99.9 % of) one of the three faces at the opposite vertex −v; the third is turned by 16–25°. The main hole
lies on one of the faces at −v: the two turned cubes have to cover the tripod T(−v) of 5.12 except thin strips that
the cube near Q reaches, which by Corollary 30 they cannot do for the closed tripod. On the edges the strips suffice,
on the faces they do not.

The best near-covers of the area search (6.4) are different: all three cubes are close to Q. At s = 0.9999 the
angles are 3.9°, 0.9°, 1.5° (6.9, 1.6, 2.7 √(1−s)); the first cube contains the face x = 0, the second 100 and 110,
the third 101 and 111 (pattern FEE), the uncovered area is 0.0046 and the uncovered edge length 0.032 ≈ 3.2√(1−s), on
the edges of the face x = 1 near the vertices 101 and 110. There every gap is of order √(1−s). For instance, the
second cube covers the face y = 0 up to height z ≈ 0.985–0.993, and the third covers it from z ≈ 0.991 up; so the
second cube contains 110 and the face y = 0 up to two strips of width of order √(1−s) (along z = 1 and along x = 0),
and Lemma 21, which forces a strip of width of order (1−s)^{1/4} when only the strip along x = 0 is allowed, is not in
force.

*A heuristic for cubes close to Q (not a proof).* Consider the four edges of a given direction, say the x-edges, at a
height x = t. If three cubes cover them, one cube contains two of the four points at height t (pigeonhole), hence the
segment between them, which has length at least 1 and is perpendicular to e₁. A cube tilted against Q by a small angle
can contain such a segment only if the corresponding axis is tilted by at least arccos s ≈ √(2(1−s)), and it can do so
for all heights in an interval of fixed length only if its rotation about the normal of the face that contains these
segments is of order (1−s): it then contains a strip of that face of full width. Writing the rotation of each cube as
√(1−s)·Ω and keeping only first-order terms, each cube covers at a given height at most one of the four parallel edges
unless it is in this "strip" position, and the three directions together, with Lemma 1, leave few arrangements; the
one found by the search consists of two cubes that contain (up to strips of width O(√(1−s))) two adjacent faces and a
third cube that would have to contain four vertices not in one face. The deviations from the first-order picture are
of order √(1−s), which is why the gaps of the cubes-close-to-Q regime are of that order and why the estimates needed
there must be sharp at that order, like Theorem 19.

### 6.7 How far a turned cube containing a face reaches

For a unit cube K that contains the face F = {x = 0} of Q let r_e be its reach along the x-edge e (K ∩ e = [0, r_e]).
For a given frame the largest reaches over all positions have a closed form (`cornerlaw.py`), so the following
statements about cubes containing F were tested on frames rather than by searches over positions; the frames are
random (uniform, near the frame of Q, prisms and slightly tilted prisms), so they are evidence, not bounds.
If K is a prism with axis e₂ (its sections y = const are one square turned by θ in the (x, z)-plane), its reaches
along the two edges in z = 0 are (1 − T)/(1 + T) and along the two edges in z = 1 they are T, T = tan(θ/2) (or the
other way round), so (1 + r)(1 + r′) = 2. The plane-sum law (Corollary 52, proved) is the consequence of this
picture that Proposition 53 needs. Numerically the sharper product law
min{(1 + max(r₀₀, r₁₀))(1 + max(r₀₁, r₁₁)), (1 + max(r₀₀, r₀₁))(1 + max(r₁₀, r₁₁))} ≤ 2 also holds, with equality
only at the prisms (largest value 2.000000 on about 11000 frames), and so does (1 + r₀₀)(1 + r₁₁) ≤ 2; neither is
proved. The sum r₀₀ + r₁₁ tends to 1 as K approaches Q (for the prisms it is (1 + T²)/(1 + T)), so Lemma 34 is sharp;
an earlier version of this section gave about 0.80 for its largest value, from a search that stayed away from the
frame of Q. `facereach.py` (a search over rotations for point sets, which can miss solutions) found, for cubes with
frame angle at least 0.02 that contain F and the points (R, 0, 0), (R, 1, 0), the largest reach along e₀₁ to be
(1 − R)/(1 + R) up to the resolution of the search, for R = 0.6, 0.7, 0.8, 0.9, 0.95. With the weaker trade-off
(1 + min)(1 + max) ≤ 2 for the pairs of edges in the planes y = const and z = const in place of Corollary 52, case (1)
is not excluded at the level of the x-edges (`facereach.py gaps` finds reaches with slack 0.05 that no turned cube
has); with Corollary 52 it is (Proposition 53).

For case (2) of Proposition 47 the corresponding object is a unit cube M that contains 000, 010 and 001 but not 011.
Its reaches along e₀₀, e₁₀, e₀₁ are defined as before, and M ∩ e₁₁ is a segment [p, q] with p > 0 or empty; such cubes
can meet e₁₁ (for h = 0.02, 0.1, 0.3, 0.6 a search found cubes containing 000, 010, 001 and (h, 1, 1) with an axis
that separates 011 from them). The argument of Proposition 53 excludes case (2) if M satisfies Corollary 52 with r₁₁
replaced by q (0 if M misses e₁₁). When M misses e₁₁ this follows from Lemma 54 (proved; Proposition 55). When M meets
e₁₁ it suffices, besides Lemma 34, that r₀₀ + q < 1 and that the corner laws with q at 11 hold (q + min(r₁₀, r₀₁) < 1,
r₁₀ + min(r₀₀, q) < 1, r₀₁ + min(r₀₀, q) < 1). `facereach.py paths 0.05` (frame angle ≥ 0.05, q = 0 when M misses e₁₁)
found 0.975 for the largest value of the smaller plane sum and 0.9998 for the largest r₀₀ + q, both at cubes that miss
e₁₁, the second next to the corner cube P₀₀₀ (which contains e₀₀ and meets e₁₀ and e₀₁ only at x = 0); so they concern
Lemma 54. For cubes that meet e₁₁, `facereach.py meets 0.02` maximises each law over the positions by linear
programming and over the frames by Nelder–Mead: it found 0.911 for r₀₀ + q, 0.986 for r₁₀ + min(r₀₀, q), 0.977 for
r₀₁ + min(r₀₀, q) and 0.830 for q + min(r₁₀, r₀₁), the second and third at frame angles 0.029 and 0.020. So these
laws, if true, are sharp at the frame of Q. (An earlier version said that they are also sharp at P₀₀₀; that came from
cubes that miss e₁₁.) They cannot be dropped: M with (r₀₀, r₁₀, r₀₁) = (0.437, 0.714, 0.157), M ∩ e₁₁ =
[0.157, 0.437], and E with (ρ₀₀, ρ₁₀, ρ₀₁, ρ₁₁) = (0.307, 0.311, 0.563, 0.563) satisfy Lemmas 34 and 54 and
r₀₀ + q < 1 for M, Lemma 34, Lemma 51 and Corollary 52 for E, the disjointness of all four uncovered sets, and the
first-order order of the remark after Lemma 50 for λ > 0 (uncovered set of e₁₁ lowest, then e₀₁, then e₀₀). Of the
laws with q, only r₁₀ + min(r₀₀, q) < 1 fails, and the width search of `facereach.py example` finds no turned unit
cube with these reaches of M (smallest largest width 1.006 for frame angle ≥ 0.02). The four laws with q are now
proved (Lemma 56), and case (2) is excluded (Proposition 57).

### 6.8 Coverings at s = 1 without a translate

Example 41 covers Q at s = 1 with three cubes none of which is a translate of Q, all with the axis e₃. For limit cubes
none of which has a coordinate axis among its axes, Lemma 9 adds nothing to the covering (remark after Corollary 63).
`thick.py` minimises the uncovered boundary area at s = 1 over three unit cubes all of whose axes make an angle of at
least β with every coordinate axis (8 runs per β, `logs/thick_s1.log`; a search, not a bound):

| β | 2° | 5° | 10° | 20° |
|---|---|---|---|---|
| smallest uncovered area found | 0.006 | 0.038 | 0.083 | 0.24 |

At 2° the best point has all three cubes close to Q. Without such a constraint, but with every cube at least α away
from the frames of Q in the sense that some axis of it is at least α away from every coordinate axis, a search with
the vertex conditions of each of the five open patterns (outside the repository, 8 runs each) gave a smallest
uncovered area of 0.008, 0.022, 0.031, 0.047 for α = 5°, 10°, 15°, 20°; in many of the best points a cube has an axis
along a coordinate axis, as in Example 41.

So the open case seems to split in two. If every cube is thick in every direction by a fixed angle, the covering at
s = 1 alone seems to fail by a fixed amount, which a branch and bound could try to prove; Proposition 65 proves it for
the angle 32°, with weights on points of ∂Q in place of areas. If some cube has an axis
close to a coordinate axis, Lemma 8 makes its strip of full chords thin, so double coverage in the sense of Lemma 9
holds up to thin strips; this has to be used. In both parts the margin tends to 0 near configurations with cubes close
to Q, which are the limits with two or three translates (item 3 of section 7).

## 7. What is missing

1. Other one-cube statements of the kind of Theorem 11 and Lemma 27, and an order of exclusion. All five remaining
   patterns have skeleton covers (Proposition 5), so edge arguments cannot exclude any of them as they stand. They
   could still exclude the strict forms that remain once other patterns are excluded. A covering may admit assignments
   of several types, so the patterns can be excluded in an order in which each step assumes that the covering has no
   assignment of an earlier type. In the covers (c), (d), (e) of Proposition 5 a cube contains an extra vertex that
   gives an assignment of type FEE, FLV and LLE(a) respectively. Once FEE is excluded, one may assume in FLV that the
   cube of the vertex 111 contains no other vertex of the face x = 1 (110 or 101 would give an FEE assignment, 100 an
   FDD assignment); once FLV is excluded, one may assume in LLD that no cube contains a face; once FEE, LLE(a) and FLV
   are excluded, one may assume in LLE(b) that the cube of 011, 111 contains no other vertex and that no cube contains
   a face (a third vertex such as 001 or 101 would give an LLE(a) assignment, a face an F assignment). FEE, LLE(a) and
   FLV have strict skeleton covers (Proposition 5(a), (b), (f)), so they need the faces in any case; for the strict
   forms of LLD and LLE(b) no skeleton cover is known (at s = 0.9999 `skelsearch.py` in strict mode reached 0.0155 for
   LLD and 0.19 for LLE(b); searches, not bounds). The tools of section 5 (sign normal form, the
   relations (5.3), Lemma 14, the coordinates θ, φ, λ; the branch and bound over rotations with a local step near the
   parallel positions of Lemmas 21, 25 and 27) should apply to such statements. (An earlier version listed "for a cube
   containing a path of 3 vertices the three perpendicular segments have total length < 2" as open. It follows at once
   from Lemma 6: the two end vertices of the path form a diagonal pair, so their two segments have total length ≤ s,
   and the third segment has length ≤ 1.) FDD is now excluded (Theorem 28). How it went may be a guide: statements
   about one direction of edges were not enough, and the skeleton gap of the FDD family of 6.5 tends to 0 like
   (1−s)^{1/4}; what worked was to use the edges of the face x = 1 through a single point, the midpoint of BC, which
   forces one of the two cubes into the situation of the rigid one-cube statement Lemma 27, sharp like Theorem 11.
   The two-cube structure entered only through the crossing lemmas (23, 25) and the bookkeeping (5.10). For the other
   patterns the same kind of point is available: by Lemma 27 (after a symmetry), a path cube 000, 001, 010 that also
   contains the midpoint of the edge from 001 to 011 meets the x-edges at 000 and 001 in total length less than 1.
2. A classification of the limits of coverings (three closed unit cubes covering Q). We expect that at least two of
   the three cubes must be translates of Q; the case of exactly one translate is now excluded (Proposition 59), the
   case without a translate is open. Lemma 9 alone does not give this: Example 33 is a
   configuration with one translate of Q and two cubes turned by 60° that satisfies Lemma 9 in all three directions;
   it is excluded only by the first-order information of Lemma 32 (the displacement of the cube near Q is an
   infinitesimal rigid motion). With exactly one translate of Q, Propositions 37 and 39 exclude the case in which the
   cube near Q covers one face of each pair (the structure of all stored skeleton covers, 6.6) and more generally every
   case in which, for each direction, the set it leaves to the other two cubes contains two diagonally opposite edges
   of that direction; Lemma 43 (Lemma 9 alone) with Lemma 35 and Propositions 45, 47 and Corollary 49 (first- and
   second-order data) leave for the two turned cubes only two vertex structures: they contain two opposite faces of Q,
   or one face and a path of three vertices of the opposite face. The first is excluded by Proposition 53, with the
   corner law (Lemma 51), a sharp bound on the reaches of a turned cube containing a face. In the second the cube with
   the path must meet the x-edge e₁₁ through the free vertex (Lemma 54, the corner law for path cubes, and
   Proposition 55), and then the analogous laws with the top q of that segment in place of a reach (Lemma 56, a branch
   and bound over all rotations with a local step near the frame of Q) exclude it (Proposition 57). So a limit with
   exactly one translate of Q, equal to Q, does not exist (Corollary 58), and the other single translates are
   excluded with the same tools (Proposition 59). So every limit of coverings has no translate of Q or at least two.
   But no cube of a covering is parallel to Q (Lemma 60, from Corollary 30), so a covering of side s₀ gives a limit
   without a translate of Q (Corollary 61): excluding the limits without a translate is the whole conjecture, and the
   limits with translates matter only for describing coverings with s close to 1.
   The stored near-covers (6.6) have exactly one cube close to Q, which covers a tripod T(v) up to thin strips, while
   the other two are turned by large angles and leave a hole of several per cent on a face of T(−v). By Proposition 59
   this structure cannot persist as s → 1 (without an explicit bound on s). For limits without a translate of Q only
   Corollary 42 and Proposition 65 (three cubes all of whose axes are 32° away from the coordinate axes do not cover
   Q) are known; an estimate that loses a fixed amount away from the frames of Q (for example a branch and bound at
   s = 1, as for Lemmas 25 and 27) might suffice there. Such an estimate has to use Lemma 9, since three
   unit cubes without a translate of Q can cover Q (Example 41, all with the axis e₃), and near the frames of Q its
   margin tends to 0 (a cube close to Q covers almost all of Q), so it needs the δ of item 3 or a local argument
   there. 6.8 splits this case, numerically, into cubes thick in every direction, where the covering at s = 1 seems
   to fail by a fixed amount, and cubes with an axis close to a coordinate axis, where double coverage up to thin
   strips has to be used. With two or three cubes close to Q the gaps are of order √(1−s) (item 3).
3. For the limits in which two or three cubes are translates of Q, a second-order analysis at the scale √(1−s).
   By Corollary 61 the conjecture does not need these limits; excluding them would give, by compactness, a δ > 0
   such that every cube of every covering is turned against Q by at least δ (remark after Corollary 61), which could
   make the case without a translate accessible to a branch and bound if δ were made explicit. When all three cubes
   tend to Q, Corollary 63 is the first-order step: for each direction one cube is in the strip position or
   translates along it, and everything else is decided at the next order. With exactly two translates of Q,
   Proposition 64 gives the analogue: one of the two cubes near them has λ = 0 and is tied in some direction, and if
   only one direction is tied, the third limit cube contains the face perpendicular to it. The mechanism:
   a cube tilted by an angle τ against Q can contain unit chords only over a strip of width about τ/2 − (1−s)/τ,
   while it loses slivers of width about τ elsewhere. Theorem 11 is an estimate of this kind: its margin (5.6) is of
   first order in the tilt, and Theorem 19 turns it into a margin (2/5)√(1−s). Lemma 21 is an estimate of the same kind
   at the scale (1−s)^{1/4}. The heuristic at the end of 6.6 describes the first-order picture for three cubes close
   to Q: at every height, for each of the three directions, one cube must contain a full-width strip of a face.
4. All five remaining patterns have skeleton covers (Proposition 5). So the remaining cases need estimates that are
   sharp in the limit s → 1, like Theorem 11 and Lemma 27; a bound that loses a fixed amount will not do. FDD had a
   gap that tends to 0 as well (like (1−s)^{1/4}) and is nevertheless excluded by such rigid estimates (Theorem 28).
   For FEE, LLE(a) and FLV the edges are not enough even with the order of item 1 (Proposition 5(a), (b), (f)), and
   for LLD and LLE(b) unless that order is used; the faces have to be used.

Of these, only part of item 1 is done: F1 (Theorem 11, which excludes FF), its quantitative form (Theorem 19), the
opposite-face bound (Theorem 16), the path-cube bound (Lemma 21), and for FDD the crossing lemma (Lemma 23), the
reach bounds past a face diagonal (Lemmas 24 and 25) and the half-edge lemma (Lemma 27), which exclude FDD
(Theorem 28); for items 2 and 3 there are only first steps (Lemmas 29, 32, 34, 35, 43, 44, 46, 48, 50, 51, 54, 56, 60,
62, Corollaries 30, 31, 36, 38, 40, 42, 49, 52, 58, 61, 63, Examples 33, 41, Propositions 37, 39, 45, 47, 53, 55, 57,
59, 64 and 65; together they exclude the limits with exactly one translate of Q, show that only the limits without a
translate of Q matter for the conjecture, and exclude among those the coverings in which every cube has all its axes
at least 32° away from the coordinate axes).
So two of the seven patterns of Lemma 2, FF and FDD, are excluded; FLV, FEE, LLE(a), LLD and LLE(b)
remain, and all of them can cover the twelve edges. The truth of the conjecture for d = 3 is therefore still open as far as this repository is concerned; the
evidence collected here points towards it being true.

### 7.1 The new aim: all dimensions

With d = 3 claimed in [3] by a large computer search, the question that remains is an analytic argument that works
in every dimension: d cubes of side < 1 cannot cover [0,1]^d. Ingredients that make sense in every dimension: a cube
of side < 1 contains no two opposite vertices of [0,1]^d (its diameter s√d is less than √d), the Sperner-type common
point of [3] (a Sperner/KKM argument on the boundary), the limit framework of section 4 (Proposition 59,
Corollary 61) and weighted boundary points as in Proposition 65. Work on this is in progress and nothing in this subsection is proved.

## 8. Reproducing

    pip install -r requirements.txt
    sh verify.sh                      # about fifteen minutes on four cores; compare with verify.log

Longer searches (minutes to an hour, results depend on the seed):

    python3 pat_skel.py 2 0.9995 40 1         # pattern, side, runs, seed
    python3 deep.py 4 0.9999 90 22
    python3 camp.py 0.9995 11 3300 1.0 a      # side, seed, seconds, weight of the skeleton term, tag
    python3 f1opt.py 400 0                    # starts per side, seed (section 6.1)
    python3 diagcov.py 0.9999 60 1            # side, runs, seed (section 6.5)
    python3 pat_strict.py 1 0.9995 30 11      # pattern, side, runs, seed (section 6.2)
    python3 fddpair.py 0.9999 2 2             # side, runs per start type, seed (section 6.5; writes out/fddpair_0.9999.npy)
    python3 fddfam.py build 0.9999 exact      # side (section 6.5; uses out/fddpair_0.9999.npy, writes configs/fdd_family_s0.9999.json)
    python3 lrect.py 0.9999 0.999999          # sides (section 6.5: smallest w for a cube containing R_w and B)
    python3 transverse.py 0.9999 0 0.01 0.1   # side, values of h (section 6.5: covering from a corner of the rectangle)
    python3 twopath.py 0.9999                 # side (section 6.5: two path cubes)
    python3 diagreach.py 0.999 0.9999         # sides (sections 5.9, 6.5: reach of a cube containing B and D)
    python3 bracket.py 0.9999 0 0.5 1         # side, values of g (section 7: reaches without the connection)
    python3 remlp.py 0.9999 28 5 all          # side, runs, seed, extra conditions (section 6.5: the remaining case of FDD, about 7 minutes)
    python3 twoedge.py exact 3/16             # Lemma 25: the same branch and bound in exact rational arithmetic (about 15 minutes)
    python3 halfedge.py exact                 # Lemma 27: the same branch and bound in exact rational arithmetic (about 40 minutes)
    python3 flvcover.py out/flv.json          # Proposition 5(c): how the FLV skeleton cover was built (a few minutes)
    python3 skelsearch.py search 5 0.9995 10 1 out/a.json   # Proposition 5(d), then: skelsearch.py polish 5 out/a.json out/b.json
    python3 lleblp.py 0.9995 40 11 4000 10    # 6.2: LLE(b) with a fixed covering structure (about an hour; the further
                                              # steps that lead to Proposition 5(e) are in its docstring)
    python3 skelsearch.py search 6 0.9995 150 2 out/lleb.json   # 6.2: LLE(b) with this search: best 0.218, no cover (about 15 minutes)
    python3 adjheight.py 0.9995,0.9999        # 6.5: two adjacent heights of a face cube (a few minutes)
    python3 traces.py configs/fee_skeleton_cover_s0.9995.json   # 6.3: traces on opposite faces and the bound of Lemma 29 (run by verify.sh)
    python3 frames.py configs/*_skeleton_cover_s0.999*.json      # 6.6: angles to the frame of Q, vertices, large traces, holes (run by verify.sh)
    python3 corners.py                        # Example 33, Lemma 35, Corollary 36, Proposition 45: the corner cubes P_v in exact arithmetic (run by verify.sh)
    python3 prisms.py                         # Example 41, Corollary 42: three turned unit cubes covering Q, exact (run by verify.sh)
    python3 facereach.py table 0.05           # 6.7: reaches of a turned cube that contains a face (a few minutes)
    python3 facereach.py tradeoff 0.02        # 6.7: reach along e01 when the reaches along e00, e10 are R (about 10 minutes)
    python3 cornerlaw.py                      # Lemma 51, Corollary 52, Proposition 53; product laws of 6.7 (run by verify.sh)
    python3 pathlaw.py                        # Lemma 54: branch and bound and the local steps (about 40 seconds; run by verify.sh)
    python3 thick.py 0.9848 8                 # 6.8: three unit cubes thick in every direction by 10 degrees (search, several minutes)
    python3 thickcover.py --beta 32           # Proposition 65: branch and bound with the weights of configs/thick_weights_b32.json (about 2.4 hours on four cores)
    python3 thickcover.py --beta 35           # the same for 35 degrees (about 36 minutes)
    python3 thickcover.py                     # the same for 40 degrees (about 13 minutes; run by verify.sh)
    python3 thickweights.py 32 200 --augment  # how the weights were found: column generation (about 30 minutes; not part of the proof)
    python3 qlaw.py                           # Lemma 56: branch and bound for D2, C11, C10, the constants of Step Q, random checks (about six minutes on four cores; run by verify.sh)
    python3 qlaw.py --all                     # the same, with the branch and bound for C01 as well
    python3 facereach.py gaps                 # 6.7: case (1) of Proposition 47 at the level of the x-edges (a few minutes)
    python3 facereach.py paths 0.05           # 6.7: path cubes for case (2) of Proposition 47 (about 10 minutes)
    python3 facereach.py example              # 6.7: no path cube has the reaches of the edge-level example (a few minutes)
    python3 facereach.py meets 0.02           # 6.7: the laws with q for path cubes that meet e11 (about two minutes)
    python3 lit/long_templates.py             # 0.1: numerical search over the 193 templates of [3] (hours; groups can be given as arguments)
    python3 lit/long_prism.py                 # 0.1: the 13 prism templates and Theorem 5 of [3] (numerical)
    python3 lit/long_lemmas.py                # 0.1: hand lemmas of [3] on their equality boundaries (numerical)
    python3 show.py configs/fee_skeleton_cover_s0.9995.json
    python3 draw.py configs/fee_skeleton_cover_s0.9995.json out.png

## References

[1] W. Kuperberg, question on the number C(d) of unit cubes needed to cover a cube of edge 1+ε, as quoted in [2].
[2] Gy. Dósa, Zs. Lángi, Zs. Tuza, *Covering a square by congruent squares*, arXiv:2601.16535 (2026).
[3] W. Long, *Four Smaller Cubes Are Necessary and Sufficient to Cover a Unit Cube*, arXiv:2612.26604v1 (2026).
