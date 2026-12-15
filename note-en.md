# Three cubes of side < 1 and the unit cube

Partial results on W. Kuperberg's covering conjecture in dimension 3.
Written 2026-12-16. **This is not a proof of the conjecture.** Sections 1–4 contain statements with complete proofs
(two of them rest on exact rational computations that anyone can rerun). Section 5 is numerical evidence only and is
labelled as such. Nothing here has been reviewed by a mathematician. The computations and the text were produced
with an AI Assistant.

## 0. The problem

Let C(d) be the smallest number of unit cubes in d-dimensional space that can cover a cube of edge 1+ε (ε > 0 small);
the cubes may be rotated. W. Kuperberg asked for C(d) and conjectured C(d) = d+1; C(1) = 2 and C(2) = 3 are known
(see [2], where the question is quoted from [1]). This repository is only about the lower bound for d = 3; that four
cubes suffice is not addressed here beyond a floating-point example (5.4):

> **Conjecture (d = 3).** Three unit cubes cannot cover a cube of edge 1+ε, for any ε > 0.

After scaling this reads: *three cubes of side s < 1 cannot cover the unit cube Q = [0,1]³.*
A cube of side s contains a concentric cube of any smaller side with the same axes, so a covering with side s gives a
covering with every side s' ∈ (s,1). Hence it is enough to exclude coverings for s close to 1.

We searched the literature for a proof of the case d = 3 and did not find one; that is not a guarantee that none exists.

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

*Proof.* The cubes are listed in `configs/fee_skeleton_cover_1999_2000_rational.json` and
`configs/lle_skeleton_cover_9999_10000_rational.json`: rational centres and, for each cube, a rational quaternion
(w,x,y,z). The rotation matrix of a non-zero quaternion, computed with the division by w²+x²+y²+z², has rational
entries and is exactly orthogonal. `rat_skel.py` computes with Python fractions, for every edge and every cube, the
exact parameter interval of the edge inside the cube, and checks that the intervals cover [0,1]
(consecutive intervals overlap by at least 3.2·10⁻⁴ in (a) and 3.6·10⁻⁴ in (b)). ∎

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
opposite boundary points {p, p + e_j} (j = 1,2,3). This is the mechanism behind the holes described in 5.3.

## 5. Numerical evidence (not proved)

All numbers in this section come from floating-point computations and from searches that can miss solutions.

### 5.1 The statement F1

> **F1.** If a cube of side s < 1 contains a face of Q, then the four segments in which it meets the four edges
> perpendicular to that face have total length < 1.

Numerically the supremum is 1 and is approached only when the cube becomes parallel to Q, with one long segment and
three short ones (`f1num.py` with its default 400000 samples: largest sums found 0.98 for s = 1, 0.84 for s = 0.999,
0.55 for s = 0.99). In the
notation of `f1check.py` the sum is bounded by Σ_k (s − W_k)/c_k + min((s − q₂)/c₂, (s − p₃)/c₃), and this
expression stayed below 1 on all sampled frames. We have no proof: near the parallel position the margin is only of
first order, so a proof needs an analytic estimate there.

**Conditional statement.** *If F1 holds, pattern FF is impossible.* Indeed, let K₁ contain the face z = 0 and K₂ the
face z = 1. By F1 they cover less than 1 + 1 of the total length 4 of the vertical edges, so K₃ would have to cover
more than 2, contradicting Corollary 7.

### 5.2 Which patterns allow a covering of the skeleton

Pattern-constrained minimisation of the exact uncovered skeleton length (`pat_skel.py`, `deep.py`; raw output in
`logs/`). The vertex condition of a pattern is enforced by a penalty, so the best point of a run may violate it
slightly. Smallest uncovered length found:

| pattern | s = 0.9995 | remark |
|---|---|---|
| 0 FF– | 0.063 | impossible if F1 holds (5.1) |
| 1 FLV | 0.063 | |
| 2 FEE | **0** | exact certificate, Proposition 5(a) |
| 3 FDD | 0.71 | |
| 4 LLE(a) | 0.0075 | **0** at s = 0.9999, exact certificate, Proposition 5(b); at s = 0.9995 the search also returned skeleton covers of type FEE |
| 5 LLD | 0.036 | |
| 6 LLE(b) | 0.063 | |

The value 0.063 = 2√(2(1−s)) belongs to a family that recurs in all searches: two flat cubes almost parallel to Q and
a third cube containing a face (`configs/near_degenerate_s0.9995.json`). Its gap tends to 0 with 1−s but is not 0.

### 5.3 The holes

Both skeleton covers leave one macroscopic hole in a face (uncovered area computed by polygon clipping, `exact.py`):

- FEE, s = 0.9995: 8.6 % of the face z = 1 (`figures/fee-hole.png`). Minimising the area from there gives 6.35 %,
  at the price of a gap of 7·10⁻⁶ in the skeleton (`configs/fee_area_polished_s0.9995.json`).
- LLE(a), s = 0.9999: 8.4 % of the face y = 1 (`figures/lle-hole.png`).

In both cases the hole is a triangle between an edge of the face, the straight boundary of the trace of a prism-like
cube, and a slanted side of the trace of another cube. In both cases one of the three cubes is almost parallel to Q,
and over most of the hole no other cube reaches either end of the chords perpendicular to the holed face, while the
almost parallel cube covers only one of the two ends — the situation that Lemma 9 forbids in a limit of coverings.
The hole does not close as s approaches 1: for the stored FEE configurations it is 8.6 % at s = 0.9995 and 8.2 % at
s = 0.9998 (`configs/fee_skeleton_cover_s0.9998.json`).

### 5.4 Search for a full covering

`camp.py` minimises (uncovered boundary area) + (uncovered skeleton length) from structured random starts:
84 runs at s = 0.9995 and 84 at s = 0.9999. No covering was found. The best values, 0.086 (area 0.012 + skeleton
0.074) and 0.036 (0.005 + 0.032), are about 3.6–4 times √(1−s) and belong to nearly degenerate families (two cubes
almost equal to Q).
As a check of the tools, the same objective with four cubes of side 0.95 reaches 0, and an interior grid confirms the
covering (`configs/four_cubes_cover_s0.95.json`).

### 5.5 Other observations

- All skeleton covers found are built from cubes of "two-dimensional type": a square containing a unit chord
  (for which the two reaches h, h' at the ends of the chord satisfy h + h' + hh' ≤ 1), times an interval, with the
  three intervals along three different coordinate axes.
- Linear certificates on the edges (weights w_e ≥ 0 with Σ_i max_K Σ_e w_e·|K ∩ e| < Σ_e w_e) are too weak: they only
  see the convex hull of what a single cube can do.

## 6. What is missing

1. A proof of F1, and of similar one-cube statements (for a cube containing a path of 3 vertices the three
   perpendicular segments seem to have total length < 2).
2. A classification of the limit configurations (three closed unit cubes covering Q) that satisfy Lemma 9 in all
   three directions. We expect that at least two of the three cubes must be translates of Q, but have not proved it.
3. For the limits in which two or three cubes are translates of Q, a second-order analysis at the scale √(1−s):
   a cube tilted by an angle τ against Q can contain unit chords only over a strip of width about τ/2 − (1−s)/τ,
   while it loses slivers of width about τ elsewhere. F1 and the conditional statement in 5.1 belong here.

None of 1–3 is done. The truth of the conjecture for d = 3 is therefore still open as far as this repository is
concerned; the evidence collected here points towards it being true.

## 7. Reproducing

    pip install -r requirements.txt
    sh verify.sh                      # about a minute; compare with verify.log

Longer searches (minutes to an hour, results depend on the seed):

    python3 pat_skel.py 2 0.9995 40 1         # pattern, side, runs, seed
    python3 deep.py 4 0.9999 90 22
    python3 camp.py 0.9995 11 3300 1.0 a      # side, seed, seconds, weight of the skeleton term, tag
    python3 show.py configs/fee_skeleton_cover_s0.9995.json
    python3 draw.py configs/fee_skeleton_cover_s0.9995.json out.png

## References

[1] W. Kuperberg, question on the number C(d) of unit cubes needed to cover a cube of edge 1+ε, as quoted in [2].
[2] Gy. Dósa, Zs. Lángi, Zs. Tuza, *Covering a square by congruent squares*, arXiv:2601.16535 (2026).
