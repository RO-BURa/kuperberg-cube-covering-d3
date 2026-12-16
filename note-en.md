# Three cubes of side < 1 and the unit cube

Partial results on W. Kuperberg's covering conjecture in dimension 3.
Written 2026-12-16, extended the same day by section 5. **This is not a proof of the conjecture.** Sections 1–5 contain
statements with complete proofs (Proposition 5 rests on exact rational computations, Theorems 11, 16 and 19 and
Lemma 21 on exact symbolic and rational checks; anyone can rerun them; Lemmas 23 and 24 are proved by hand). Section 6 is numerical evidence only and is labelled as such. Nothing here has
been reviewed by a mathematician. The computations and the text were produced with an AI Assistant.

## 0. The problem

Let C(d) be the smallest number of unit cubes in d-dimensional space that can cover a cube of edge 1+ε (ε > 0 small);
the cubes may be rotated. W. Kuperberg asked for C(d) and conjectured C(d) = d+1; C(1) = 2 and C(2) = 3 are known
(see [2], where the question is quoted from [1]). This repository is only about the lower bound for d = 3; that four
cubes suffice is not addressed here beyond a floating-point example (6.4):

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
opposite boundary points {p, p + e_j} (j = 1,2,3). This is the mechanism behind the holes described in 6.3.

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
2·10⁻⁴ above the largest single reach. If "r + r' ≤ 1 for s < 1" were proved, Lemma 23 would reduce FDD to the case
in which K₃ continues exactly one of the segments on e_A, e_C and K₂ exactly one of those on e_B, e_D: if K₃ continued
both, ℓ_A + ℓ_C would be at most its reaches r + r' ≤ 1, and Σℓ_v ≤ 3 would contradict (5.8).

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
| 1 FLV | 0.063 | |
| 2 FEE | **0** | exact certificate, Proposition 5(a) |
| 3 FDD | 0.71 | |
| 4 LLE(a) | 0.0075 | **0** at s = 0.9999, exact certificate, Proposition 5(b); at s = 0.9995 the search also returned skeleton covers of type FEE |
| 5 LLD | 0.036 | |
| 6 LLE(b) | 0.063 | |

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
| 1 FLV | 0.063 | 0.225; **0.104** from a targeted start (`configs/flv_strict_s0.9995.json`) |
| 2 FEE | 0 | 0.022 (0 exists, Proposition 5(a)) |
| 3 FDD | 0.71 | 1.036 (far from the smallest gap: see 6.5) |
| 5 LLD | 0.036 | 0.030 |
| 6 LLE(b) | 0.063 | 0.292 (one cube contains the face z = 1, so this is also an FEE configuration) |

The FF value 0.214 agrees with the lower bound above, so for FF the argument of Corollary 12 is sharp on the edges.
For FLV the 30-run search missed the configuration with 0.104 (a moderate face-cube, the path-cube lying along the
face y = 0, and an almost parallel cube containing 110 and 111), so none of these values should be read as a lower
bound. The FDD value is far off: 6.5 gives FDD configurations with uncovered skeleton length 0.744, 0.380, 0.202, 0.111
at s = 1 − 10⁻³, 1 − 10⁻⁴, 1 − 10⁻⁵, 1 − 10⁻⁶, about 3.5(1−s)^{1/4}. Apart from FF, no pattern is known to keep a gap
as s → 1: FEE and LLE(a) have skeleton covers, the values found for FLV and LLD at s = 0.9995 are 4.7 and 1.3 times
√(1−s), FDD has the family just mentioned, and for LLE(b) the strict search returned an FEE configuration, so no value
specific to LLE(b) is known. For FF, Theorem 19 proves a gap of at least (4/5)√(1−s); the value found, 0.214, is about
9.6√(1−s).

### 6.3 The holes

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

### 6.4 Search for a full covering

`camp.py` minimises (uncovered boundary area) + (uncovered skeleton length) from structured random starts:
84 runs at s = 0.9995 and 84 at s = 0.9999. No covering was found. The best values, 0.086 (area 0.012 + skeleton
0.074) and 0.036 (0.005 + 0.032), are about 3.6–4 times √(1−s) and belong to nearly degenerate families (two cubes
almost equal to Q).
As a check of the tools, the same objective with four cubes of side 0.95 reaches 0, and an interior grid confirms the
covering (`configs/four_cubes_cover_s0.95.json`).

### 6.5 Other observations

- All skeleton covers found are built from cubes of "two-dimensional type": a square containing a unit chord
  (for which the two reaches h, h' at the ends of the chord satisfy h + h' + hh' ≤ 1), times an interval, with the
  three intervals along three different coordinate axes.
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
  (y = 0 or z = 0) and covers almost 2.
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
  plus a path cube.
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
  r = 0.05, 0.1, 0.2 and 0.3 (for r = 0.3 no cube of side below 1 was found). If "r + r' ≤ 1 for s < 1" were proved, Lemma 23 would leave only the case in which
  each cube continues exactly one segment of the other, with Σℓ = ρ_C + ℓ_D + ℓ_A + ρ_B after a symmetry.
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

## 7. What is missing

1. Other one-cube statements of the kind of Theorem 11, strong enough to exclude FLV, LLD or LLE(b). The tools of
   section 5 (sign normal form, the relations (5.3), Lemma 14, the coordinates θ, φ, λ) should apply to such
   statements. (An earlier version listed "for a cube containing a path of 3 vertices the three perpendicular
   segments have total length < 2" as open. It follows at once from Lemma 6: the two end vertices of the path form a
   diagonal pair, so their two segments have total length ≤ s, and the third segment has length ≤ 1. It is too weak to
   exclude FLV.) For FDD, statements about one direction of edges are not enough. A two-cube statement about the
   x-edges and the edges of the face x = 1 would be enough (6.5). Numerically it holds, but only with a margin of
   about 3.3(1−s)^{1/4}, and its extremal pairs are degenerate: a cube that almost contains the face x = 1 and a path
   cube that almost contains a side face. The one-cube statement behind the family is now Lemma 21 (a path cube that
   covers two x-edges almost entirely pays (6/5)(1−s)^{1/4}); what is missing is the two-cube part, i.e. that the pair
   cannot do better than one near-face cube plus one such path cube. Lemma 23 shows that each cube of the pair must
   continue a segment of the other. A proof of the two-edge form of Lemma 24 ("r + r' ≤ 1 for s < 1", 5.9) would leave
   one case: up to symmetry Σℓ_v = ρ_C + ℓ_D + ℓ_A + ρ_B, where K₂ continues the segment of K₃ on e_D and K₃ that of K₂
   on e_A. In that case the connection matters: K₂ must cover e_D from its far end up to the point where the segment
   of K₃ begins, and vice versa. Without the connection, ρ_C + (reach of K₂ on e_D) reaches 1.83 at s = 0.9999, and
   still 1.83 if K₂ must also cover 0.9 of the face edge from C to B, and 1.71 if it contains B (`bracket.py`,
   `logs/bracket.log`); so the one-cube bounds have to carry the connection. The numerically extremal pairs of this case are again a cube containing the face x = 1 plus a path
   cube, so the missing estimates are a robust form of F1 for cubes that miss a thin part of the face and the cost of
   covering an edge of the face x = 1 from a corner of the rectangle of a path cube (6.5). The numbers of 6.5 suggest
   the following split. If one of K₂, K₃ covers at least 1/5 of every edge of the face x = 1 from its own two vertices,
   it seems to cover less than 1 of the x-edges ("robust F1"); a proof of "at most 1 + (2/5)√(1−s)" for such cubes
   would finish this case with Corollary 7 for the other cube. Otherwise each cube leaves more than 4/5 of some face
   edge to the other, each contains most of a path of three face vertices, and estimates of the kind of Lemma 21,
   with the overlap of the two cubes on the x-edges taken into account, are needed.
2. A classification of the limit configurations (three closed unit cubes covering Q) that satisfy Lemma 9 in all
   three directions. We expect that at least two of the three cubes must be translates of Q, but have not proved it.
3. For the limits in which two or three cubes are translates of Q, a second-order analysis at the scale √(1−s):
   a cube tilted by an angle τ against Q can contain unit chords only over a strip of width about τ/2 − (1−s)/τ,
   while it loses slivers of width about τ elsewhere. Theorem 11 is an estimate of this kind: its margin (5.6) is of
   first order in the tilt, and Theorem 19 turns it into a margin (2/5)√(1−s). Lemma 21 is an estimate of the same kind
   at the scale (1−s)^{1/4}.
4. In the remaining patterns the smallest gaps found are 0 (FEE, LLE(a)), tend to 0 (FDD, 6.5), or are small
   multiples of √(1−s) at s = 0.9995 (FLV, LLD); for LLE(b) no reliable value is known (6.2). So the remaining cases
   need estimates that are sharp in the limit s → 1, like Theorem 11; a bound that loses a fixed amount will not do.
   The rates differ: √(1−s) for the near-degenerate family of 6.2, (1−s)^{1/4} for the FDD family of 6.5.

Of these, only part of item 1 is done: F1 (Theorem 11, which excludes FF), its quantitative form (Theorem 19), the
opposite-face bound (Theorem 16), the path-cube bound (Lemma 21), and for FDD the crossing lemma (Lemma 23) and the
reach bound past a face diagonal (Lemma 24). The
truth of the conjecture for d = 3 is therefore still open as far as this repository is concerned; the evidence
collected here points towards it being true.

## 8. Reproducing

    pip install -r requirements.txt
    sh verify.sh                      # about a minute; compare with verify.log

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
    python3 show.py configs/fee_skeleton_cover_s0.9995.json
    python3 draw.py configs/fee_skeleton_cover_s0.9995.json out.png

## References

[1] W. Kuperberg, question on the number C(d) of unit cubes needed to cover a cube of edge 1+ε, as quoted in [2].
[2] Gy. Dósa, Zs. Lángi, Zs. Tuza, *Covering a square by congruent squares*, arXiv:2601.16535 (2026).
