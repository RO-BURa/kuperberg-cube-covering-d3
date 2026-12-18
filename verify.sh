#!/bin/sh
# verify.sh -- quick re-check of everything the README states with a number (about fifteen minutes on four cores).  Output is also kept in verify.log.
set -e
echo "== 1. vertex lemma and the seven patterns"
python3 patterns.py
echo
echo "== 2. exact rational verification of the six skeleton covers (patterns FEE, LLE(a), FLV, LLD, LLE(b), strict FLV) and of the vertices in each cube"
python3 rat_skel.py configs/fee_skeleton_cover_1999_2000_rational.json | tail -2
python3 rat_skel.py configs/lle_skeleton_cover_9999_10000_rational.json | tail -2
python3 rat_skel.py configs/flv_skeleton_cover_1999_2000_rational.json | tail -2
python3 rat_skel.py configs/lld_skeleton_cover_1999_2000_rational.json | tail -2
python3 rat_skel.py configs/lleb_skeleton_cover_9999_10000_rational.json | tail -2
python3 rat_skel.py configs/flv_strict_skeleton_cover_99991_100000_rational.json | tail -2
echo
echo "== 3. Diagonal Lemma: every step of the proof on random frames"
python3 dlcheck.py
echo
echo "== 4. F1 (Theorem 11): exact checks used in the proof"
python3 f1proof.py
echo
echo "== 5. Theorem 16 (a cube containing a face stays within distance s of it): exact checks"
python3 f2proof.py
echo
echo "== 5b. Theorem 19 (F1 with a margin of order sqrt(1-s)): exact checks of Lemma 20"
python3 f1margin.py
echo
echo "== 5c. Lemma 21 (path cubes, margin of order (1-s)^(1/4)): exact branch and bound and constants"
python3 pathcube.py
echo
echo "== 5d. Lemma 24 (reach past a face diagonal): symbolic steps and a floating-point sanity check"
python3 lemma24check.py
echo
echo "== 5e. Lemma 25 (two reaches past a face diagonal): branch and bound over all rotations and the local constants"
python3 twoedge.py
echo
echo "== 5f. Lemma 27 (half an edge of the face; with it, pattern FDD is impossible): branch and bound and the local constants"
python3 halfedge.py
echo
echo "== 5g. Example 33, Lemma 35, Corollary 36: the corner cubes P_v (reflections of Q in the plane through the neighbours of a vertex), exact"
python3 corners.py
echo
echo "== 5h. Example 41, Corollary 42: three unit cubes turned about e3 cover Q (s = 1), exact"
python3 prisms.py
echo
echo "== 5i. Lemma 51, Corollary 52, Proposition 53: the corner law, every step on random frames; the plane-sum law"
python3 cornerlaw.py
echo
echo "== 5j. Lemma 54: the corner law for a path cube (branch and bound over all rotations, the local steps at P000 and near Q)"
python3 pathlaw.py
echo
echo "== 5k. Lemma 56: the laws with q for a path cube that meets e11 (branch and bound over all rotations, the local step near Q)"
python3 qlaw.py
echo
echo "== 5l. Proposition 65: three unit cubes whose axes are all >= 40 degrees from the coordinate axes do not cover Q (weights on 488 points of the boundary, branch and bound over all rotations and positions)"
python3 thickcover.py
echo
echo "== 6. F1: numerics (how close the sum comes to 1)"
python3 f1num.py 60000
python3 f1check.py 120000
echo
echo "== 6b. traces of the six skeleton covers on opposite faces, with the bound of Lemma 29 (grid estimate)"
for f in configs/fee_skeleton_cover_s0.9995.json configs/lle_skeleton_cover_s0.9999.json configs/flv_skeleton_cover_s0.9995.json configs/lld_skeleton_cover_s0.9995.json configs/lleb_skeleton_cover_s0.9999.json configs/flv_strict_skeleton_cover_s0.9999.json; do echo "$f"; python3 traces.py $f; done
echo
echo "== 6c. structure of the six skeleton covers and of the two best near-covers: angle to the frame of Q, vertices, large traces, holes (section 6.6)"
python3 frames.py configs/fee_skeleton_cover_s0.9995.json configs/lle_skeleton_cover_s0.9999.json configs/flv_skeleton_cover_s0.9995.json configs/lld_skeleton_cover_s0.9995.json configs/lleb_skeleton_cover_s0.9999.json configs/flv_strict_skeleton_cover_s0.9999.json configs/campaign_best_s0.9995.json configs/campaign_best_s0.9999.json
echo
echo "== 7. stored configurations (floating point)"
python3 fddfam.py check configs/fdd_family_s0.999.json configs/fdd_family_s0.9999.json configs/fdd_family_s0.99999.json configs/fdd_family_s0.999999.json
python3 report.py configs/fee_skeleton_cover_s0.9995.json configs/fee_skeleton_cover_s0.9998.json configs/flv_skeleton_cover_s0.9995.json configs/lld_skeleton_cover_s0.9995.json configs/lleb_skeleton_cover_s0.9999.json configs/flv_strict_skeleton_cover_s0.9999.json configs/fee_area_polished_s0.9995.json configs/lle_skeleton_cover_s0.9999.json configs/near_degenerate_s0.9995.json configs/campaign_best_s0.9995.json configs/campaign_best_s0.9999.json configs/four_cubes_cover_s0.95.json
echo
echo "== 8. prior work [3] (W. Long, arXiv:2612.26604): exact recomputations of its pattern counts, the coefficients of its midpoint lemma, and its explicit covers"
python3 lit/long_patterns.py
python3 lit/long_midpoint.py
python3 lit/long_cover.py
