#!/bin/sh
# verify.sh -- quick re-check of everything the README states with a number (about one minute).  Output is also kept in verify.log.
set -e
echo "== 1. vertex lemma and the seven patterns"
python3 patterns.py
echo
echo "== 2. exact rational verification of the two skeleton covers"
python3 rat_skel.py configs/fee_skeleton_cover_1999_2000_rational.json | tail -1
python3 rat_skel.py configs/lle_skeleton_cover_9999_10000_rational.json | tail -1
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
echo "== 6. F1: numerics (how close the sum comes to 1)"
python3 f1num.py 60000
python3 f1check.py 120000
echo
echo "== 7. stored configurations (floating point)"
python3 fddfam.py check configs/fdd_family_s0.999.json configs/fdd_family_s0.9999.json configs/fdd_family_s0.99999.json configs/fdd_family_s0.999999.json
python3 report.py configs/fee_skeleton_cover_s0.9995.json configs/fee_skeleton_cover_s0.9998.json configs/fee_area_polished_s0.9995.json configs/lle_skeleton_cover_s0.9999.json configs/near_degenerate_s0.9995.json configs/campaign_best_s0.9995.json configs/campaign_best_s0.9999.json configs/four_cubes_cover_s0.95.json
