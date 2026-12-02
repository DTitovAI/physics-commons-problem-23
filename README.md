# A 582-point kissing configuration in dimension 11 with certified covering radius

For the 582 centres in the eleven-dimensional entry of `submission/kissing.json`, the largest angle any unit direction can make with its nearest centre is exactly **arccos(1/√3) = 54.735610317… degrees**. A further contacting sphere would need an angle of at least 60 degrees to every existing centre. This proves that the listed configuration is saturated with all its centres fixed. The benchmark's frozen eleven-dimensional count is 604. [Physics Commons Problem 23](https://openrsi.foundation/openrsi-physics/#task-kissing-numbers)

## Verify the result

Run from the directory containing this README, using stock Python 3.9 or later.

```sh
python3 -I verify_covering.py
```

The program reads the 582 integer vectors directly from the submission. It checks their axes, signs and four-coordinate supports, verifies the bound on 491 boxes covering all feasible real points, and checks a direction attaining equality. It uses integer and rational arithmetic throughout. A second script, `build_covering.py`, can regenerate the certificate with NumPy. Floating-point linear programming is used only to propose multipliers for that optional step.

The original OpenPhysics-Bench checker separately accepted the six submitted kissing configurations. It matched the frozen counts in dimensions 5, 6, 7 and 9. It verified 500 centres in dimension 10 and 582 in dimension 11. The local output is in `check_output.txt` and the independent covering calculation is in `covering_check_output.txt`. Instructions to reproduce the coordinates are in `log.md`. Authorized users can obtain the benchmark checker from its dataset and run `python3 -I /path/to/check.py submission`. [Benchmark checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/kissing-numbers/tests/check.py)

## Why the angle is exact

Write the supplied integer centres as vectors v of length 2, so their unit directions are v/2. There are 22 axis vectors ±2eᵢ and all 16 sign choices on each of 35 four-coordinate supports B. Different supports intersect in at most two positions. These facts can be recovered from the submitted coordinates.

Take the region defined by v·x ≤ 2 for every centre. Along a unit ray e its maximum radial distance is the reciprocal of maxᵥ (v/2)·e. Maximizing that radial distance over all directions therefore gives the reciprocal of the cosine of the spherical covering radius.

The set of centres is invariant under every coordinate sign flip. It suffices to consider xᵢ ≥ 0. The axis inequalities become xᵢ ≤ 1, and the inequalities for a block of 16 signs become ∑ᵢ∈B xᵢ ≤ 2. The vector (1,1,1,0,…,0) satisfies every inequality and has squared norm 3. The certificate proves the matching upper bound ∑xᵢ² ≤ 3. Together these give the claimed angle.

The certificate divides the box [0,4]¹¹ for y = 4x into closed boxes. In each box l ≤ y ≤ u the verifier first tightens each upper endpoint using the block inequalities ∑ᵢ∈B yᵢ ≤ 8 and the other coordinates' lower endpoints. A split includes both sides of the midpoint. There is no sampling between endpoints.

For a leaf, put tᵢ = yᵢ − lᵢ. Since 0 ≤ tᵢ ≤ uᵢ−lᵢ, the secant inequality gives yᵢ² ≤ lᵢ² + (uᵢ+lᵢ)tᵢ. Each leaf supplies nonnegative rational multipliers λ_B. Combining its block inequalities gives the following upper bound on ∑yᵢ².

```text
∑ lᵢ²
+ ∑_B λ_B (8 − ∑_{i∈B} lᵢ)
+ ∑_i (uᵢ−lᵢ) max(0, uᵢ+lᵢ − ∑_{B containing i} λ_B)
```

The verifier checks that this expression is at most 48 on every leaf. Dividing by 16 gives the upper bound 3. In `covering_certificate.json` a branch contains its axis and two child nodes. A leaf contains its nonzero multipliers indexed by the lexicographically sorted supports, starting at zero.

## The published bound for the integer shell

Within the set of all vectors in ℤ¹¹ of squared norm 4 with the ordinary Euclidean inner product, 582 is the largest possible count. Best proved the weight-four support bound in 1977. Theorem 1 and Table I of Takhanov and Yun give the signed bound, including independent choices of signs on each support. The Station report also states the eleven-dimensional result as Corollary 4.2. The counting argument below explains how the submitted centres attain that published bound. [Best (1977)](https://ir.cwi.nl/pub/7433) · [Takhanov and Yun, Theorem 1 and Table I](https://arxiv.org/html/2606.03299v1) · [Station, §4](https://dualverse.ai/station/math/kissing-number-dimension-11/)

Every such vector is an axis or has four entries ±1. Fix a sign in every coordinate. Among the non-axis vectors agreeing with those signs, two different supports can share at most two coordinates, since three common coordinates would give dot product at least 3. Each coordinate pair is therefore contained in at most ⌊9/2⌋ = 4 supports. Counting pairs through one coordinate bounds its number of supports by ⌊10×4/3⌋ = 13. Counting the four coordinates of a support then bounds the total in a sign orthant by ⌊11×13/4⌋ = 35.

Each signed, four-coordinate vector belongs to exactly 2⁷ of the 2¹¹ orthants. Averaging the orthant bound gives at most 16×35 = 560 such vectors in the whole configuration. The 22 axes bring the total to 582, attained by the supplied vectors.

## Scope and provenance

The covering result concerns these particular 582 directions. The integer-coordinate bound concerns the stated radius-2 shell. The general kissing-number problem allows other radii in an integer encoding, nonidentity Gram matrices and arbitrary real directions.

The eleven-dimensional blocks were generated by our local search. The contribution submitted for review is the exact spherical covering radius of these explicit centres, certified by a rational upper bound and an attaining direction. The task statement lists 582 as a historic count. [Official task and frozen records](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/kissing-numbers/environment/task/task.md)

After completing the calculation, we checked related work. Cohn, Jiao, Kumar and Torquato study rigidity under motions of existing centres (Proposition 5.2). An EinsteinArena discussion reports an empirical minimax value of 1/√3 for a different, 594-point configuration. In the sources and Physics Commons issues checked on 3 December 2026, we found no exact covering-radius proof for the submitted 582 centres. We make no priority claim. [Cohn et al. (2011)](https://arxiv.org/abs/1102.5060) · [EinsteinArena, discussion 200](https://einsteinarena.com/problems/kissing-number-d11/threads/200)
