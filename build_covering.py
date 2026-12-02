"""Find rational multipliers for the covering proof. The replay needs only Python."""
from fractions import Fraction
import json

import numpy as np

from verify_covering import (
    DIMENSION, MAX_NORM_SQUARED, ROOT, read_blocks, tighten, upper_bound, verify,
)


def propose_multipliers(lower, upper, blocks, scale):
    """Solve the secant linear program and round its dual to small rational numbers."""
    varying = [i for i in range(DIMENSION) if lower[i] < upper[i]]
    active = [j for j, block in enumerate(blocks) if sum(upper[i] for i in block) > 2*scale]
    count = len(varying)
    rows = [[int(i in blocks[j]) for i in varying] for j in active]
    rows += np.eye(count).tolist()
    rhs = [2*scale-sum(lower[i] for i in blocks[j]) for j in active]
    rhs += [upper[i]-lower[i] for i in varying]
    # Tableau columns are coordinate increments, slacks, and the right-hand side.
    tableau = np.column_stack((rows, np.eye(len(rhs)), rhs))
    costs = np.zeros(count+len(rhs)+1)
    costs[:count] = [lower[i]+upper[i] for i in varying]
    basis = np.arange(count, count+len(rhs))
    for _ in range(200):
        entering = np.flatnonzero(costs[:-1] > 1e-8)
        if not len(entering):
            break
        column = entering[0]
        possible = np.flatnonzero(tableau[:, column] > 1e-8)
        if not len(possible):
            raise ValueError("unbounded search LP in a bounded box")
        ratios = tableau[possible, -1] / tableau[possible, column]
        tied = possible[ratios <= min(ratios) + 1e-8]
        row = tied[np.argmin(basis[tied])]
        pivot_row = tableau[row] / tableau[row, column]
        costs -= costs[column] * pivot_row
        tableau -= tableau[:, column:column+1] * pivot_row
        tableau[row] = pivot_row
        basis[row] = column
    dual = -costs[count:count+len(active)]
    return {str(j): str(Fraction(float(w)).limit_denominator(10000))
            for j, w in zip(active, dual) if w > 1e-7}


def build(lower, upper, blocks, scale):
    upper = tighten(lower, upper, blocks, scale)
    if upper is None:
        return None
    target = MAX_NORM_SQUARED * scale**2
    if sum(x*x for x in upper) <= target:
        return {}
    weights = propose_multipliers(lower, upper, blocks, scale)
    if upper_bound(lower, upper, blocks, scale, weights) <= target:
        return weights
    axis = max(range(DIMENSION), key=lambda i: upper[i]-lower[i])
    if upper[axis]-lower[axis] <= 1:
        raise ValueError("increase the integer scale to subdivide this box")
    middle = (lower[axis]+upper[axis]) // 2
    left_upper = upper.copy()
    left_upper[axis] = middle
    right_lower = lower.copy()
    right_lower[axis] = middle
    return [axis, build(lower, left_upper, blocks, scale),
            build(right_lower, upper, blocks, scale)]


if __name__ == "__main__":
    submission = ROOT / "submission" / "kissing.json"
    blocks = read_blocks(submission)
    scale = 4
    proof = {"scale": scale, "tree": build([0]*DIMENSION, [scale]*DIMENSION, blocks, scale)}
    destination = ROOT / "covering_certificate.json"
    destination.write_text(json.dumps(proof, separators=(",", ":")) + "\n")
    print(f"Wrote proof and verified {verify(submission, destination)} terminal boxes.")
