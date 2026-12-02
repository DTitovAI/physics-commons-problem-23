"""Replay an exact covering-radius proof for the 582-point kissing configuration."""
import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path


DIMENSION = 11
MAX_NORM_SQUARED = 3
ROOT = Path(__file__).resolve().parent


def read_blocks(submission):
    """Recover the inequalities from the actual centres in the checker input."""
    with submission.open() as stream:
        instance = json.load(stream)[str(DIMENSION)]
    vectors = instance["vectors"]
    identity = [[int(i == j) for j in range(DIMENSION)] for i in range(DIMENSION)]
    if instance.get("gram", identity) != identity:
        raise ValueError("this proof uses the Euclidean metric")
    if len(vectors) != 582:
        raise ValueError("expected 582 centres")
    for vector in vectors:
        if len(vector) != DIMENSION or any(type(x) is not int for x in vector):
            raise ValueError("expected vectors in Z^11")
        if sum(x*x for x in vector) != 4:
            raise ValueError("a centre does not have squared norm 4")
    actual = set(map(tuple, vectors))
    supports = set()
    for vector in actual:
        support = tuple(i for i, x in enumerate(vector) if x != 0)
        if len(support) == 4:
            supports.add(support)
    blocks = sorted(supports)

    expected = set()
    for i, sign in product(range(DIMENSION), (-1, 1)):
        axis = [0] * DIMENSION
        axis[i] = 2 * sign
        expected.add(tuple(axis))
    triples = set()
    for block in blocks:
        for triple in combinations(block, 3):
            if triple in triples:
                raise ValueError("two blocks share a triple of coordinates")
            triples.add(triple)
        for signs in product((-1, 1), repeat=4):
            vector = [0] * DIMENSION
            for i, sign in zip(block, signs):
                vector[i] = sign
            expected.add(tuple(vector))
    if len(blocks) != 35 or actual != expected or len(actual) != len(vectors):
        raise ValueError("centres differ from the full sign orbits and coordinate axes")
    return blocks


def tighten(lower, upper, blocks, scale):
    """Intersect the box with necessary upper bounds from each block inequality."""
    upper = upper.copy()
    for block in blocks:
        remaining = 2 * scale - sum(lower[i] for i in block)
        if remaining < 0:
            return None
        for i in block:
            upper[i] = min(upper[i], lower[i] + remaining)
    return upper


def upper_bound(lower, upper, blocks, scale, weights):
    """Exact squared-norm upper bound for every real point in this box."""
    total = sum(x*x for x in lower)
    residual = [a+b for a, b in zip(lower, upper)]
    for block_id, multiplier in weights.items():
        j = int(block_id)
        price = Fraction(multiplier)
        if j < 0 or j >= len(blocks) or price < 0:
            raise ValueError("invalid dual multiplier")
        block = blocks[j]
        total += price * (2 * scale - sum(lower[i] for i in block))
        for i in block:
            residual[i] -= price
    return total + sum(max(0, w) * (b-a) for w, a, b in zip(residual, lower, upper))


def replay(tree, lower, upper, blocks, scale):
    upper = tighten(lower, upper, blocks, scale)
    if upper is None:
        if tree is not None:
            raise ValueError("expected an empty-box leaf")
        return 1
    if isinstance(tree, dict):
        bound = upper_bound(lower, upper, blocks, scale, tree)
        if bound > MAX_NORM_SQUARED * scale**2:
            raise ValueError(f"unproved leaf with upper bound {bound}/{scale**2}")
        return 1
    if not isinstance(tree, list) or len(tree) != 3:
        raise ValueError("expected a split with two children")
    axis, left, right = tree
    if type(axis) is not int or not 0 <= axis < DIMENSION:
        raise ValueError("invalid split axis")
    middle = (lower[axis] + upper[axis]) // 2
    if not lower[axis] < middle < upper[axis]:
        raise ValueError("split must be internal to the box")
    left_upper = upper.copy()
    left_upper[axis] = middle
    right_lower = lower.copy()
    right_lower[axis] = middle
    return (replay(left, lower, left_upper, blocks, scale)
            + replay(right, right_lower, upper, blocks, scale))


def verify(submission, certificate):
    blocks = read_blocks(submission)
    with certificate.open() as stream:
        proof = json.load(stream)
    scale = proof["scale"]
    if type(scale) is not int or scale <= 0:
        raise ValueError("box scale must be a positive integer")
    leaves = replay(proof["tree"], [0]*DIMENSION, [scale]*DIMENSION, blocks, scale)

    # The triple (0,1,2) gives equality if it occurs in no block.
    witness = [1, 1, 1] + [0]*(DIMENSION-3)
    if any(sum(witness[i] for i in block) > 2 for block in blocks):
        raise ValueError("the proposed farthest direction violates a block inequality")
    if sum(x*x for x in witness) != MAX_NORM_SQUARED:
        raise ValueError("the lower bound does not attain the upper bound")
    return leaves


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--submission", type=Path, default=ROOT / "submission" / "kissing.json")
    parser.add_argument("--certificate", type=Path, default=ROOT / "covering_certificate.json")
    args = parser.parse_args()
    leaves = verify(args.submission, args.certificate)
    print(f"Verified 582 centres and {leaves} terminal boxes with exact rational arithmetic.")
    print("Maximum squared norm in the constrained region = 3.")
    print("Spherical covering radius = acos(1/sqrt(3)) < 60 degrees.")
