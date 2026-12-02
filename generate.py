"""Construct and verify kissing configurations using exact integer arithmetic."""
import argparse
from itertools import combinations, product
import json
from pathlib import Path


def signed_supports(dimension, supports, magnitude=1):
    for support in supports:
        for signs in product((-1, 1), repeat=len(support)):
            vector = [0] * dimension
            for coordinate, sign in zip(support, signs):
                vector[coordinate] = magnitude * sign
            yield vector


def all_roots():
    yield from signed_supports(8, combinations(range(8), 2), 2)
    yield from (list(x) for x in product((-1, 1), repeat=8) if sum(x) % 4 == 0)


def exceptional_roots(dimension):
    repeat = 9 - dimension
    vectors = [x[:dimension] for x in all_roots() if len(set(x[-repeat:])) == 1]
    gram = [[int(i == j) * (repeat if i == dimension - 1 else 1)
             for j in range(dimension)] for i in range(dimension)]
    return {"vectors": vectors, "gram": gram}


def multiply(x, y):
    """GF(9) with i²=-1, stored as a+3b for a+bi."""
    a, b = x % 3, x // 3
    c, d = y % 3, y // 3
    return (a*c-b*d) % 3 + 3*((a*d+b*c) % 3)


def steiner_quadruples():
    infinity = 9
    inverse = {x: next(y for y in range(1, 9) if multiply(x, y) == 1)
               for x in range(1, 9)}
    transforms = [
        tuple(((x+1) % 3+3*(x//3)) if x < 9 else infinity for x in range(10)),
        tuple((x % 3+3*((x//3+1) % 3)) if x < 9 else infinity for x in range(10)),
        tuple(inverse.get(x, infinity if x == 0 else 0) for x in range(10)),
    ]
    transforms.extend(tuple(multiply(x,factor) if x < 9 else infinity
                            for x in range(10)) for factor in range(2, 9))
    queue = [(0, 1, 2, infinity)]
    orbit = set(queue)
    for block in queue:
        for transform in transforms:
            mapped = tuple(sorted(transform[x] for x in block))
            if mapped not in orbit:
                orbit.add(mapped)
                queue.append(mapped)
    assert len(orbit) == 30
    return sorted(orbit)


def from_blocks(dimension, blocks):
    triples = set()
    for block in blocks:
        assert len(block) == len(set(block)) == 4 and all(0 <= x < dimension for x in block)
        for triple in combinations(sorted(block), 3):
            assert triple not in triples
            triples.add(triple)
    axes = signed_supports(dimension, combinations(range(dimension), 1), 2)
    return {"vectors": [*axes, *signed_supports(dimension, blocks)]}


def check(configurations):
    for dimension, data in configurations.items():
        vectors = data["vectors"]
        gram = data.get("gram")
        if gram:
            # Only our positive diagonal Gram matrices are used.
            assert all(g > 0 for g in [gram[i][i] for i in range(dimension)])
            assert all(gram[i][j] == 0 for i, j in combinations(range(dimension), 2))
            transformed = [[a*gram[i][i] for i, a in enumerate(v)] for v in vectors]
        else:
            transformed = vectors
        dot = lambda x, y: sum(a*b for a, b in zip(x, y))
        size = dot(vectors[0], transformed[0])
        assert size > 0 and all(dot(v, w) == size for v, w in zip(vectors, transformed))
        largest = max(dot(vectors[i], transformed[j]) for i, j in combinations(range(len(vectors)), 2))
        assert 2*largest <= size
        print(f"d={dimension}: N={len(vectors)}, squared norm={size}, max dot={largest}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("blocks", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    blocks11 = [tuple(map(int, line.split())) for line in args.blocks.read_text().splitlines()]
    blocks10 = steiner_quadruples()
    blocks9 = [block for block in blocks10 if 9 not in block]
    configurations = {
        5: {"vectors": list(signed_supports(5, combinations(range(5), 2)))},
        6: exceptional_roots(6),
        7: exceptional_roots(7),
        9: from_blocks(9, blocks9),
        10: from_blocks(10, blocks10),
        11: from_blocks(11, blocks11),
    }
    check(configurations)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(configurations, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
