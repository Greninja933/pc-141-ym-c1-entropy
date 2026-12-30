"""Lift physical fiber links to Z^4, then majorize all rectangular quotients.

See proof.md. Integer arithmetic only. A dart is an ordered pair of links.
The two link axes are the actual axes, not the coordinate-pair numbers.
"""
from collections import Counter, defaultdict
from itertools import product


def move(x, d, sign):
    return x[:d] + (x[d] + sign,) + x[d+1:]


def axis(x, group):
    return 2*group + (x[2-2*group] + x[3-2*group]) % 2


def adjacent(link):
    x, d = link
    yield move(x, d ^ 1, -1), d
    yield move(x, d ^ 1, 1), d
    for endpoint in (x, move(x, d, 1)):
        other = axis(endpoint, 1 - d//2)
        yield endpoint, other
        yield move(endpoint, other, -1), other


def codegrees():
    # For two steps the displacements in each coordinate are in [-2,2].
    # Only period four can identify distinct values. Period six stands
    # for any larger even period. Keep all possible initial parities.
    largest = tested = 0
    for x in product((0, 1), repeat=4):
        for group in (0, 1):
            root = x, axis(x, group)
            first = list(adjacent(root))
            if len(set(first)) != 6 or any(root not in list(adjacent(y)) for y in first):
                raise ArithmeticError("neighborhood")
            two = [z for y in first for z in adjacent(y)]
            for periods in product((4, 6), repeat=4):
                def modulo(link):
                    p, d = link
                    return tuple(t % l for t, l in zip(p, periods)), d
                if len(set(map(modulo, first))) != 6:
                    raise ArithmeticError("parallel edges")
                counts = Counter(map(modulo, two))
                if counts.pop(modulo(root)) != 6:
                    raise ArithmeticError("two-step return")
                largest = max(largest, max(counts.values()))
                tested += 1
    return tested, largest


def advance(vector):
    at = defaultdict(int)
    for (_, end), n in vector.items():
        at[end] += n
    out = {}
    for end, total in at.items():
        for nxt in adjacent(end):
            allowed = total - vector.get((nxt, end), 0)
            if allowed < 0:
                raise ArithmeticError("reverse")
            if allowed:
                out[end, nxt] = allowed
    return out


def relative(dart):
    (x, d), (y, e) = dart
    return (d, e, tuple(b-a for a, b in zip(x, y)), tuple(a % 2 for a in x))


def quotient_bound(vector, home=None):
    # State consists of the tail location and the translation type of
    # the two physical links. All periods are even and at least four.
    data = {}
    fixed = None if home is None else relative(home)
    for dart, n in vector.items():
        kind = relative(dart)
        if fixed is None or kind == fixed:
            point = dart[0][0] + (kind,)
            if point in data:
                raise ArithmeticError("non-injective state")
            data[point] = n

    for _ in range(4):
        lines = defaultdict(list)
        for key, n in data.items():
            lines[key[1:]].append((key[0], n))
        data = {}
        for key, line in lines.items():
            if fixed is None:
                value = max(n for x, n in line)
                span = max(line)[0] - min(line)[0]
                for period in range(4, span + 1, 2):
                    buckets = defaultdict(int)
                    for x, n in line:
                        buckets[x % period] += n
                    value = max(value, max(buckets.values()))
            else:
                value = sum(n for x, n in line if x == 0)
                for period in range(4, max(abs(x) for x, n in line) + 1, 2):
                    value = max(value, sum(n for x, n in line if x % period == 0))
            if value:
                data[key] = value
    return max(data.values(), default=0)


def compute(length=16):
    root = (0, 0, 0, 0), 0
    diagonal = {}
    cap = 0
    for second in (1, 2):
        first = root, list(adjacent(root))[second]
        vector = {first: 1}
        for l in range(1, length+1):
            vector = advance(vector)
            if sum(vector.values()) != 5**l:
                raise ArithmeticError("row sum")
            if l >= 4 and l % 2 == 0:
                diagonal[l] = max(diagonal.get(l, 0), quotient_bound(vector, first))
        cap = max(cap, quotient_bound(vector))
    return diagonal, cap


if __name__ == "__main__":
    print(codegrees())
    print(compute())
