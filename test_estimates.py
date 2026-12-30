"""Supplementary checks, independent examples and negative controls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product, combinations
from math import comb, factorial
import unittest

import verify
import walks


class CrossChecks(unittest.TestCase):
    def test_geometry_from_faces(self):
        # Assemble the adjacency from physical plaquettes on a mixed torus.
        periods = (4, 6, 4, 8)
        def shift(x, d):
            return tuple((u+(i==d)) % n for i, (u, n) in enumerate(zip(x, periods)))
        def selected(link):
            x, d = link
            pair = (2, 3) if d < 2 else (0, 1)
            return (d+sum(x[k] for k in pair)) % 2 == 0

        graph = defaultdict(list)
        paths = product(*(range(t) for t in periods))
        for x in paths:
            for i, j in combinations(range(4), 2):
                links = [(x, i), (x, j), (shift(x, i), j), (shift(x, j), i)]
                pair = [edge for edge in links if selected(edge)]
                self.assertEqual(len(pair), 2)
                u, v = pair
                graph[u].append(v)
                graph[v].append(u)
        self.assertEqual(len(graph), 2*4*6*4*8)
        for u, ns in graph.items():
            actual = [(tuple(x%l for x,l in zip(y,periods)),d) for y,d in walks.adjacent(u)]
            self.assertCountEqual(ns, actual)
            count = Counter(z for v in ns for z in graph[v])
            self.assertEqual(count.pop(u),6)
            self.assertLessEqual(max(count.values()),2)

    def test_walk_by_direct_enumeration(self):
        # No aggregation of arrivals in this short walk calculation.
        root = (0,0,0,0), 0
        for head in walks.adjacent(root):
            row = {(root,head):1}
            for _ in range(7):
                direct = Counter()
                for (u,v),n in row.items():
                    for x in walks.adjacent(v):
                        if x != u:
                            direct[v,x] += n
                self.assertEqual(walks.advance(row), direct)
                row = direct

    def test_escape_and_permutation_identity(self):
        # Abstract six-site cycle. Test all exposure orders against the
        # integral in (19), evaluated exactly by the beta integral.
        sites = tuple(range(6))
        adj = [set(((i-1)%6,(i+1)%6)) for i in sites]
        def values(pins):
            # Unnormalized transition probabilities after previous killings.
            start = 0
            row = {} if start in pins else {start:F(1)}
            total = [F(0)]*6
            for _ in range(9):
                nxt = defaultdict(F)
                for j, mass in row.items():
                    touched = adj[j] & pins
                    for i in touched:
                        total[i] += mass
                    live = adj[j]-pins or {j}
                    # Nonuniform walks, including isolated vertices.
                    weights = {k:(1+k) for k in live}
                    for k,w in weights.items():
                        nxt[k] += mass * (verify.KILL if touched else 1)*w/sum(weights.values())
                row = nxt
            self.assertLessEqual(sum(total), 2*(1-sum(row.values()))/(1-verify.KILL))
            return total

        table = {}
        integral = F()
        for k in range(1,7):
            for subset in combinations(sites,k):
                pins = frozenset(subset)
                table[pins] = values(pins)
                integral += sum(table[pins])/(k*comb(6,k))
        perm_sum = F()
        for order in permutations(sites):
            for k, i in enumerate(order):
                perm_sum += table[frozenset(order[:k+1])][i]
        self.assertGreater(integral, 0)
        self.assertEqual(integral, perm_sum/factorial(6))

    def test_hessian_weight_polynomial(self):
        # Positive definiteness of 25 A^2+16 AB+3 B^2 in (24).
        self.assertGreater(25*3-8**2,0)
        for a,b in product(range(-8,9),range(1,9)):
            self.assertEqual((5*a+b)**2+2*b*(b+3*a),25*a*a+16*a*b+3*b*b)

    def test_tighter_mass_rejected(self):
        with self.assertRaisesRegex(ArithmeticError, "path contraction"):
            verify.path_check(F(".722"), F(".9995"), F(".3235"))

    def test_smaller_allowance_rejected(self):
        with self.assertRaisesRegex(ArithmeticError, "field contraction"):
            verify.path_check(F(".722"), F(".9997"), F(".323"))

    def test_wrong_entropy_target_rejected(self):
        # Lower bound on G and upper bound on H chosen within the same row.
        with self.assertRaisesRegex(ArithmeticError, "log-Sobolev"):
            verify.conclusion(F(".722"),F(".9997"),F(10000,9),F(".7803"),
                              F("4.45"),13000,650_000_000_000)


if __name__ == "__main__":
    unittest.main()
