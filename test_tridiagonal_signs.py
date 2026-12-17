"""Independent characteristic-polynomial check by permutation expansion."""
from itertools import permutations, product
from random import Random
from unittest import TestCase

from tridiagonal_signs import bounds, negative_count


def oracle(d, b):
    # Coefficients of det(tI + A) in ascending order. Since every root is
    # real, the number of sign changes equals the number of positive roots.
    n = len(d)
    out = [0]*(n+1)
    for p in permutations(range(n)):
        if any(abs(i-j) > 1 for i,j in enumerate(p)):
            continue
        v = [(-1)**sum(i>j for q,i in enumerate(p) for j in p[q+1:])]
        for i,j in enumerate(p):
            if i == j:
                v = [a*d[i]+c for a,c in zip(v+[0], [0]+v)]
            else:
                v = [a*b[min(i,j)] for a in v]
        for i,a in enumerate(v):
            out[i] += a
    nz = [v for v in out if v]
    return sum(a*b < 0 for a,b in zip(nz, nz[1:]))


class TestSigns(TestCase):
    def check_matrix(self, d, b, t):
        exact = oracle(d, b)
        self.assertEqual(negative_count(d, b), exact)
        low, high = bounds(d, b, t)
        self.assertLessEqual(low, exact)
        self.assertLessEqual(exact, high)

    def test_exhaustive_small(self):
        for n in range(5):
            for d in product((-1, 0, 1), repeat=n):
                for b in product((-1, 0, 2), repeat=max(0,n-1)):
                    self.check_matrix(d,b,[1]*n)

    def test_random(self):
        rng = Random(91)
        for _ in range(250):
            n = rng.randrange(1,8)
            self.check_matrix([rng.randrange(-10,21) for _ in range(n)],
                              [rng.randrange(-8,9) for _ in range(n-1)],
                              [rng.randrange(1,10) for _ in range(n)])

    def test_huge_and_singular_blocks(self):
        z = 10**300
        self.check_matrix([0,z,z,-z,0,0],[0,z,0,1,0],[1,z,1,1,z,1])
        self.assertEqual(negative_count([0,0,0,-3],[0,1,0]), 2)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError): negative_count([2], [1])
        with self.assertRaises(TypeError): negative_count([2.0], [])
        with self.assertRaises(ValueError): bounds([1,2],[1],[1,0])
        with self.assertRaises(ValueError): bounds([1],[],[])
