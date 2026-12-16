import unittest
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
from dual_mass_guard import bound, envelope


class GuardTests(unittest.TestCase):
    def test_pairs(self):
        A = [[1]]*5
        T = [[Q(1,5)]*5]
        S = [[Q(1,4)]*4+[0]]*5
        P = {(i,j): ([Q(2,5)]*5,[0]*5) for i,j in combinations(range(5),2)}
        self.assertEqual(bound(A,T,S,{},2),Q(1,2))
        self.assertEqual(bound(A,T,S,P,2),Q(2,5))

    def test_tolerant(self):
        A = [[2],[2],[2]]
        T = [[Q(1,7)]*3]
        S = [[Q(1,3)]*3]*3
        self.assertEqual(bound(A,T,S,{},1),Q(1,3))
        self.assertGreaterEqual(bound(A,T,[[Q(1,4)]*3]*3,{},1),Q(1,3))

    def test_dimensions(self):
        with self.assertRaises(ValueError):
            bound([[1],[1]],[[0,0]],[[1,0],[0,1]],{},1)
        with self.assertRaises(TypeError):
            bound([[1.0]],[[1]],[[1]],{},1)
        with self.assertRaises(ValueError):
            envelope([1,1],{(1,1):0},1)
        with self.assertRaises(ValueError):
            bound([[1],[1,2]],[[1,0]],[[1,0],[0,1]],{},1)
        self.assertEqual(envelope([],{},0),0)

    def test_integer_vectors(self):
        rng = Random(17403)
        for _ in range(80):
            A = [[1,0],[0,1]] + [[rng.randint(-3,3) for _ in range(2)]
                                 for _ in range(4)]
            T = [[1,0]+[0]*4,[0,1]+[0]*4]
            S = [[int(i==j) for i in range(6)] for j in range(6)]
            x = bound(A,T,S,{},2)
            for a,b in product(range(-3,4),repeat=2):
                m = sorted(abs(i*a+j*b) for i,j in A)
                self.assertLessEqual(sum(m[-2:]),x*sum(m))

    def test_random_caps(self):
        rng = Random(313137)
        for _ in range(300):
            u = [rng.randrange(1,23) for _ in range(5)]
            x = [Q(i,sum(u)) for i in u]
            caps = [i+Q(rng.randrange(3),40) for i in x]
            pairs = {(i,j): x[i]+x[j]+Q(rng.randrange(3),50)
                     for i,j in combinations(range(5),2) if rng.randrange(2)}
            for k in range(1,5):
                self.assertLessEqual(sum(sorted(x,reverse=True)[:k]),
                                     envelope(caps,pairs,k))
