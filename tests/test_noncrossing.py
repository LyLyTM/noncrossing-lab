import math
import unittest
from collections import Counter

from noncrossing.core import (
    NCPoset, absolute_interval_size, atom_relation_census, bell,
    catalan, catalan_coxeter, compose, cycle_type_representatives,
    interval_size_errors, inverse, lattice_comparison, le_absolute,
    narayana, nc_dihedral, nc_signed, order_complex_homology,
    reflection_length, reflection_length_distribution,
    weak_interval_size,
)

POSE = {n: NCPoset(n) for n in range(2, 9)}


class TestTypeA(unittest.TestCase):
    def test_sizes_catalan(self):
        for n, p in POSE.items():
            self.assertEqual(len(p.elements), catalan(n))

    def test_rank_narayana(self):
        for n, p in POSE.items():
            for k in range(n):
                self.assertEqual(p.rank_distribution()[k],
                                 narayana(n, k))

    def test_rank_symmetric(self):
        for n, p in POSE.items():
            d = p.rank_distribution()
            for k in range(n):
                self.assertEqual(d[k], d[n - 1 - k])

    def test_edges_formula(self):
        for n, p in POSE.items():
            if n >= 3:
                self.assertEqual(p.cover_edges(),
                                 math.comb(2 * n, n - 2))

    def test_maximal_chains(self):
        for n, p in POSE.items():
            self.assertEqual(p.maximal_chains(), n ** (n - 2))

    def test_mobius(self):
        for n, p in POSE.items():
            self.assertEqual(p.mobius_from_e()[p.c],
                             (-1) ** (n - 1) * catalan(n - 1))

    def test_mobius_product_formula(self):
        # mu(e, w) = prod over blocks (-1)^{|B|-1} Catalan(|B|-1)
        for n in range(2, 8):
            p = POSE[n]
            mu = p.mobius_from_e()
            from noncrossing.core import cycle_blocks
            for w in p.elements:
                pred = math.prod((-1) ** (len(b) - 1)
                                 * catalan(len(b) - 1)
                                 for b in cycle_blocks(w))
                self.assertEqual(mu[w], pred)

    def test_meet_never_differs_join_does(self):
        for n in range(3, 8):
            r = lattice_comparison(POSE[n])
            self.assertEqual(r["meet_diff"], 0)
        self.assertEqual(lattice_comparison(POSE[4])["join_diff"], 2)
        self.assertEqual(lattice_comparison(POSE[5])["join_diff"], 50)
        self.assertEqual(lattice_comparison(POSE[6])["join_diff"], 902)

    def test_interval_product(self):
        for n, p in POSE.items():
            self.assertEqual(interval_size_errors(p), (0, 0))

    def test_interval_by_cycle_type(self):
        for n in (5, 6):
            for cyc, top in cycle_type_representatives(n).items():
                self.assertEqual(absolute_interval_size(n, top),
                                 math.prod(catalan(s) for s in cyc))

    def test_kreweras(self):
        for n in range(2, 8):
            p = POSE[n]
            for w in p.elements:
                kw = p.kreweras(w)
                self.assertIn(kw, p.index)
                self.assertEqual(reflection_length(kw),
                                 n - 1 - reflection_length(w))
                self.assertEqual(
                    p.kreweras(kw),
                    compose(compose(inverse(p.c), w), p.c))
                self.assertNotEqual(kw, w)

    def test_kreweras_order_reversing(self):
        for n in range(2, 7):
            p = POSE[n]
            for x in p.elements:
                for y in p.elements:
                    if le_absolute(x, y):
                        self.assertTrue(le_absolute(p.kreweras(y),
                                                    p.kreweras(x)))

    def test_rotation_orbits_prime(self):
        for n in (5, 7):
            p = POSE[n]
            sizes = Counter(p.rotation_orbits())
            self.assertEqual(sizes[1], 2)  # only e and c fixed
            self.assertEqual(sizes[n], (catalan(n) - 2) // n)

    def test_order_complex_wedge(self):
        for n in range(4, 7):
            h = order_complex_homology(POSE[n])
            betti = h["betti_reduced"]
            for dim, b in betti.items():
                self.assertEqual(b, catalan(n - 1) if dim == n - 3
                                 else 0)
            self.assertEqual(h["euler"],
                             1 + (-1) ** (n - 1) * catalan(n - 1))

    def test_chain_counts_top(self):
        for n in range(3, 9):
            p = POSE[n]
            self.assertEqual(p.chain_counts()[n - 2], n ** (n - 2))

    def test_bell_crossing(self):
        self.assertEqual([bell(n) - catalan(n) for n in range(2, 9)],
                         [0, 0, 1, 10, 71, 448, 2710])

    def test_weak_interval(self):
        for n in range(2, 9):
            self.assertEqual(weak_interval_size(n), n)

    def test_reflection_distribution_stirling(self):
        # unsigned Stirling numbers of the first kind, by #cycles
        self.assertEqual(reflection_length_distribution(5),
                         Counter({0: 1, 1: 10, 2: 35, 3: 50, 4: 24}))

    def test_atom_relations(self):
        r = atom_relation_census(5)
        self.assertEqual(r["atoms"], 10)
        self.assertEqual(r["commuting_pairs"], 30)
        self.assertEqual(r["braid_pairs"], 60)
        self.assertEqual(r["lcm_rank2_pairs"], 80)


class TestOtherTypes(unittest.TestCase):
    def test_type_b(self):
        for n in range(2, 6):
            r = nc_signed(n, "B")
            self.assertEqual(r["nc_size"], math.comb(2 * n, n))
            self.assertEqual(r["l_c"], n)
            self.assertEqual(r["reflections"], n * n)

    def test_type_d(self):
        for n in range(4, 7):
            r = nc_signed(n, "D")
            self.assertEqual(r["nc_size"],
                             math.comb(2 * n, n)
                             - math.comb(2 * n - 2, n - 1))
            self.assertEqual(r["l_c"], n)
            self.assertEqual(r["reflections"], n * (n - 1))

    def test_dihedral(self):
        for m in range(3, 13):
            r = nc_dihedral(m)
            self.assertEqual(r["nc_size"], m + 2)
            self.assertEqual(r["l_c"], 2)

    def test_coxeter_catalan_formula(self):
        for n in range(2, 9):
            self.assertEqual(
                catalan_coxeter(list(range(2, n + 1)), n), catalan(n))
        for n in range(2, 6):
            self.assertEqual(
                catalan_coxeter([2 * i for i in range(1, n + 1)], 2 * n),
                nc_signed(n, "B")["nc_size"])

    def test_rank_symmetric_other_types(self):
        for typ, ns in (("B", range(2, 6)), ("D", range(4, 7))):
            for n in ns:
                d = nc_signed(n, typ)["rank_distribution"]
                for k in range(n + 1):
                    self.assertEqual(d[k], d[n - k])


if __name__ == "__main__":
    unittest.main()
