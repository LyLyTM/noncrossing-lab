"""Benchmark / census tables for noncrossing-lab (10 tables).

Run: python3 -m benchmarks.bench
"""

import math
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from noncrossing.core import (
    NCPoset, absolute_interval_size, atom_relation_census, bell,
    catalan, catalan_coxeter, cycle_type_representatives,
    interval_size_errors, lattice_comparison, narayana, nc_dihedral,
    nc_signed, order_complex_homology, reflection_length,
    reflection_length_distribution, weak_interval_size,
)

POSE = {}


def poset(n):
    if n not in POSE:
        POSE[n] = NCPoset(n)
    return POSE[n]


def table1_census():
    print("== 1. NC(n) census: size, edges, maximal chains, mu(e,c) ==")
    print("n  |NC|  rank distribution              edges  maxchains  mu")
    for n in range(2, 9):
        p = poset(n)
        ranks = [p.rank_distribution()[k] for k in range(n)]
        print(f"{n}  {len(p.elements):>4}  {str(ranks):<32} "
              f"{p.cover_edges():>5}  {p.maximal_chains():>9}  "
              f"{p.mobius_from_e()[p.c]:>4}")


def table2_narayana_bell():
    print("\n== 2. Rank = Narayana; crossing partitions = Bell - Catalan ==")
    for n in range(2, 9):
        p = poset(n)
        ok = all(p.rank_distribution()[k] == narayana(n, k)
                 for k in range(n))
        print(f"n={n}: Narayana match {ok}, Bell {bell(n)}, "
              f"Catalan {catalan(n)}, crossing {bell(n) - catalan(n)}")


def table3_lattice():
    print("\n== 3. NC join/meet vs partition lattice Pi_n ==")
    for n in range(3, 8):
        r = lattice_comparison(poset(n))
        print(f"n={n}: pairs {r['pairs']}, join differs "
              f"{r['join_diff']}, meet differs {r['meet_diff']}, "
              f"join rank gap {sorted(r['join_rank_gap'].items())}")


def table4_intervals():
    print("\n== 4. Interval sizes: product of Catalan block sizes ==")
    for n in range(2, 9):
        print(f"n={n}: [e,w]/[w,c] formula errors "
              f"{interval_size_errors(poset(n))}")
    print("|[e, top]| by cycle type of top, n=6 (product formula):")
    for cyc, top in cycle_type_representatives(6).items():
        pred = math.prod(catalan(s) for s in cyc)
        print(f"  {cyc}: {absolute_interval_size(6, top)} "
              f"(product {pred})")


def table5_kreweras_rotation():
    print("\n== 5. Kreweras complement and rotation action ==")
    for n in range(2, 9):
        p = poset(n)
        kfix = sum(1 for w in p.elements if p.kreweras(w) == w)
        orbits = p.rotation_orbits()
        print(f"n={n}: K fixed points {kfix}, rotation orbits "
              f"{len(orbits)} sizes {sorted(Counter(orbits).items())}")


def table6_order_complex():
    print("\n== 6. Order complex of proper part (lab proxy, mod 1000003) ==")
    for n in range(3, 7):
        h = order_complex_homology(poset(n))
        print(f"n={n}: f {h['f_vector']}, reduced Betti "
              f"{h['betti_reduced']}, Euler {h['euler']}")


def table7_other_types():
    print("\n== 7. NC intervals in types B, D, I2 vs Coxeter-Catalan ==")
    for n in range(2, 6):
        r = nc_signed(n, "B")
        pred = catalan_coxeter([2 * i for i in range(1, n + 1)], 2 * n)
        print(f"B{n}: |W| {r['group_order']}, reflections "
              f"{r['reflections']}, l(c) {r['l_c']}, |NC| "
              f"{r['nc_size']} (formula {pred}), ranks "
              f"{sorted(r['rank_distribution'].items())}")
    for n in range(4, 7):
        r = nc_signed(n, "D")
        pred = catalan_coxeter(
            [2 * i for i in range(1, n)] + [n], 2 * n - 2)
        print(f"D{n}: |W| {r['group_order']}, reflections "
              f"{r['reflections']}, l(c) {r['l_c']}, |NC| "
              f"{r['nc_size']} (formula {pred}), ranks "
              f"{sorted(r['rank_distribution'].items())}")
    for m in range(3, 13):
        r = nc_dihedral(m)
        pred = catalan_coxeter([2, m], m)
        print(f"I2({m}): |W| {r['group_order']}, l(c) {r['l_c']}, "
              f"|NC| {r['nc_size']} (formula {pred})")


def table8_ablations():
    print("\n== 8. Ablations: weak order, no bound ==")
    for n in range(2, 9):
        print(f"n={n}: weak interval [e,c] {weak_interval_size(n)} "
              f"vs absolute {len(poset(n).elements)}")
    for n in range(2, 7):
        print(f"n={n}: l_T distribution on S_n "
              f"{sorted(reflection_length_distribution(n).items())}")


def table9_atoms():
    print("\n== 9. Dual-monoid atom (transposition) relations ==")
    for n in range(3, 7):
        print(f"n={n}: {atom_relation_census(n)}")


def table10_chains():
    print("\n== 10. Chain counts of proper part; maximal chains = n^(n-2) ==")
    for n in range(3, 9):
        p = poset(n)
        print(f"n={n}: chains by cardinality "
              f"{sorted(p.chain_counts().items())}, maximal "
              f"{p.maximal_chains()} = {n}^{n - 2} = {n ** (n - 2)}")


def main():
    t0 = time.time()
    for fn in (table1_census, table2_narayana_bell, table3_lattice,
               table4_intervals, table5_kreweras_rotation,
               table6_order_complex, table7_other_types,
               table8_ablations, table9_atoms, table10_chains):
        fn()
    print(f"\nTotal: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
