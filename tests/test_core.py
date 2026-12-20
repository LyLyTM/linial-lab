import random
import unittest

from linial_lab.core import *


class TestDefinitions(unittest.TestCase):
    def test_path_xyz_example(self):
        # Paper p.1: D = path xyz, pi_1 = 1 < 2 = alpha_1, chi_1 = 2 < 3 = lambda_1
        p = params(directed_path(3))
        self.assertEqual(p.pi(1), 1)
        self.assertEqual(p.alpha(1), 2)
        self.assertEqual(p.chi(1), 2)
        self.assertEqual(p.lam(1), 3)

    def test_empty_and_complete(self):
        p = params(empty_digraph(5))
        self.assertEqual(p.profiles()["pi"], [5, 5, 5, 5, 5])
        self.assertEqual(p.profiles()["alpha"], [5, 5, 5, 5, 5])
        self.assertEqual(p.chi(1), 1)
        self.assertEqual(p.lam(1), 1)
        q = params(complete_digraph(5))
        self.assertEqual(q.alpha(1), 1)
        self.assertEqual(q.pi(1), 1)
        self.assertEqual(q.chi(1), 5)
        self.assertEqual(q.lam(1), 5)

    def test_tournament_equality(self):
        rng = random.Random(0)
        for _ in range(20):
            p = params(random_tournament(7, rng))
            for s in range(1, 8):
                self.assertEqual(p.pi(s), p.alpha(s))
                self.assertEqual(p.chi(s), p.lam(s))

    def test_poset_equality_greene_kleitman(self):
        rng = random.Random(1)
        for _ in range(30):
            p = params(random_dag(8, 0.4, rng, transitive=True))
            for s in range(1, 9):
                self.assertEqual(p.pi(s), p.alpha(s))
                self.assertEqual(p.chi(s), p.lam(s))

    def test_saturation(self):
        rng = random.Random(2)
        for _ in range(30):
            D = random_oriented(7, 0.5, rng)
            p = params(D)
            self.assertEqual(p.pi(p.lambda1), 7)
            self.assertEqual(p.alpha(p.lambda1), 7)
            self.assertEqual(p.chi(p.alpha1), 7)
            self.assertEqual(p.lam(p.alpha1), 7)


class TestFormulaVsDirect(unittest.TestCase):
    def test_pi_chi_formula(self):
        rng = random.Random(20)
        for _ in range(60):
            D = random_digraph(7, 0.35, rng)
            p = params(D)
            for s in range(1, 8):
                self.assertEqual(p.pi(s), p.pi_direct(s))
                self.assertEqual(p.chi(s), p.chi_direct(s))


class TestLinialExhaustive(unittest.TestCase):
    def test_all_digraphs_n4(self):
        count = 0
        for D in all_digraphs(4):
            count += 1
            p = params(D)
            for s in range(1, 5):
                self.assertLessEqual(p.pi(s), p.alpha(s))
                self.assertLessEqual(p.chi(s), p.lam(s))
        self.assertEqual(count, 4096)

    def test_random_larger(self):
        rng = random.Random(3)
        for _ in range(60):
            D = random_digraph(9, 0.3, rng)
            p = params(D)
            for s in range(1, 10):
                self.assertLessEqual(p.pi(s), p.alpha(s))
                self.assertLessEqual(p.chi(s), p.lam(s))


class TestTheorem13(unittest.TestCase):
    def test_dfs_chain_all_orders_n5(self):
        import itertools
        rng = random.Random(4)
        for _ in range(8):
            D = random_oriented(6, 0.5, rng)
            p = params(D)
            for root_order in itertools.permutations(range(6)):
                parent, visited, back, H = dfs_forest(D, list(root_order))
                self.assertTrue(is_acyclic(H))
                ph = params(H)
                for s in range(1, 7):
                    self.assertLessEqual(p.pi(s), ph.pi(s))
                    self.assertLessEqual(ph.pi(s), p.alpha(s))
                    self.assertLessEqual(p.chi(s), ph.lam(s))
                    self.assertLessEqual(ph.lam(s), p.lam(s))

    def test_back_arcs_are_ancestor_arcs(self):
        rng = random.Random(5)
        for _ in range(50):
            D = random_digraph(8, 0.35, rng)
            parent, visited, back, H = dfs_forest(D)
            for u, v in back:
                # v proper ancestor of u
                chain = []
                x = parent[u]
                while x >= 0:
                    chain.append(x)
                    x = parent[x]
                self.assertIn(v, chain)
            # H keeps every non-back arc
            for u, v in arcs(D):
                if (u, v) not in back:
                    self.assertTrue(H[u] >> v & 1)

    def test_lemma24_low(self):
        rng = random.Random(6)
        checked = 0
        for _ in range(15):
            D = random_oriented(7, 0.5, rng)
            parent, visited, back, H = dfs_forest(D)
            for x, t in stable_cut_pairs(H):
                low = low_set(parent, x)
                self.assertTrue(is_stable(D, low))
                self.assertTrue(is_antichain(parent, low))
                self.assertGreaterEqual(popcount(low),
                                        popcount(x) - popcount(t))
                checked += 1
        self.assertGreater(checked, 1000)


class TestLemmas25_26(unittest.TestCase):
    def test_lemma25_identity_all_digraphs(self):
        rng = random.Random(7)
        for _ in range(80):
            D = random_digraph(7, 0.35, rng)
            p = params(D)
            for s in range(0, 8):
                self.assertEqual(7 - p.pi(s),
                                 max(p.lam(j) - s * j for j in range(8)))

    def test_lemma26_conjugacy_acyclic(self):
        rng = random.Random(8)
        for _ in range(80):
            D = random_dag(8, 0.4, rng)
            p = params(D)
            delta = [p.lam(i) - p.lam(i - 1) for i in range(1, 9)]
            for i in range(7):
                self.assertGreaterEqual(delta[i], delta[i + 1])
            for s in range(0, 9):
                self.assertEqual(8 - p.pi(s),
                                 sum(max(d - s, 0) for d in delta))


class TestOrthogonal(unittest.TestCase):
    def test_berge_and_ahh_all_digraphs_n4(self):
        berge = ahh = 0
        for D in all_digraphs(4):
            p = params(D)
            parts = path_partitions(D)
            for s in range(1, 5):
                for part in parts:
                    if sum(min(s, len(q)) for q in part) == p.pi(s):
                        berge += 1
                        self.assertTrue(has_orthogonal_partial(D, part, s))
            for k in range(1, 5):
                for pack in optimal_packs(D, k):
                    ahh += 1
                    self.assertTrue(orthogonal_colouring_exists(D, pack, k))
        self.assertGreater(berge, 100000)
        self.assertGreater(ahh, 50000)

    def test_corollary18(self):
        rng = random.Random(9)
        for n in range(4, 10):
            for _ in range(15):
                D = random_oriented(n, 0.5, rng)
                for k in range(n // 3, n + 1):
                    if k == 0:
                        continue
                    for pack in optimal_packs(D, k, limit=25):
                        self.assertTrue(
                            orthogonal_colouring_exists(D, pack, k, max_big=2))

    def test_restricted_berge_s3(self):
        # Theorem 1.7: AHH implies Berge for s=3; check instances directly.
        rng = random.Random(10)
        for _ in range(30):
            D = random_oriented(7, 0.5, rng)
            p = params(D)
            for part in path_partitions(D):
                if sum(min(3, len(q)) for q in part) == p.pi(3):
                    self.assertTrue(has_orthogonal_partial(D, part, 3))


class TestInvariance(unittest.TestCase):
    def test_converse(self):
        rng = random.Random(11)
        for _ in range(50):
            D = random_digraph(7, 0.3, rng)
            self.assertEqual(params(D).profiles(),
                             params(converse(D)).profiles())

    def test_adding_arc_monotonicity(self):
        rng = random.Random(12)
        for _ in range(60):
            D = list(random_oriented(7, 0.4, rng))
            p = params(tuple(D))
            u, v = rng.sample(range(7), 2)
            D[u] |= 1 << v
            q = params(tuple(D))
            for s in range(1, 8):
                self.assertLessEqual(q.pi(s), p.pi(s))
                self.assertLessEqual(q.alpha(s), p.alpha(s))
                self.assertGreaterEqual(q.chi(s), p.chi(s))
                self.assertGreaterEqual(q.lam(s), p.lam(s))

    def test_profiles_monotone(self):
        rng = random.Random(13)
        for _ in range(50):
            p = params(random_oriented(8, 0.5, rng))
            prof = p.profiles()
            for key in prof:
                vals = prof[key]
                self.assertEqual(vals, sorted(vals))


class TestHeuristics(unittest.TestCase):
    def test_ghrv_layers(self):
        rng = random.Random(14)
        for _ in range(50):
            D = random_dag(9, 0.35, rng)
            p = params(D)
            colour = longest_path_layers(D)
            self.assertEqual(max(colour), p.lambda1)
            # proper colouring
            for u, v in arcs(D):
                self.assertNotEqual(colour[u], colour[v])

    def test_greedy_bounds(self):
        rng = random.Random(15)
        for _ in range(50):
            D = random_oriented(9, 0.4, rng)
            p = params(D)
            self.assertGreaterEqual(len(greedy_path_partition(D)), p.pi(1))
            self.assertLessEqual(greedy_stable_cover(D, 2), p.alpha(2))
            self.assertLessEqual(greedy_stable_cover(D, 2), p.alpha(2))

    def test_dfs_depth_colouring_proper(self):
        rng = random.Random(16)
        for _ in range(50):
            D = random_digraph(8, 0.3, rng)
            colour = dfs_colouring(D)
            # adjacent vertices may share depth only via back/cross arcs;
            # tree arcs always change depth
            parent, _, _, H = dfs_forest(D)
            for v in range(8):
                if parent[v] >= 0:
                    self.assertEqual(colour[v], colour[parent[v]] + 1)


if __name__ == "__main__":
    unittest.main()
