"""Benchmarks for linial-lab: 15 exact tables.

Run: python3 benchmarks/bench_linial.py
"""
import collections
import itertools
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from linial_lab.core import *  # noqa: E402

rng = random.Random(20261220)


def avg(xs):
    return sum(xs) / len(xs) if xs else 0.0


def table(i, title):
    print(f"\n== Table {i}: {title} ==")


def main():
    t0 = time.time()

    table(1, "exhaustive: all digraphs n=4, Linial slack")
    viol = 0
    eqp = collections.Counter()
    eqc = collections.Counter()
    for D in all_digraphs(4):
        p = params(D)
        for s in range(1, 5):
            viol += p.pi(s) > p.alpha(s)
            viol += p.chi(s) > p.lam(s)
            eqp[s] += p.pi(s) == p.alpha(s)
            eqc[s] += p.chi(s) == p.lam(s)
    print("digraphs 4096 violations", viol)
    print("equality pi=alpha by s", dict(eqp), " chi=lambda by k", dict(eqc))

    table(2, "exhaustive: all oriented graphs n=5, slack distribution")
    viol = nonmono = 0
    sp = collections.Counter()
    sc = collections.Counter()
    for D in all_oriented(5):
        p = params(D)
        for s in range(1, 6):
            viol += p.pi(s) > p.alpha(s)
            viol += p.chi(s) > p.lam(s)
            sp[p.alpha(s) - p.pi(s)] += 1
            sc[p.lam(s) - p.chi(s)] += 1
        delta = [p.lam(i) - p.lam(i - 1) for i in range(1, 6)]
        nonmono += any(delta[i] < delta[i + 1] for i in range(4))
    print("oriented 59049 violations", viol, "lambda-increment non-monotone", nonmono)
    print("alpha-pi slack", dict(sorted(sp.items())))
    print("lambda-chi slack", dict(sorted(sc.items())))

    table(3, "named families n=6 profiles (pi/alpha/chi/lambda)")
    for name, D in [("empty", empty_digraph(6)), ("complete", complete_digraph(6)),
                    ("path", directed_path(6)), ("cycle", directed_cycle(6)),
                    ("transitive", transitive_tournament(6))]:
        print(name, params(D).profiles())

    table(4, "random families: mean slack alpha_s-pi_s, lambda_k-chi_k (s,k=1..3)")
    fams = [("tournament8", lambda: random_tournament(8, rng)),
            ("oriented8 p=.5", lambda: random_oriented(8, .5, rng)),
            ("digraph8 p=.3", lambda: random_digraph(8, .3, rng)),
            ("dag8 p=.4", lambda: random_dag(8, .4, rng)),
            ("poset8", lambda: random_dag(8, .4, rng, transitive=True))]
    for name, gen in fams:
        sp = [[], [], []]
        sc = [[], [], []]
        for _ in range(80):
            p = params(gen())
            for i in range(3):
                sp[i].append(p.alpha(i + 1) - p.pi(i + 1))
                sc[i].append(p.lam(i + 1) - p.chi(i + 1))
        print(name, "alpha-pi", [round(avg(x), 2) for x in sp],
              "lambda-chi", [round(avg(x), 2) for x in sc])

    table(5, "density sweep oriented n=9: slack vs p")
    for prob in (0.1, 0.25, 0.5, 0.75, 1.0):
        sp, sc = [], []
        for _ in range(60):
            p = params(random_oriented(9, prob, rng))
            sp.append(p.alpha(2) - p.pi(2))
            sc.append(p.lam(2) - p.chi(2))
        print(f"p={prob} alpha2-pi2 {avg(sp):.2f} lambda2-chi2 {avg(sc):.2f}")

    table(6, "Theorem 1.3 chain gaps at s=k=2 over random DFS orders")
    for name, gen in [("oriented8", lambda: random_oriented(8, .5, rng)),
                      ("digraph8", lambda: random_digraph(8, .3, rng)),
                      ("tournament8", lambda: random_tournament(8, rng))]:
        gaps = []
        for _ in range(30):
            D = gen()
            p = params(D)
            for _ in range(8):
                ro = list(range(8))
                rng.shuffle(ro)
                ao = [sorted([v for v in range(8) if D[u] >> v & 1],
                             key=lambda _: rng.random()) for u in range(8)]
                parent, vis, back, H = dfs_forest(D, ro, ao)
                ph = params(H)
                gaps.append((ph.pi(2) - p.pi(2), p.alpha(2) - ph.pi(2),
                             ph.lam(2) - p.chi(2), p.lam(2) - ph.lam(2),
                             len(back)))
        print(name, "pi(H)-pi, alpha-pi(H), lam(H)-chi, lam-lam(H), back arcs:",
              [round(avg([g[i] for g in gaps]), 2) for i in range(5)])

    table(7, "DFS order sensitivity n=9 (25 orders per digraph)")
    distinct, backrange = [], []
    for _ in range(40):
        D = random_oriented(9, .45, rng)
        vals, backs = set(), []
        for _ in range(25):
            ro = list(range(9))
            rng.shuffle(ro)
            ao = [sorted([v for v in range(9) if D[u] >> v & 1],
                         key=lambda _: rng.random()) for u in range(9)]
            parent, vis, back, H = dfs_forest(D, ro, ao)
            ph = params(H)
            vals.add((ph.pi(2), ph.lam(2)))
            backs.append(len(back))
        distinct.append(len(vals))
        backrange.append(max(backs) - min(backs))
    print("distinct (pi2(H),lambda2(H)) avg/max", round(avg(distinct), 2),
          max(distinct), "back-arc count range avg", round(avg(backrange), 2))

    table(8, "Lemma 2.4: |low(X)| vs |X|-|T| over all stable-cut pairs")
    tot = tight = 0
    slack = []
    for _ in range(40):
        D = random_oriented(7, .5, rng)
        parent, vis, back, H = dfs_forest(D)
        for x, t in stable_cut_pairs(H):
            tot += 1
            s = popcount(low_set(parent, x)) - (popcount(x) - popcount(t))
            slack.append(s)
            tight += s == 0
    print("pairs", tot, "tight fraction", round(tight / tot, 3),
          "mean slack", round(avg(slack), 2), "max slack", max(slack))

    table(9, "Lemma 2.5 / dual identity / conjugacy checks")
    bad25 = baddual = nonmono = 0
    for _ in range(200):
        D = random_digraph(8, .3, rng)
        p = params(D)
        for s in range(9):
            bad25 += 8 - p.pi_direct(s) != max(p.lam(j) - s * j for j in range(9))
            baddual += 8 - p.chi_direct(s) != max(p.alpha(j) - s * j for j in range(9))
        delta = [p.lam(i) - p.lam(i - 1) for i in range(1, 9)]
        nonmono += any(delta[i] < delta[i + 1] for i in range(7))
    print("Lemma2.5 mismatches", bad25, "dual mismatches", baddual,
          "cyclic delta non-monotone", nonmono, "/200")

    table(10, "Berge / AHH orthogonal colourings, exhaustive n=4 + sample n=6")
    for label, gen in [("all digraphs n=4", lambda: all_digraphs(4)),
                       ("oriented n=6 x40",
                        lambda: (random_oriented(6, .5, rng) for _ in range(40)))]:
        bt = bf = at = af = 0
        for D in gen():
            n = len(D)
            p = params(D)
            parts = path_partitions(D)
            for s in range(1, n + 1):
                for part in parts:
                    if sum(min(s, len(q)) for q in part) == p.pi(s):
                        bt += 1
                        bf += not has_orthogonal_partial(D, part, s)
            for k in range(1, n + 1):
                for pack in optimal_packs(D, k):
                    at += 1
                    af += not orthogonal_colouring_exists(D, pack, k)
        print(label, "Berge instances/failures", bt, bf,
              "AHH instances/failures", at, af)

    table(11, "Corollary 1.8: orthogonal colouring with <=2 big classes, by k")
    for n in (6, 9):
        fails = collections.Counter()
        tot = collections.Counter()
        for _ in range(25):
            D = random_oriented(n, .5, rng)
            for k in range(1, n + 1):
                for pack in optimal_packs(D, k, limit=15):
                    tot[k] += 1
                    fails[k] += not orthogonal_colouring_exists(
                        D, pack, k, max_big=2)
        print("n", n, "floor(n/3)", n // 3,
              {k: (fails[k], tot[k]) for k in sorted(tot)})

    table(12, "hill-climbing max slack n=8 (oriented)")
    def slack_pair(D):
        p = params(D)
        return (max(p.alpha(s) - p.pi(s) for s in range(1, 9)),
                max(p.lam(k) - p.chi(k) for k in range(1, 9)))
    best, bestD = (0, 0), None
    for _ in range(80):
        D = list(random_oriented(8, .5, rng))
        cur = sum(slack_pair(tuple(D)))
        for _ in range(40):
            u, v = rng.sample(range(8), 2)
            old = (D[u] >> v & 1, D[v] >> u & 1)
            states = [(0, 0), (1, 0), (0, 1)]
            ns = states[(states.index(old) + 1) % 3]
            D[u] = D[u] & ~(1 << v) | (ns[0] << v)
            D[v] = D[v] & ~(1 << u) | (ns[1] << u)
            val = sum(slack_pair(tuple(D)))
            if val >= cur:
                cur = val
            else:
                D[u] = D[u] & ~(1 << v) | (old[0] << v)
                D[v] = D[v] & ~(1 << u) | (old[1] << u)
        s = slack_pair(tuple(D))
        if sum(s) > sum(best):
            best, bestD = s, tuple(D)
    print("best (max alpha-pi, max lambda-chi)", best)
    print("profiles", params(bestD).profiles())

    table(13, "heuristics vs oracle")
    for name, gen in [("oriented10 p=.4", lambda: random_oriented(10, .4, rng)),
                      ("dag10", lambda: random_dag(10, .35, rng))]:
        g1, g2 = [], []
        for _ in range(40):
            D = gen()
            p = params(D)
            g1.append(len(greedy_path_partition(D)) - p.pi(1))
            g2.append(p.alpha(2) - greedy_stable_cover(D, 2))
        print(name, "greedy path-cover gap avg/max", round(avg(g1), 2), max(g1),
              "greedy alpha2 gap avg/max", round(avg(g2), 2), max(g2))
    g, d = [], []
    for _ in range(80):
        D = random_dag(9, .35, rng)
        g.append(max(longest_path_layers(D)) - params(D).chi(1))
        D2 = random_oriented(9, .5, rng)
        d.append(max(dfs_colouring(D2)) + 1 - params(D2).lam(1))
    print("GHRV layers - chi1 avg/max", round(avg(g), 2), max(g),
          "| DFS depth+1 - lambda1 avg/max", round(avg(d), 2), max(d))

    table(14, "converse invariance + arc monotonicity + saturation")
    bad = 0
    for _ in range(100):
        D = random_digraph(8, .3, rng)
        bad += params(D).profiles() != params(converse(D)).profiles()
        p = params(D)
        bad += p.pi(p.lambda1) != 8 or p.alpha(p.lambda1) != 8
        bad += p.chi(p.alpha1) != 8 or p.lam(p.alpha1) != 8
    print("violations", bad, "/100 digraphs")

    table(15, "oracle cost: params() wall time by n (oriented p=.5)")
    for n in (6, 8, 10, 12):
        Ds = [random_oriented(n, .5, rng) for _ in range(10)]
        t1 = time.time()
        for D in Ds:
            params(D).profiles()
        print(f"n={n} {1000 * (time.time() - t1) / 10:.1f} ms/digraph")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
