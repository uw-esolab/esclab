"""Structural checks independent of Model and its iteration loop."""
from itertools import permutations
import random

import pytest

from esclab._execution_order import plan_execution


def cost(order, edges):
    pos = {v: i for i, v in enumerate(order)}
    return sum(pos[a] >= pos[b] for a, b in edges)


def test_isolated_components_and_invalid_graphs():
    assert plan_execution([], []).order == ()
    nodes = (object(), object(), object())
    assert plan_execution(nodes, []).order == nodes
    with pytest.raises(ValueError, match="Duplicate"):
        plan_execution("AA", [])
    with pytest.raises(ValueError, match="endpoint"):
        plan_execution("A", [("A", "B")])


def test_diamond_and_disconnected_chain():
    edges = ["ab", "ac", "bd", "cd", "ef"]
    plan = plan_execution("fedcba", edges)
    assert len(plan.sccs) == 6
    assert plan.backward_pairs == ()
    assert cost(plan.order, edges) == 0
    assert plan.greedy_choices == 0


def test_self_loops_count_but_do_not_change_choices():
    plan = plan_execution("abc", ["aa", "aa", "ab", "bc", "cb", "cc"])
    assert plan.order == tuple("abc")
    assert plan.sccs == (("a",), ("b", "c"))
    assert set(plan.backward_pairs) == {("a", "a"), ("c", "c"), ("c", "b")}
    assert plan.backward_signals == 4
    assert plan.greedy_choices == plan.tied_choices == 1


def test_equal_degree_ring_starts_at_first_registration():
    for nodes in permutations("abcd"):
        plan = plan_execution(nodes, ["ab", "bc", "cd", "da"] * 2)
        assert plan.order[0] == nodes[0]
        assert plan.backward_pairs == ((plan.order[-1], nodes[0]),)
        assert plan.backward_signals == 2


def test_parallel_signals_can_change_the_tear():
    edges = ["ab"] * 3 + ["bc"] * 3 + ["cd"] * 2 + ["da"]
    weighted = plan_execution("bcda", edges)
    simple = plan_execution("bcda", edges, weighted=False)
    assert weighted.order == tuple("abcd")
    assert weighted.tied_choices == 0
    assert simple.order == tuple("bcda")
    assert simple.backward_signals == 3
    assert weighted.backward_signals == min(cost(o, edges) for o in permutations("abcd")) == 1


def test_overlapping_cycles_feed_a_separate_loop():
    edges = ["ab", "bc", "ca", "bd", "db", "ce", "ef", "fe"]
    plan = plan_execution("fedcba", edges)
    assert list(map(set, plan.sccs)) == [set("abcd"), set("ef")]
    assert ("c", "e") not in plan.backward_pairs
    assert plan.backward_signals == 3


def test_iterative_traversal_handles_deep_networks():
    n = 5000
    edges = [(v, v - 1) for v in range(1, n)]
    chain = plan_execution(range(n), edges)
    assert chain.order == tuple(reversed(range(n)))
    ring = plan_execution(range(n), edges + [(0, n - 1)])
    assert ring.order == (0, *range(n - 1, 0, -1))
    assert ring.backward_signals == 1


@pytest.mark.parametrize("weighted", [False, True])
def test_random_graphs_against_transitive_closure(weighted):
    rng = random.Random(42)
    for n in range(1, 15):
        nodes = list(range(n))
        for _ in range(12):
            pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(rng.randrange(4*n))]
            plan = plan_execution(nodes, pairs, weighted=weighted)
            rng.shuffle(pairs)
            assert plan == plan_execution(nodes, iter(pairs), weighted=weighted)
            assert sorted(plan.order) == nodes
            assert plan.order == sum(plan.sccs, ())
            assert plan.backward_signals == cost(plan.order, pairs)
            reachable = [{v} for v in nodes]
            for a, b in pairs:
                reachable[a].add(b)
            for k in nodes:
                for a in nodes:
                    if k in reachable[a]:
                        reachable[a].update(reachable[k])
            owner = {v: i for i, group in enumerate(plan.sccs) for v in group}
            for a in nodes:
                for b in reachable[a]:
                    assert owner[a] <= owner[b]
                    assert (owner[a] == owner[b]) == (a in reachable[b])


def test_pair_limit_and_scc_boundaries():
    edges = ["ab", "bc", "ca", "bd", "de", "ef", "fd"]
    assert plan_execution("abcdef", edges, pair_limit=10).pair_moves == ()
    with pytest.raises(ValueError, match="pair_limit"):
        plan_execution("abc", [], pair_limit=-1)


@pytest.mark.parametrize("weighted", [False, True])
def test_pair_moves_against_full_rescoring(weighted):
    """Replay each reported move against a brute force neighborhood search."""
    rng = random.Random(313)
    directions = set()
    for n in range(4, 10):
        nodes = list(range(n))
        for _ in range(20):
            edges = [(i, (i + 1) % n) for i in nodes]  # One SCC
            edges.extend((rng.randrange(n), rng.randrange(n)) for _ in range(3*n))
            objective = edges if weighted else set(edges)
            initial = plan_execution(nodes, edges, weighted=weighted)
            plan = plan_execution(nodes, edges, weighted=weighted, pair_limit=100)
            assert plan == plan_execution(nodes, reversed(edges), weighted=weighted, pair_limit=100)
            first = plan_execution(nodes, edges, weighted=weighted, pair_limit=1)
            assert first.pair_moves == plan.pair_moves[:1]
            current = list(initial.order)
            for move in (*plan.pair_moves, None):
                base = cost(current, objective)
                best = (0, 0)
                expected = None
                for i in range(n - 1):
                    pair = current[i:i+2]
                    rest = current[:i] + current[i+2:]
                    for j in range(n - 1):
                        trial = rest[:j] + pair + rest[j:]
                        gain = base - cost(trial, objective)
                        if (gain, -abs(j-i)) > best:
                            best = (gain, -abs(j-i))
                            expected = (*pair, j-i, gain)
                            improved = trial
                assert move == expected
                if move is not None:
                    directions.add(move[2] > 0)
                    current = improved
            assert tuple(current) == plan.order
            assert cost(current, edges) == plan.backward_signals
    assert directions == {True, False}
