"""Static ordering and integration with first-step network analysis."""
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


def test_self_loops_count_but_do_not_change_choices():
    plan = plan_execution("abc", ["aa", "aa", "ab", "bc", "cb", "cc"])
    assert plan.order == tuple("abc")
    assert plan.sccs == (("a",), ("b", "c"))
    assert set(plan.backward_pairs) == {("a", "a"), ("c", "c"), ("c", "b")}
    assert plan.backward_signals == 4


def test_equal_degree_ring_starts_at_first_registration():
    for nodes in permutations("abcd"):
        plan = plan_execution(nodes, ["ab", "bc", "cd", "da"] * 2)
        assert plan.order[0] == nodes[0]
        assert plan.backward_pairs == ((plan.order[-1], nodes[0]),)
        assert plan.backward_signals == 2


def test_parallel_signals_can_change_the_tear():
    edges = ["ab"] * 3 + ["bc"] * 3 + ["cd"] * 2 + ["da"]
    weighted = plan_execution("bcda", edges)
    simple = plan_execution("bcda", set(edges))
    assert weighted.order == tuple("abcd")
    assert simple.order == tuple("bcda")
    assert simple.backward_signals == 1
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


def test_random_graphs_against_transitive_closure():
    rng = random.Random(42)
    for n in range(1, 15):
        nodes = list(range(n))
        for _ in range(12):
            pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(rng.randrange(4*n))]
            plan = plan_execution(nodes, pairs)
            rng.shuffle(pairs)
            assert plan == plan_execution(nodes, iter(pairs))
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


def test_ratio_recomputed_inside_child_scc():
    # External edges must not affect either choice. After a, the remaining
    # b/c loop is tied, even though c also feeds d and y.
    edges = ["xa"] * 10 + ["ab"] * 4 + ["bc", "cb", "cd", "da"] + ["cy"] * 20
    plan = plan_execution("xyabcd", edges)
    assert plan.order == tuple("xabcdy")
    assert set(plan.backward_pairs) == {("d", "a"), ("c", "b")}


def test_ratio_takes_precedence_over_degree_difference():
    # a has the greatest difference (8 - 4), b the greatest ratio (3 / 1).
    edges = ["ac"] * 8 + ["ca"] * 4 + ["cb"] + ["bc"] * 3
    assert plan_execution("abc", edges).order == tuple("bac")


def test_model_uses_all_inputs_and_keeps_assembly_order():
    from esclab.simulate import Component, Model

    class Unit(Component):
        inlet = Component.Input()
        second = Component.Input()
        signal = Component.Output()

        def calculate(self):
            self.signal = 1.0

    model = Model()
    model.a = Unit()
    model.b = Unit()
    model.c = Unit()
    model.connect(model.a.signal, model.b.inlet)
    model.connect(model.b.signal, model.a.inlet)
    model.add_network_graph(show_tab=False)
    # A second b -> a input reverses the preferred tear after the preview.
    model.connect(model.b.signal, model.a.second)
    model.connect(model.c.signal, model.c.inlet)
    model.step()
    analysis = model._network_analysis
    assert model._components == [model.b, model.a, model.c]
    assert analysis["back_edges"] == {(model.a, model.b), (model.c, model.c)}
    first, second = analysis["plans"]
    assert first["components"] == (model.a, model.b)
    assert first["back_edges"] == ((model.a, model.b),)
    assert second["components"] == (model.c,)
    assert second["has_cycle"] and second["mode"] == "coupled"
    model.step()
    assert model._network_analysis is analysis
    assert tuple(model._components) == analysis["execution"].order
