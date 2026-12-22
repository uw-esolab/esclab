"""Checks for the isolated sequential tearing experiment."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import runpy
from random import Random

import numpy as np
import pytest

from esclab._tearing import _cycle_counts, plan_tearing


def test_empty_isolated_and_invalid_inputs():
    assert plan_tearing([], []).order == ()
    assert plan_tearing("abc", ["aa", "cc"]).order == tuple("abc")
    with pytest.raises(ValueError, match="Duplicate"):
        plan_tearing("aa", [])
    with pytest.raises(ValueError, match="endpoint"):
        plan_tearing("ab", ["bc"])
    with pytest.raises(ValueError, match="criterion"):
        plan_tearing("ab", [], criterion="unknown")


def test_weighted_ratio_recomputes_on_child_scc():
    # First tear d->a. Then b,c is still cyclic. External signals must not
    # influence either selection, and the registration tie-break is stable.
    edges = ["xa"] * 10 + ["ab", "bc", "cb", "cd", "da"] + ["ab"] * 3 + ["cy"] * 20
    plan = plan_tearing("xyabcd", edges)
    assert plan.order == tuple("xabcdy")
    assert [(s.component, s.size, s.child_sizes) for s in plan.steps] == [
        ("a", 4, (2, 1)), ("b", 2, (1,))]
    assert plan.steps[0].side == "in"
    assert plan_tearing("xyabcd", edges, weighted=False).steps[0].component == "c"


def test_cycle_score_can_place_pivot_last():
    # Two cycles share c->a; c has two incoming arcs but one outgoing.
    edges = ["ab", "bc", "ad", "dc", "ca"]
    plan = plan_tearing("cabd", edges, criterion="cycles")
    assert plan.steps[0].component == "c"
    assert plan.steps[0].side == "out"
    assert plan.order[0] == "a" and plan.order[-1] == "c"
    assert len(plan.steps) == 1


def test_cycle_counts_match_independent_permutation_enumeration():
    rng = Random(42)
    for n in range(2, 8):
        for _ in range(8):
            graph = [{(i + 1) % n: 1} for i in range(n)]
            for a, b in permutations(range(n), 2):
                if rng.random() < 0.25:
                    graph[a][b] = 3  # a parallel bundle still forms one edge
            expected = Counter()
            for length in range(2, n + 1):
                for seq in permutations(range(n), length):
                    if seq[0] == min(seq) and all(seq[i] in graph[seq[i-1]] for i in range(length)):
                        expected.update(seq)
            assert _cycle_counts(graph, set(range(n))) == expected


@pytest.mark.parametrize("rule", ["ratio", "cycles"])
@pytest.mark.parametrize("weighted", [True, False])
def test_cyclic_groups_are_contiguous_and_keep_external_precedence(rule, weighted):
    nodes = [object() for _ in range(9)]
    pairs = [(0, 1), (1, 2), (2, 0), (2, 1), (0, 1), (2, 3), (3, 4),
             (4, 3), (5, 6), (6, 7), (7, 5), (4, 8), (7, 8)]
    edges = [(nodes[a], nodes[b]) for a, b in pairs]
    plan = plan_tearing(nodes, edges, criterion=rule, weighted=weighted)
    assert plan == plan_tearing(nodes, reversed(edges), criterion=rule, weighted=weighted)
    assert len(plan.order) == len(nodes) and set(plan.order) == set(nodes)
    pos = [plan.order.index(v) for v in nodes]
    for group in (pos[:3], pos[3:5], pos[5:8]):
        assert max(group) - min(group) == len(group) - 1
    assert max(pos[:3]) < min(pos[3:5])
    assert pos[8] == 8


@pytest.mark.parametrize("example", ["sample_circuit", "sample_circuit_secsub",
                                     "sample_circuit_tee", "sample_circuit_hilopass"])
def test_ratio_circuit_histories(example, monkeypatch):
    """Vary only ordinary call order. Keep equation row assembly identical."""
    from esclab.simulate import Model

    path = Path(__file__).resolve().parents[1] / "src" / "esclab" / "models" / (example + ".py")
    for method in ("add_plotter", "add_network_graph", "add_plotter_simstats", "wait_for_plots"):
        monkeypatch.setattr(Model, method, lambda *args, **kwargs: None)
    original = Model._compute_execution_order

    def run(use_ratio):
        def arrange(model):
            model.settings.quiet = True
            model.settings.print_messages = False
            for plan in model._network_analysis["plans"]:
                members = set(plan["components"])
                plan["components"] = tuple(c for c in model._components if c in members)
            if use_ratio:
                pairs = ((a, b) for a, b, *_ in model._network_analysis["edges"])
                model._components = list(plan_tearing(model._components, pairs).order)
            else:
                original(model)

        monkeypatch.setattr(Model, "_compute_execution_order", arrange)
        return runpy.run_path(str(path))["model"].historian

    baseline = run(False)
    candidate = run(True)
    assert baseline.keys() == candidate.keys()
    for key in baseline:
        if key != "iterations":
            np.testing.assert_allclose(candidate[key], baseline[key], rtol=1e-10, atol=1e-10,
                                       equal_nan=False, err_msg=key)
