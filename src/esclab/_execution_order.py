"""Static component ordering for successive substitution. No solver dependencies."""

from collections import Counter
from dataclasses import dataclass
from heapq import heappop, heappush


@dataclass(frozen=True)
class ExecutionPlan:
    order: tuple
    sccs: tuple   # Components within each group are in execution order.
    backward_pairs: tuple
    backward_signals: int
    greedy_choices: int
    tied_choices: int


def _tarjan(adjacency):
    """Iterative DFS. Reverse SCC emission gives upstream groups first."""
    size = len(adjacency)
    index = [-1] * size
    low = [0] * size
    active = [False] * size
    stack = []
    frames = []
    groups = []
    serial = 0

    def discover(v):
        nonlocal serial
        index[v] = low[v] = serial
        serial += 1
        stack.append(v)
        active[v] = True
        frames.append((v, iter(adjacency[v])))

    # Visit later registrations first so isolated nodes keep registration order.
    for root in reversed(range(size)):
        if index[root] != -1:
            continue
        discover(root)
        while frames:
            v, children = frames[-1]
            child = next(children, None)
            if child is not None:
                if index[child] == -1:
                    discover(child)
                elif active[child]:
                    low[v] = min(low[v], index[child])
                continue

            frames.pop()
            if frames:
                parent = frames[-1][0]
                low[parent] = min(low[parent], low[v])
            if low[v] == index[v]:
                group = []
                while True:
                    u = stack.pop()
                    active[u] = False
                    group.append(u)
                    if u == v:
                        break
                groups.append(group)
    return reversed(groups)


def _eades(group, adjacency, weighted):
    """Eades, Lin and Smyth (1993), with optional connection multiplicities.

    Strip sinks to the right and sources to the left. When cycles remain,
    maximize outgoing minus incoming weight, breaking ties by registration.
    Scan remaining scores only for those greedy choices.
    """
    remaining = dict.fromkeys(sorted(group))
    incoming = {v: {} for v in group}
    outgoing = {v: {} for v in group}
    for u in group:
        for v, count in adjacency[u].items():
            if v in remaining and v != u:  # Self-loops are unavoidable tears.
                outgoing[u][v] = incoming[v][u] = count if weighted else 1

    score = {u: sum(outgoing[u].values()) - sum(incoming[u].values()) for u in group}
    # A nontrivial SCC initially has no sources or sinks. Queue each transition
    # to zero degree once. An isolated vertex may end up in both heaps.
    sources, sinks = [], []
    left, right = [], []
    choices = ties = 0

    def remove(u):
        del remaining[u]
        for v, weight in outgoing[u].items():
            del incoming[v][u]
            score[v] += weight
            if not incoming[v]:
                heappush(sources, v)
        for v, weight in incoming[u].items():
            del outgoing[v][u]
            score[v] -= weight
            if not outgoing[v]:
                heappush(sinks, v)

    while remaining:
        for heap, side in ((sinks, right), (sources, left)):
            while heap:
                u = heappop(heap)
                if u in remaining:
                    side.append(u)
                    remove(u)
        if remaining:
            u = max(remaining, key=score.__getitem__)
            choices += 1
            ties += any(v != u and score[v] == score[u] for v in remaining)
            left.append(u)
            remove(u)

    return left + right[::-1], choices, ties


def plan_execution(components, connections, *, weighted=True):
    """Order registered components given one (source, destination) pair per input.

    Nodes must be distinct and hashable. The result depends on registration
    order and the connection multiset only. Count actual signals in diagnostics
    even when using unit weights for the greedy choices.
    """
    nodes = tuple(components)
    rank = {node: i for i, node in enumerate(nodes)}
    if len(rank) != len(nodes):
        raise ValueError("Duplicate component registration")
    counts = [Counter() for _ in nodes]
    for src, dst in connections:
        if src not in rank or dst not in rank:
            raise ValueError("Unregistered connection endpoint")
        counts[rank[src]][rank[dst]] += 1
    adjacency = [dict(sorted(row.items(), reverse=True)) for row in counts]

    groups = []
    choices = ties = 0
    for group in _tarjan(adjacency):
        if len(group) > 1:
            group, n, t = _eades(group, adjacency, weighted)
            choices += n
            ties += t
        groups.append(tuple(nodes[i] for i in group))

    order = tuple(node for group in groups for node in group)
    position = {node: i for i, node in enumerate(order)}
    backward = []
    signals = 0
    for i, row in enumerate(adjacency):
        for j, count in row.items():
            if position[nodes[i]] >= position[nodes[j]]:
                backward.append((nodes[i], nodes[j]))
                signals += count
    return ExecutionPlan(order, tuple(groups), tuple(backward), signals, choices, ties)
