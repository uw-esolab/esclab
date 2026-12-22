"""Static component ordering for successive substitution. No solver dependencies."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction


@dataclass(frozen=True)
class ExecutionPlan:
    order: tuple
    sccs: tuple   # Components within each group are in execution order.
    backward_pairs: tuple
    backward_signals: int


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


def _order_group(group, graph):
    """Apply the Gundersen-Hertzberg rule until no cyclic subgroup remains.

    See Lien & Hertzberg (1990), equation 1, doi:10.4173/mic.1990.1.2.
    Each tear puts one component first within its current SCC. Work on an
    explicit stack so neither long chains nor nested tears require recursion.
    """
    pending = [group]
    while pending:
        part = pending.pop()
        if len(part) == 1:
            yield part[0]
            continue

        active = set(part)
        incoming = Counter()
        outgoing = Counter()
        for src in part:
            for dst, weight in graph[src].items():
                if dst in active:
                    incoming[dst] += weight
                    outgoing[src] += weight

        # Every member has an internal predecessor. Compare exact ratios,
        # breaking ties in favor of the earliest registered component.
        pivot = max(part, key=lambda v: (Fraction(outgoing[v], incoming[v]), -v))
        yield pivot

        # Recompute SCCs on the remainder, preserving registration indices
        # for traversal and keeping each newly discovered subgroup together.
        remaining = sorted(active - {pivot})
        local = {node: i for i, node in enumerate(remaining)}
        adjacency = [[local[w] for w in graph[v] if w in local] for v in remaining]
        children = [[remaining[i] for i in child] for child in _tarjan(adjacency)]
        pending.extend(reversed(children))


def plan_execution(components, connections):
    """Build a static order from one (source, destination) pair per input.

    Parallel inputs contribute individually. Self-loops always read an older
    value, so include them in feedback diagnostics but omit them from ranking.
    """
    nodes = tuple(components)
    rank = {node: i for i, node in enumerate(nodes)}
    if len(rank) != len(nodes):
        raise ValueError("Duplicate component registration")
    counts = Counter()
    for src, dst in connections:
        if src not in rank or dst not in rank:
            raise ValueError("Unregistered connection endpoint")
        counts[rank[src], rank[dst]] += 1

    edges = sorted(counts.items())
    graph = [{} for _ in nodes]
    for (i, j), weight in edges:
        if i != j:
            graph[i][j] = weight

    groups = tuple(tuple(nodes[i] for i in _order_group(group, graph))
                   for group in _tarjan(graph))
    order = tuple(node for group in groups for node in group)
    position = {node: i for i, node in enumerate(order)}
    backward = []
    signals = 0
    for (i, j), weight in edges:
        if position[nodes[i]] >= position[nodes[j]]:
            backward.append((nodes[i], nodes[j]))
            signals += weight
    return ExecutionPlan(order, groups, tuple(backward), signals)
