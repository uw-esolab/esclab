"""Experimental sequential tearing. No solver state or time iteration here.

Gundersen and Hertzberg's ratio rule and Lien and Hertzberg's cycle rule
as described in equations (1) and (2) of doi:10.4173/mic.1990.1.2.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction

from ._execution_order import _tarjan


@dataclass(frozen=True)
class TearStep:
    size: int
    component: object
    side: str
    child_sizes: tuple


@dataclass(frozen=True)
class TearPlan:
    order: tuple
    steps: tuple


def _partition(graph, members):
    """Topological SCCs of the induced graph in original registration indices."""
    nodes = sorted(members)
    local = {v: i for i, v in enumerate(nodes)}
    adj = [[local[w] for w in graph[v] if w in local] for v in nodes]
    return [tuple(nodes[i] for i in part) for part in _tarjan(adj)]


def _cycle_counts(graph, active):
    """Exact elementary cycles per node, excluding self-loops and parallel copies.

    Experimental, potentially exponential. Partition cycles into those visiting
    a separator and those wholly inside a remaining SCC. For the former count
    simple paths inside each SCC, reusing suffix counts across boundaries.
    This avoids forming the Cartesian product of paths in independent groups.
    """
    result = Counter()
    pending = [active]
    while pending:
        members = pending.pop()
        # Pick a separator for counting only. It need not be the tear node.
        def split(v):
            children = _partition(graph, members - {v})
            return max(map(len, children)), v, children

        _, root, children = min(map(split, members))
        pending.extend(set(group) for group in children if len(group) > 1)
        # Each suffix table maps node -> # returning paths containing that node.
        # Every such path ends at root, so table[root] gives its total count.
        suffix = {root: Counter({root: 1})}
        for group in reversed(children):
            local = set(group)
            entries = {v for u in members - local for v in graph[u] if v in local}
            for entry in entries:
                counts = Counter()
                path = {entry}
                stack = [iter(graph[entry])]
                trail = [entry]
                while stack:
                    v = next(stack[-1], None)
                    if v is None:
                        stack.pop()
                        path.remove(trail.pop())
                    elif v in local:
                        if v not in path:
                            path.add(v)
                            trail.append(v)
                            stack.append(iter(graph[v]))
                    elif v in members:
                        rest = suffix[v]
                        counts.update(rest)
                        for u in path:
                            counts[u] += rest[root]
                suffix[entry] = counts
        for v in graph[root]:
            if v in members and v != root:
                result.update(suffix[v])
    return result


def plan_tearing(components, connections, *, weighted=True, criterion="ratio"):
    """Tear one node at a time and keep each resulting SCC contiguous.

    Pass one pair per connected input. Equal scores favor earlier registration.
    Cutting inputs puts a node first, cutting outputs puts it last. Self-loops
    are necessarily backward and have no bearing on the order.

    The ratio rule uses the weighted out-degree divided by in-degree.
    The optional cycles rule counts elementary cycles per unit of tear
    weight. It is intended for offline comparison and may be exponential.
    """
    if criterion not in ("ratio", "cycles"):
        raise ValueError("Unknown tear criterion")
    nodes = tuple(components)
    rank = {v: i for i, v in enumerate(nodes)}
    if len(rank) != len(nodes):
        raise ValueError("Duplicate component registration")
    edges = Counter()
    for src, dst in connections:
        if src not in rank or dst not in rank:
            raise ValueError("Unregistered connection endpoint")
        a, b = rank[src], rank[dst]
        if a != b:
            edges[a, b] += 1
    graph = [{} for _ in nodes]
    for (a, b), weight in sorted(edges.items()):
        graph[a][b] = weight if weighted else 1

    order, steps = [], []
    pending = list(reversed(_partition(graph, range(len(nodes)))))
    while pending:
        part = pending.pop()
        if len(part) == 1:
            order.append(nodes[part[0]])
            continue
        active = set(part)
        incoming, outgoing = Counter(), Counter()
        for a in part:
            for b, weight in graph[a].items():
                if b in active:
                    incoming[b] += weight
                    outgoing[a] += weight
        if criterion == "ratio":
            scores = {v: Fraction(outgoing[v], incoming[v]) for v in part}
        else:
            loops = _cycle_counts(graph, active)
            scores = {v: Fraction(loops[v], min(incoming[v], outgoing[v])) for v in part}
        pivot = max(part, key=lambda v: (scores[v], -v))
        first = criterion == "ratio" or outgoing[pivot] > incoming[pivot]
        children = _partition(graph, active - {pivot})
        steps.append(TearStep(len(part), nodes[pivot], "in" if first else "out",
                              tuple(map(len, children))))
        children.insert(0 if first else len(children), (pivot,))
        pending.extend(reversed(children))
    return TearPlan(tuple(order), tuple(steps))
