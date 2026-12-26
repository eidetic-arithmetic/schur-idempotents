"""Enumerate the short column graphs surviving the forbidden submasks.

The generators work with unmarked graphs. Exact comparisons for the
possible marks are in fork-finite.py.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import warnings

import networkx as nx

ARM_PATTERNS = ((1, 2, 5), (2, 2, 3), (1, 3, 3))


@cache
def branches(depth):
    if depth == 0:
        return ((),)
    available = branches(depth-1)
    return ((), *((child,) for child in available),
            *combinations_with_replacement(sorted(available), 2))


def tree_graph(code):
    adjacency, edges = [], []

    def add(children):
        i = len(adjacency)
        adjacency.append([])
        for child in children:
            j = add(child)
            adjacency[i].append(j)
            adjacency[j].append(i)
            edges.append((i, j))
        return i

    add(code)
    return adjacency, edges


def rooted(adjacency, head, previous):
    return tuple(sorted(rooted(adjacency, j, head) for j in adjacency[head] if j != previous))


def arm_depths(adjacency, i):
    def depth(j, parent):
        return 1+max((depth(k, j) for k in adjacency[j] if k != parent), default=0)

    return tuple(sorted(depth(j, i) for j in adjacency[i]))


def tree_candidates():
    """Every subcubic tree of diameter at most eight has a depth-four center."""
    available = sorted(branches(3))
    codes = {((), (), (), ())}
    for number in range(1, 4):
        for code in combinations_with_replacement(available, number):
            adjacency, _ = tree_graph(code)
            depths = [arm_depths(adjacency, i) for i in range(len(adjacency))]
            if max(map(max, depths)) > 8:
                continue
            if any(len(d) == 3 and any(all(a <= b for a, b in zip(pattern, d, strict=True))
                                       for pattern in ARM_PATTERNS) for d in depths):
                continue
            codes.add(min(rooted(adjacency, i, None) for i in range(len(adjacency))))
    for code in sorted(codes):
        yield tree_graph(code)[1]


def neighbours(edges):
    adjacency = [[] for _ in range(1+max(max(edge) for edge in edges))]
    for i, j in edges:
        adjacency[i].append(j)
        adjacency[j].append(i)
    return adjacency


def square_extensions():
    allowed = branches(2)
    ports = set(range(4))
    base = [(j, (j+1) % 4) for j in range(4)]
    for count in range(1, 5):
        for principal in combinations(range(4), count):
            secondary = sorted(ports-set(principal))
            for codes in product(allowed, repeat=count):
                edges = list(base)
                start = 4
                for port, code in zip(principal, codes, strict=True):
                    adjacency, inside = tree_graph(code)
                    edges.append((port, start))
                    edges.extend((start+i, start+j) for i, j in inside)
                    start += len(adjacency)
                adjacency = neighbours(edges)

                def fill(j):
                    if j == len(secondary):
                        yield tuple(edges)
                        return
                    port = secondary[j]
                    yield from fill(j+1)
                    for vertex in range(4, start):
                        if len(adjacency[vertex]) >= 3:
                            continue
                        if any(w in adjacency[port] for w in adjacency[vertex]):
                            continue
                        adjacency[vertex].append(port)
                        adjacency[port].append(vertex)
                        edges.append((port, vertex))
                        yield from fill(j+1)
                        edges.pop()
                        adjacency[port].pop()
                        adjacency[vertex].pop()

                yield from fill(0)


def hexagon_extensions():
    base = [(j, (j+1) % 6) for j in range(6)]
    for count in range(1, 7):
        for marks in combinations(range(6), count):
            yield base+[(j, 6+i) for i, j in enumerate(marks)]


def allowed_graph(adjacency):
    n = len(adjacency)
    for v in range(n):
        reached, frontier = {v}, {v}
        for _ in range(8):
            frontier = {w for u in frontier for w in adjacency[u]}-reached
            reached.update(frontier)
            if not frontier:
                break
        if len(reached) < n:
            return False

    @cache
    def paths(v, length, seen):
        if length == 0:
            return (seen,)
        return tuple(end for w in adjacency[v] if not (seen & (1 << w))
                     for end in paths(w, length-1, seen | (1 << w)))

    for v, linked in enumerate(adjacency):
        head = 1 << v
        if len(linked) == 3:
            for a, b, c in ARM_PATTERNS:
                if any(x & y == head and (x | y) & z == head
                       for x in paths(v, a, head) for y in paths(v, b, head)
                       for z in paths(v, c, head)):
                    return False

        def cycles(w, seen, length):
            if length > 15:
                return True
            for x in adjacency[w]:
                if x == v:
                    if length >= 3 and length % 2:
                        return False
                    if length == 4 and paths(v, 4, seen):
                        return False
                elif x > v and not (seen & (1 << x)):
                    if not cycles(x, seen | (1 << x), length+1):
                        return False
            return True

        if not cycles(v, head, 1):
            return False
    return True


def graph_key(graph):
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='The hashes produced for graphs')
        return nx.weisfeiler_lehman_graph_hash(graph, iterations=3)


def cycle_candidates():
    """Short non-pure cyclic graphs anchored at a shortest cycle."""
    seen = defaultdict(list)
    for extensions in (square_extensions(), hexagon_extensions()):
        for edges in extensions:
            if not allowed_graph(neighbours(edges)):
                continue
            graph = nx.Graph(edges)
            bucket = seen[graph_key(graph)]
            if any(nx.is_isomorphic(graph, old) for old in bucket):
                continue
            bucket.append(graph)
            yield edges
