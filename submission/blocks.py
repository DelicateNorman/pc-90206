"""Contract marked neighborhoods; compare with distances in the original graph."""

from itertools import combinations, product
from collections import deque

points = set(product(range(12), range(4)))
edges = [
    (p, (p[0] + dx, p[1] + dy))
    for p in points
    for dx, dy in [(1, 0), (0, 1)]
    if (p[0] + dx, p[1] + dy) in points
]
adj = {x: set() for x in points}
for x, y in edges:
    adj[x].add(y)
    adj[y].add(x)


def metric(marked, expand=True):
    region = set(marked)
    if expand:
        for v in marked:
            region.update(adj[v])
    # BFS with cost zero exactly when both endpoints are in the same marked region component.
    d = {v: int(v[0] != 0) * 1000 for v in points}
    queue = deque(v for v in points if v[0] == 0)
    while queue:
        x = queue.popleft()
        for y in adj[x]:
            cost = int(x not in region or y not in region)
            if d[x] + cost < d[y]:
                d[y] = d[x] + cost
                if cost:
                    queue.append(y)
                else:
                    queue.appendleft(y)
    leak = any(
        (x in marked or y in marked) and not (x in region and y in region)
        for x, y in edges
    )
    return min(d[v] for v in points if v[0] == 11), leak


cases = wrong = 0
for size in range(3):
    for S in combinations(sorted(points), size):
        length, leak = metric(S)
        assert not leak and length + 5 * size >= 11
        wrong += metric(S, False)[1]
        cases += 1
assert wrong == cases - 1
print("patterns:", cases, "unbuffered high-edge failures:", wrong)
