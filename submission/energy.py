"""Exercise energy cancellation on a torus, including an actual deleted seam."""

from itertools import combinations_with_replacement, product
import numpy as np

sites = list(product(range(4), repeat=2))


def dist(x, y):
    return sum(min(abs(i - j), 4 - abs(i - j)) for i, j in zip(sites[x], sites[y]))


edges = [(x, y) for x in range(16) for y in range(x) if dist(x, y) == 1]
basis = list(combinations_with_replacement(range(16), 2))
n = np.array([[s.count(i) for i in range(16)] for s in basis])
V = np.diag((n * (n - 1)).sum(axis=1) / 2)
a = 40
h = []
for x, y in edges:
    delta = np.eye(16, dtype=int)[x] - np.eye(16, dtype=int)[y]
    u, v = np.where(np.all(n[:, None, :] - n[None, :, :] == delta, axis=2))
    term = np.zeros_like(V)
    term[u, v] = -np.sqrt(n[u, x] * n[v, y])
    h.append(term + term.T)
H = V + sum(h)
G = V + sum(t for e, t in zip(edges, h) if 0 not in e)


def comm(A, B):
    return A @ B - B @ A


stats = []
for scale in [2, 8, 32, 128]:
    w = np.exp(-np.array([dist(0, x) for x in range(16)]) / scale)
    D = np.diag((a * a + n * (n - 1) / 2) @ w)
    K = sum((w[x] + w[y]) / 2 * t for (x, y), t in zip(edges, h))
    E = D + K
    # Uniform weights give exact cancellation only with the hopping term.
    assert np.max(np.abs(comm(H, V))) > 0.5
    assert np.allclose(comm(H, V + sum(h)), 0)
    for m in (1, 2, 4, 8):
        u = np.linalg.matrix_power(E, m)
        v = np.linalg.matrix_power(D, m)
        assert np.allclose(
            comm(H, u),
            sum(
                np.linalg.matrix_power(E, j)
                @ comm(H, E)
                @ np.linalg.matrix_power(E, m - 1 - j)
                for j in range(m)
            ),
            rtol=1e-7,
            atol=1e-7 * np.max(abs(comm(H, u))),
        )
        assert (
            np.linalg.norm(u / v.diagonal()[None, :] - np.eye(len(basis)), ord=np.inf)
            < 0.05
        )
    stats.append([np.linalg.norm(comm(x, E), ord=np.inf) for x in [H, G]])

# The full commutator decays with increasing scale, but the cut one does not.
assert stats[-1][0] < stats[0][0] / 20
assert stats[-1][1] > stats[-1][0] * 10
print(len(edges), "edges;", len(basis), "states; tested 16 power comparisons")
print("full and cut commutator row norms at scales 2 and 128:")
for row in [stats[0], stats[-1]]:
    print(*(round(x, 7) for x in row))
