"""Compare (12) with direct commutator powers in a nonorthogonal monomial basis."""

from itertools import combinations_with_replacement
from math import comb

import numpy as np

# Two bosons on a path of seven sites. No square roots: creation multiplies
# by a variable and annihilation differentiates. Write the formal time as it.
basis = list(combinations_with_replacement(range(7), 2))
d = len(basis)
terms = []
for x in range(7):
    terms.append(np.diag([int(s == (x, x)) for s in basis]).astype(object))
for x in range(6):
    h = np.zeros((d, d), dtype=object)
    for j, s in enumerate(basis):
        for y, z in [(x, x + 1), (x + 1, x)]:
            if y not in s:
                continue
            t = list(s)
            t.remove(y)
            t.append(z)
            h[basis.index(tuple(sorted(t))), j] -= s.count(y)
    terms.append(h)

zero = np.zeros((d, d), dtype=object)
H = sum(terms)
edge = terms[7 + 3]
G = H - edge
W = sum(terms[2:6]) + terms[7 + 2] + terms[7 + 4]
f = terms[7 + 1] + terms[7 + 5]
probe = np.diag([(-1) ** s.count(0) for s in basis]).astype(object)


def ad(a, b):
    return a @ b - b @ a


def powers(h, x, n):
    p = [x]
    for _ in range(n):
        p.append(ad(h, p[-1]))
    return p


limit = 10
full = powers(H, probe, limit)
cut = powers(G, probe, limit)
inner = [ad(f, x) for x in powers(-W, edge, limit)]


def integrate(wrong):
    # Split the unit simplex into durations 1-s, s-u, u. Powers of u
    # come from both the outer G and the inner -W.
    by_u = []
    for k in range(limit - 1):
        row = [zero] * (limit - 1 - k)
        for b in range(limit - 1 - k):
            for c in range(k + 1):
                r = ad(inner[k - c], cut[b])
                for _ in range(c):
                    r = ad(G, r)
                row[b] = row[b] + (1 if wrong else comb(k, c)) * r
        by_u.append(row)
    ans = [zero, zero]
    for n in range(2, limit + 1):
        v = zero
        for q in range(n - 1):
            v = ad(H, v) - sum(by_u[j][q - j] for j in range(q + 1))
        ans.append(v)
    return [j for j, x in enumerate(ans) if not np.array_equal(x, full[j] - cut[j])]


assert not integrate(False)
bad = integrate(True)
assert bad
print("double integral vs direct powers: orders 0 through", limit, "matched")
print("dropping shared-duration binomial rejected at orders", bad)
