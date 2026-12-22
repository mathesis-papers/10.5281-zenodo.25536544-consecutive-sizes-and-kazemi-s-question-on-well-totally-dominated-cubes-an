"""Run with python3 check.py to test the cube constructions using integer bit sets."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt
from operator import xor
from functools import reduce

def minimal(neighborhoods, selected):
    private = 0
    for neighbors in neighborhoods:
        hits = neighbors & selected
        if not hits:
            return False
        if hits & (hits - 1) == 0:
            private |= hits
    return private == selected

def kernel(m, r, parity):
    columns = list(range(1, 1 << r))
    columns.extend([1] * (m - len(columns)))
    result = 0
    for x in range(1 << m):
        syndrome = reduce(xor, (h for j, h in enumerate(columns) if x & (1 << j)), 0)
        if not syndrome:
            bit = parity ^ (bin(x).count("1") % 2)
            result |= 1 << (2*x + bit)
    return result

for d in range(1, 13):
    vertices = range(1 << d)
    neighbors = [sum(1 << (x ^ (1 << j)) for j in range(d)) for x in vertices]
    if d <= 4:
        counts = Counter(bin(s).count("1") for s in range(1 << len(vertices))
                         if minimal(neighbors, s))
        print("All subsets", d, sorted(counts.items()))
        if d <= 3 and set(counts) != [{2}, {2}, {4}][d-1]:
            raise ValueError(d)
    k = d.bit_length() - 1
    sizes = set()
    for r, s in combinations_with_replacement(range(1, k+1), 2):
        selected = kernel(d-1, r, 0) | kernel(d-1, s, 1)
        size = bin(selected).count("1")
        if size != (1 << (d-1-r)) + (1 << (d-1-s)) or not minimal(neighbors, selected):
            raise ValueError((d, r, s))
        sizes.add(size)
    if len(sizes) != k*(k+1)//2:
        raise ValueError(d)
    if d >= 2:
        print("Constructed sizes", d, sorted(sizes))


def parity(x):
    return bin(x).count("1") % 2


def closed(n, x):
    return {x} | {x ^ (1 << i) for i in range(n)}


def face_sets(h):
    face = range(1 << (h - 2))
    extra = [x for x in face if parity(x) and x & 1]
    for j in range(len(extra) + 1):
        odd = {x for x in face if parity(x) and not x & 1} | set(extra[:j])
        even = {x for x in range(1 << h) if not parity(x)}
        for x in odd:
            even -= closed(h, x)
        yield odd | even


def check_independent(n, selected):
    if any(len(closed(n, x) & selected) != 1 for x in selected):
        raise ValueError("adjacent members")
    if any(not (closed(n, x) & selected) for x in range(1 << n)):
        raise ValueError("undominated vertex")


for h in range(4, 11):
    sizes = []
    for subset in face_sets(h):
        check_independent(h, subset)
        sizes.append(len(subset))
    if sizes != list(range(5 << (h-4), (4 << (h-4))-1, -1)):
        raise ValueError(h)
    print("Face sizes", h, min(sizes), max(sizes))

for h, c in [(4, 4), (5, 6), (7, 4), (8, 4)]:
    n = h + c
    guards = set()
    for i in range(c):
        edge = (1 << i) | (1 << ((i+1) % c))
        guards.update((edge << h) | x for x in range(1 << h) if parity(x) == i % 2)
    rest = set(range(1 << n)) - set(range(1 << h))
    for x in guards:
        rest -= closed(n, x)
    if any(bin(x >> h).count("1") < 2 for x in rest):
        raise ValueError("face not isolated")
    outside = set(guards)
    for x in sorted(rest):
        if not closed(n, x) & outside:
            outside.add(x)
    for subset in face_sets(h):
        check_independent(n, subset | outside)
    print("Isolated face", h, "in dimension", n, "remaining vertices", len(rest))


# Sharp degree bound for all labelled simple graphs of order 0 through 6.
for order in range(7):
    edges = list(combinations(range(order), 2))
    for mask in range(1 << len(edges)):
        rows = [1 << x for x in range(order)]
        for i, (u, v) in enumerate(edges):
            if mask & (1 << i):
                rows[u] |= 1 << v
                rows[v] |= 1 << u
        bound = max([2] + [bin(row).count("1") - 1 for row in rows])
        sizes = sorted({bin(s).count("1") for s in range(1 << order)
                        if minimal(rows, s)})
        if any(b-a >= bound for a, b in zip(sizes, sizes[1:])):
            raise ValueError((order, mask, sizes))
    print("Graph order and count", order, 1 << len(edges))


def overlap(k):
    return k-1 + comb(k, 2)


def groups(b):
    k = 1
    while overlap(k+1) <= b-4:
        k += 1
    a = b-overlap(k)
    return [k] + [3]*(a % 2) + [2]*((a-5*(a % 2))//2)


for n in range(40, 501):
    # Greedy packing bound at the maximum deficit.
    qmax = (64*n**3+4+n-2)//(n-1)
    forbidden = 1 + comb(n-2, 2) + comb(n-2, 4)
    if qmax*forbidden >= (1 << (n-3)):
        raise ValueError(n)
    for b in range(4, n+3):
        ks = groups(b)
        if (sum(ks) > isqrt(36*n) or max(ks) > n-2
                or sum(map(overlap, ks)) != b):
            raise ValueError((n, b))
print("All overlap remainders and packing bounds in dimensions 40 through 500")

# Construct the actual odd vertices at the smallest permitted deficit
# for each remainder. Disjoint six-bit blocks give separated centers.
for n in (40, 64, 100):
    lower = isqrt(36*n**3-1)+1
    for b in range(4, n+3):
        q = (lower+b+n-2)//(n-1)
        t = q*(n-1)-b
        ks = groups(b)
        ks += [1]*(q-sum(ks))
        centers = [sum(63 << (6*j) for j in range((n-2)//6) if i & (1 << j))
                   for i in range(len(ks))]
        if len(ks) > 2**((n-2)//6):
            raise ValueError("too few centers")
        xset = {z ^ (1 << j) for z, k in zip(centers, ks) for j in range(k)}
        even_neighbors = {x ^ (1 << j) for x in xset for j in range(n)}
        if (len(xset) != q or len(even_neighbors)-q != t
                or any(not parity(x) or x >> (n-2) for x in xset)):
            raise ValueError((n, b, t))
    print("Neighborhood unions", n, n-1, "remainders")

