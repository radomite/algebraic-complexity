"""Check matchings matrices and signed and unsigned loop contractions."""

from functools import cache
from itertools import permutations, product
from math import comb, prod


def pairings(sites):
    if not sites:
        yield ()
        return
    first = sites[0]
    for i in range(1, len(sites)):
        for suffix in pairings(sites[1:i] + sites[i + 1:]):
            yield ((first, sites[i]), *suffix)


def mates(pairs):
    table = [None] * (2 * len(pairs))
    for x, y in pairs:
        table[x], table[y] = y, x
    return table


def connected(left, right):
    pos = 0
    pairs = 0
    while True:
        pos = right[left[pos]]
        pairs += 1
        if pos == 0:
            return 2 * pairs == len(left)


def exact_rank_three(tables):
    # Each integer bit plane holds the positions with coefficient one or two.
    pivots = {}
    mask = (1 << len(tables)) - 1
    for left in tables:
        ones = sum(1 << i for i, right in enumerate(tables) if connected(left, right))
        twos = 0
        while ones | twos:
            index = (ones | twos) & -(ones | twos)
            if twos & index:
                ones, twos = twos, ones
            if index not in pivots:
                pivots[index] = (twos, ones)
                break
            a, b = pivots[index]
            zero = mask ^ (ones | twos)
            other_zero = mask ^ (a | b)
            ones, twos = ((ones & other_zero) | (a & zero) | (twos & b),
                          (twos & other_zero) | (b & zero) | (ones & a))
    return len(pivots)


def form(super_colors, inverse=False):
    if not super_colors:
        return [(i, i, 1) for i in range(3)]
    sign = -1 if inverse else 1
    return [(0, 0, 1), (1, 1, 1), (2, 3, sign), (3, 2, -sign)]


def diagram(pairs, super_colors, inverse):
    order = [pos for edge in pairs for pos in edge]
    result = {}
    for selected in product(form(super_colors, inverse), repeat=len(pairs)):
        values = [color for x, y, _ in selected for color in (x, y)]
        result_index = [0] * len(order)
        for pos, color in zip(order, values):
            result_index[pos] = color
        if result_index[0] != 0:
            continue
        odd = [p for p, color in zip(order, values) if super_colors and color >= 2]
        inversions = sum(a > b for i, a in enumerate(odd) for b in odd[i + 1:])
        result[tuple(result_index)] = (-1)**inversions * prod(coeff for _, _, coeff in selected)
    return result


def check_diagrams(size):
    diagrams = list(pairings(tuple(range(size))))
    mates_list = [mates(p) for p in diagrams]
    for super_colors in (False, True):
        cups = [diagram(p, super_colors, True) for p in diagrams]
        caps = [diagram(p, super_colors, False) for p in diagrams]
        for i, cap in enumerate(caps):
            for j, cup in enumerate(cups):
                val = sum(v * cup.get(word, 0) for word, v in cap.items())
                if not super_colors:
                    val %= 3
                assert val == connected(mates_list[i], mates_list[j])
    return 2 * len(diagrams)**2


def path_at_edge(n, weights, edge, super_colors):
    """Process a two-port edge operator with Koszul signs on the actual bag slots."""
    empty, done = -1, -2
    initial = [empty] * n
    a, b = edge
    initial[a] = initial[b] = 0
    entries = {tuple(initial): 1}
    gram = {(i, j): x for i, j, x in form(super_colors)}
    for (a, b), weight in weights.items():
        if (a, b) == edge:
            continue
        updated = entries.copy()
        for state, coeff in entries.items():
            x, y = state[a], state[b]
            if done in (x, y):
                continue
            if x == empty and y == empty:
                moves = form(super_colors, inverse=True)
            elif x == empty:
                moves = [(y, done, 1)]
            elif y == empty:
                moves = [(done, x, 1)]
            elif (x, y) in gram:
                moves = [(done, done, gram[x, y])]
            else:
                continue
            middle = sum(c >= 2 for c in state[a + 1:b]) if super_colors else 0
            for left, right, value in moves:
                # Move slot b next to a, apply the local map, then move it back.
                if middle % 2 and ((y >= 2) != (right >= 2)):
                    value = -value
                nxt = list(state)
                nxt[a], nxt[b] = left, right
                key = tuple(nxt)
                updated[key] = updated.get(key, 0) + weight * value * coeff
        entries = updated
    return entries.get((done,) * n, 0)


def check_sweeps():
    cases = 0
    for n in (4, 5, 6, 7):
        all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for seed in range(5):
            edges = [e for k, e in enumerate(all_edges)
                     if (5 * k + seed * (k + 1)**2) % 11 < 7]
            if seed == 0 and n == 6:
                edges = [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5)]
            if seed == 1 and n <= 5:
                edges = all_edges
            weights = {e: 1 + (3 * i + seed) % 7 for i, e in enumerate(edges)}
            direct = 0
            for tour in permutations(range(1, n)):
                if tour[0] < tour[-1]:
                    visits = [0, *tour, 0]
                    direct += prod(weights.get(tuple(sorted((a, b))), 0)
                                   for a, b in zip(visits, visits[1:]))
            for super_colors in (False, True):
                total = sum(value * path_at_edge(n, weights, e, super_colors)
                            for e, value in weights.items() if 0 in e)
                if super_colors:
                    assert total == 2 * direct
                else:
                    assert (total - 2 * direct) % 3 == 0
                cases += 1
    return cases


def check_steinberg_projection(m):
    # In the monomial basis of binary quadratics the form is antidiagonal
    # with all three entries equal to one modulo three. Pin the open line to xy.
    fibers = [[] for _ in range(9)]
    for prefix in product(range(3), repeat=4):
        degree = sum(prefix)
        value = prod(comb(2, a) for a in prefix) * pow(comb(8, degree), -1, 3) % 3
        fibers[degree].append((prefix, value))
    assert all(sum(coef for _, coef in fiber) % 3 == 1 for fiber in fibers)
    patterns = list(pairings(tuple(range(m))))
    supports = []
    for pairing in patterns:
        other = next(y for x, y in pairing if x == 0)
        internal = [(x, y) for x, y in pairing if x != 0]
        support = set()
        for choices in product(range(3), repeat=len(internal)):
            word = [None] * m
            word[0] = word[other] = 1
            for (x, y), a in zip(internal, choices):
                word[x], word[y] = a, 2-a
            support.add(tuple(word[1:]))
        supports.append(support)
    nonzero_images = 0
    for cup in supports:
        projected = {}
        for w in cup:
            for prefix, coef in fibers[sum(w[:4])]:
                target = prefix + w[4:]
                projected[target] = (projected.get(target, 0) + coef) % 3
        nonzero_images += any(projected.values())
        for cap in supports:
            assert sum(projected.get(w, 0) for w in cap) % 3 == 0
    if m == 8:
        assert nonzero_images
    return len(patterns)**2


def partitions(size, largest):
    if size == 0:
        yield ()
        return
    for first in range(min(size, largest), 0, -1):
        for rest in partitions(size - first, first):
            yield (first, *rest)


@cache
def tableau_count(shape):
    """Place the largest label in a removable corner and recurse."""
    if not shape:
        return 1
    total = 0
    for i, width in enumerate(shape):
        if i + 1 < len(shape) and width == shape[i + 1]:
            continue
        shorter_row = (width - 1,) if width > 1 else ()
        total += tableau_count(shape[:i] + shorter_row + shape[i + 1:])
    return total


def check_unit_eigenvalue_bounds():
    expected = {5: 78_731_250, 7: 2_780_465_900_940,
                11: 4_959_299_267_196_252_986_293,
                13: 233_515_499_743_508_816_624_758_240}
    for prime, target in expected.items():
        total = 0
        for shape in partitions(2 * prime, 2 * prime):
            unit = all((2 * j - i) % prime != 0
                       for i, width in enumerate(shape) for j in range(width) if i or j)
            first, second, third = (shape + (0, 0))[:3]
            assert unit == (first <= prime and second <= (prime + 1) // 2
                            and third <= 1 and len(shape) <= prime)
            if unit:
                total += tableau_count(tuple(2 * width for width in shape))
        assert total == target
    return expected


def substitute_matching(outer, blocks):
    """Replace each outer vertex by a matching with its vertex zero removed."""
    result = []
    exposed = []
    for block in blocks:
        offset = len(result)
        exposed.append(offset + block[0] - 1)
        for partner in block[1:]:
            result.append(offset + partner - 1 if partner else None)
    for i, partner in enumerate(outer):
        result[exposed[i]] = exposed[partner]
    return tuple(result)


def check_matching_substitution():
    def tables(size):
        return [tuple(mates(p)) for p in pairings(tuple(range(size)))]

    entries = 0
    for sizes in [(2, 2), (2, 6), (4, 4), (6, 6), (2, 4, 4, 6),
                  (4, 4, 4, 4), (2, 2, 2, 2, 4, 4)]:
        factors = [tables(len(sizes)), *(tables(size) for size in sizes)]
        records = [(indices, substitute_matching(indices[0], indices[1:]))
                   for indices in product(*factors)]
        assert len({matching for _, matching in records}) == len(records)
        for left, row in records:
            for right, col in records:
                assert connected(row, col) == all(connected(a, b) for a, b in zip(left, right))
        entries += len(records)**2
    return entries


def best_substitution_certificate(prime):
    """Maximize the unit-eigenvalue bound to the power 1/(sites - 2)."""
    by_size = {}
    for first in range(1, prime + 1):
        for second in range(min(first, (prime + 1) // 2) + 1):
            top = (2 * first, 2 * second) if second else (2 * first,)
            for tail in range(prime - 1 if second else 1):
                shape = top + (2,) * tail
                sites = sum(shape)
                by_size[sites] = by_size.get(sites, 0) + tableau_count(shape)
    best_sites, best_rank = 4, 1
    for sites, rank in by_size.items():
        if sites > 2 and rank**(best_sites - 2) > best_rank**(sites - 2):
            best_sites, best_rank = sites, rank
    return best_sites, best_rank


if __name__ == "__main__":
    a, b, c = 1, 0, 0
    diagrams_checked = 0
    ranks = []
    for m in range(2, 17):
        if m % 2 == 0:
            if m <= 10:
                tables = [mates(p) for p in pairings(tuple(range(m)))]
                assert exact_rank_three(tables) == a
                ranks.append(a)
            if m <= 8:
                diagrams_checked += check_diagrams(m)
            if m == 12:
                assert a == 3618
        a, b, c = a + 2*b + c, a, b + 2*c
    print("Direct ranks over F3 on 2, 4, 6, 8, 10 sites", ranks)
    print(f"{diagrams_checked:,} ordinary and signed diagram pairs, {check_sweeps()} weighted sweeps")
    print(sum(check_steinberg_projection(m) for m in (6, 8)), "caps and cups with an inserted Steinberg projection")
    print("Unit-eigenvalue rank lower bounds", check_unit_eigenvalue_bounds())
    print(f"{check_matching_substitution():,} entries of substituted matching matrices")
    certificates = {p: best_substitution_certificate(p) for p in (5, 7, 11, 13)}
    assert certificates == {5: (20, 78_731_250), 7: (28, 2_780_465_900_940),
                            11: (42, 473_351_068_880_568_259_953),
                            13: (50, 21_441_474_512_641_445_329_515_812)}
    print("Best unit-eigenvalue certificates after substitution", certificates)
