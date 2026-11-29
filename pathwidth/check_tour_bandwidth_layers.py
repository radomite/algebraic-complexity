"""Enumerate spanning-path transitions of a complete bipartite tour layer."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
from random import Random


def pairings(sites):
    if not sites:
        yield ()
        return
    x, *rest = sites
    for j, y in enumerate(rest):
        for tail in pairings(rest[:j] + rest[j + 1:]):
            yield ((x, y),) + tail


def states(n, directed):
    # Directed masks have bit 0 for incoming and bit 1 for outgoing.
    for used in product(range(4 if directed else 3), repeat=n):
        if directed:
            sources = [i for i in range(n) if used[i] == 2]
            sinks = [i for i in range(n) if used[i] == 1]
            if sources and len(sources) == len(sinks):
                for target in permutations(sinks):
                    yield used, tuple(zip(sources, target))
        else:
            ends = [i for i in range(n) if used[i] == 1]
            if ends and len(ends) % 2 == 0:
                for matching in pairings(ends):
                    yield used, matching


def components(n, edges):
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    cycles = 0
    for i, j in edges:
        a, b = root(i), root(j)
        if a == b:
            cycles += 1
        else:
            parent[a] = b
    return cycles, [root(i) for i in range(n)]


def pairing_matrix(states_, directed):
    full = 3 if directed else 2
    return [[int(all(a + b == full for a, b in zip(p, q)) and
                 components(len(p), u + v)[0] == 1)
             for q, v in states_] for p, u in states_]


def transitions(n, state, directed, weights, prime):
    used, prefix = state
    choices = []
    for i, mask in enumerate(used):
        if directed:
            need_in = [None] if mask & 1 else range(n, 2*n)
            need_out = [None] if mask & 2 else range(n, 2*n)
            choices.append([tuple(edge for edge in ((a, i), (i, b))
                                  if None not in edge)
                            for a, b in product(need_in, need_out)
                            if a is None or a != b])
        else:
            choices.append([tuple((i, j) for j in ns)
                            for ns in combinations(range(n, 2*n), 2-mask)])
    result = defaultdict(int)
    for pieces in product(*choices):
        edges = sum(pieces, ())
        incoming = [0] * n
        outgoing = [0] * n
        weight = 1
        for i, j in edges:
            if i >= n:
                outgoing[i-n] += 1
            else:
                incoming[j-n] += 1
            weight = weight * weights[i, j] % prime
        if directed:
            if max(incoming + outgoing) > 1:
                continue
            new = tuple(a + 2*b for a, b in zip(incoming, outgoing))
            ends = [i for i, v in enumerate(new) if v in (1, 2)]
        else:
            if max(incoming) > 2:
                continue
            new = tuple(incoming)
            ends = [i for i, v in enumerate(new) if v == 1]
        cycles, roots = components(2*n, prefix + edges)
        if cycles or not ends:
            continue
        pairs = defaultdict(list)
        for i in ends:
            pairs[roots[n+i]].append(i)
        assert all(len(pair) == 2 for pair in pairs.values())
        oriented = [pair[::-1] if directed and new[pair[0]] == 1 else pair
                    for pair in pairs.values()]
        key = new, tuple(sorted(tuple(pair) for pair in oriented))
        result[key] = (result[key] + weight) % prime
    return result


def rank(matrix, prime):
    basis = {}
    for row in matrix:
        row = list(row)
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in basis:
                inv = pow(row[j], -1, prime)
                basis[j] = [x * inv % prime for x in row]
                break
            factor = row[j]
            row = [(x-factor*y) % prime for x, y in zip(row, basis[j])]
    return len(basis)


def multiply(a, b, prime):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) % prime for col in cols]
            for row in a]


def cyclic_certificate(n, directed, prime):
    # Compute the saturated diagonal blocks combinatorially. Enumerate the
    # selected shift edges and diagonal directions through the physical layer.
    ss = list(states(n, directed))
    k = pairing_matrix(ss, directed)
    full = 3 if directed else 2
    groups = defaultdict(list)
    for idx, (used, _) in enumerate(ss):
        groups[tuple(i for i, u in enumerate(used) if u != full)].append(idx)
    total = 0
    for sites, indices in groups.items():
        shift = dict(zip(sites, sites[1:] + sites[:1]))
        # A marker in a polynomial of degree at most n can be recovered
        # without field-size assumptions by forcing every diagonal in sites.
        block = []
        for idx in indices:
            used, past = ss[idx]
            row = []
            edges = [(i, n+i) for i in sites]
            edges += [(i, n+shift[i]) for i in sites if used[i] == 0]
            for dest in indices:
                future_used, future = ss[dest]
                if any((future_used[shift[i]] == 0) != (used[i] == 0)
                       for i in sites):
                    row.append(0)
                    continue
                # Every component of the cross-layer forest must admit the
                # orientation forced by both incident partial paths.
                _, roots = components(2*n, edges)
                starts = {}
                valid = True
                if directed:
                    for offset, masks in ((0, used), (n, future_used)):
                        for i in sites:
                            if masks[i] in (1, 2):
                                root = roots[offset+i]
                                if starts.get(root) == masks[i]:
                                    valid = False
                                starts[root] = masks[i]
                future_edges = tuple((n+i, n+j) for i, j in future)
                cycles = components(2*n, list(past + future_edges) + edges)[0]
                row.append(int(valid and cycles == 1))
            block.append(row)
        total += rank(block, prime)
    assert total == rank(k, prime)
    return total


def direct_strip(n, layers, left, right, directed, weights, prime):
    """Count tours of the actual capped strip by vertex-subset recursion."""
    graph = [dict() for _ in range(n*(layers+1))]

    def edge(i, j, weight):
        graph[i][j] = weight
        if not directed:
            graph[j][i] = weight

    for layer in range(layers):
        start = layer*n
        for i, j in product(range(n), range(n, 2*n)):
            edge(start+i, start+j, weights[i, j])
            if directed:
                edge(start+j, start+i, weights[j, i])
    for offset, (used, pairs) in ((0, left), (layers*n, right)):
        full = [i for i, mask in enumerate(used) if mask == (3 if directed else 2)]
        for k, (a, b) in enumerate(pairs):
            path = [a] + (full if k == 0 else []) + [b]
            for i, j in zip(path, path[1:]):
                # One degree-two private vertex forces this exterior edge.
                private = len(graph)
                graph.append({})
                edge(offset+i, private, 1)
                edge(private, offset+j, 1)

    @lru_cache(None)
    def visit(i, remaining):
        if not remaining:
            return graph[i].get(0, 0)
        return sum(weight*visit(j, remaining ^ (1 << j))
                   for j, weight in graph[i].items() if remaining & (1 << j)) % prime

    count = visit(0, (1 << len(graph))-2)
    return count if directed else count*pow(2, -1, prime) % prime


def main():
    for n in (2, 3, 4, 5):
        for directed in (False, True):
            ranks = [cyclic_certificate(n, directed, p) for p in (2, 3, 5, 101)]
            print(f'{n} sites, directed={directed}, cyclic ranks mod 2,3,5,101 = {ranks}')
    for n in (3, 4):
        for directed in (False, True):
            prime = 1009
            ss = list(states(n, directed))
            k = pairing_matrix(ss, directed)
            expected = rank(k, prime)
            rng = Random(90+n+directed)
            weights = {}
            for i, j in product(range(n), range(n, 2*n)):
                weights[i, j] = rng.randrange(1, prime)
                weights[j, i] = rng.randrange(1, prime)
            rows = [transitions(n, s, directed, weights, prime) for s in ss]
            step = [[row.get(t, 0) for t in ss] for row in rows]
            rev_weights = {(i, j): weights[(i+n if i<n else i-n),
                                            (j+n if j<n else j-n)]
                           if directed else weights[j-n, i+n]
                           for i, j in weights if directed or i < n}
            rev_rows = [transitions(n, s, directed, rev_weights, prime) for s in ss]
            rev = [[row.get(t, 0) for t in ss] for row in rev_rows]
            value = multiply(step, k, prime)
            assert value == [list(col) for col in zip(*multiply(rev, k, prime))]
            for power in range(1, 7):
                assert rank(value, prime) == expected
                if n == 3 and power <= 3:
                    assert value == [[direct_strip(n, power, a, b, directed, weights, prime)
                                      for b in ss] for a in ss]
                if power < 6:
                    value = multiply(step, value, prime)
            print(f'{n} sites, directed={directed}, six strip lengths have rank {expected}')


if __name__ == '__main__':
    main()
