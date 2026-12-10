"""Check the subregular inverse-character formula against modular eliminations.

All coordinates here are twice the usual orthogonal weight coordinates.
"""
from collections import Counter
from functools import cache
from math import comb


def chamber_step(terms):
    """Multiply by the natural character in the Weyl basis, using antisymmetry."""
    result = Counter(terms)
    for weight, multiplicity in terms.items():
        for index in range(len(weight)):
            for change in (-2, 2):
                moved = list(weight)
                moved[index] += change
                sign = 1
                if moved[-1] < 0:
                    moved[-1] *= -1
                    sign = -1
                if len(set(moved)) == len(moved):
                    assert moved == sorted(moved, reverse=True)
                    result[tuple(moved)] += sign * multiplicity
    assert min(result.values()) >= 0
    return +result


def permutation_sign(values):
    inversions = sum(a > b for i, a in enumerate(values) for b in values[i+1:])
    return (-1) ** inversions


@cache
def wall_functional(prime, weight):
    residues = (prime,) + tuple(range(prime - 4, 0, -2))
    modulus = 2 * prime
    remainder = [min(x % modulus, -x % modulus) for x in weight]
    if sorted(remainder, reverse=True) != list(residues):
        return 0
    order = [remainder.index(t) for t in residues]
    permutation = permutation_sign(order)
    total = 0
    # The first residue is half the period and has two possible signs.
    for first_sign in (-1, 1):
        sign = permutation
        translation = []
        for j, i in enumerate(order):
            coefficient = first_sign if j == 0 else (1 if weight[i] % modulus == residues[j] else -1)
            offset = coefficient * weight[i] - residues[j]
            assert offset % modulus == 0
            translation.append(offset // modulus)
            sign *= coefficient
        total -= sign * ((sum(map(abs, translation)) + 1) // 2)
    return total


def return_counts(prime, last_time):
    rho = tuple(range(prime - 2, 0, -2))
    terms = {rho: 1}
    counts = []
    for _ in range(last_time + 1):
        terms = chamber_step(terms)
        counts.append(sum(c * wall_functional(prime, w) for w, c in terms.items()))
    return counts


def reflected_walk_rank(prime, sites):
    """Image formula on the strip and winding sum on the prime cycle."""
    length = sites - 2
    d = length // 2

    def choose(n, k):
        return comb(n, k) if 0 <= k <= n else 0

    span = sites // prime + 2
    strip = cycle = 0
    for winding in range(-span, span + 1):
        a = d + prime * winding
        strip += choose(length, a) ** 2 - choose(length, a + 1) ** 2
        cycle += choose(sites, a + 1)
    assert (2 * strip + cycle) % 4 == 0
    return (2 * strip + cycle) // 4


def main():
    computed = return_counts(5, 69)
    assert computed[:17] == [
        1, 0, 3, 1, 15, 15, 105, 190, 945, 2355, 9890, 29095,
        112125, 359360, 1325740, 4444924, 16045535,
    ]
    assert computed[17:21] == [55126887, 196950219, 685984360, 2439790648]
    # Values obtained independently by regular antispherical basis inversion
    # from Gibson's 555 type C2, p=5 alcoves, including the last covered degree.
    assert computed[69] == 3050553403242923457460096084678651815
    print('p=5, S_17..S_20:', computed[17:21])
    print('p=5, S_69:', computed[69])
    for prime, rank16 in [(7, 1383436), (11, 1383525), (13, 1383525)]:
        counts = return_counts(prime, 14)
        assert counts[14] == rank16
        print(f'p={prime}, rank M_16 = {counts[14]}')
    for prime, last in [(5, 100), (7, 32), (11, 24), (13, 20), (17, 16)]:
        counts = return_counts(prime, last)
        for t in range(0, last + 1, 2):
            assert reflected_walk_rank(prime, t + 2) == counts[t]
        print(f'p={prime}: image and Weyl formulas agree through {last + 2} sites')


if __name__ == '__main__':
    main()
