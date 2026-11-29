"""Rational lower certificates for the growth of the matching ranks."""

from fractions import Fraction
from math import factorial, prod

from check_modular_tour_bounds import tableau_count


def unit_eigenspace_bounds(prime):
    """Accumulate the unit-eigenvalue certificate at time (sites-2)/2."""
    lower = {}
    for longest in range(1, prime + 1):
        for second in range(min(longest, (prime + 1) // 2) + 1):
            for tail in range(prime - 1 if second else 1):
                shape = (2*longest,) + ((2*second,) if second else ()) + (2,)*tail
                size = sum(shape)
                hooks = [length - j + sum(r > j for r in shape[i+1:])
                         for i, length in enumerate(shape) for j in range(length)]
                count = factorial(size) // prod(hooks)
                assert count == tableau_count(shape)
                time = size // 2 - 1
                lower[time] = lower.get(time, 0) + count
    return lower


def certificate(prime, target_rate, last):
    ranks = unit_eigenspace_bounds(prime)
    known = max(7, prime - 1)
    # Exact 14- and 16-site counts from matching_rank_pair_swaps.cpp.
    if prime == 7:
        ranks[7] = 1383436
    assert known < last <= 2*known + 1
    first = [0]
    for n in range(1, known + 1):
        first.append(ranks[n] - sum(first[i]*ranks[n-i] for i in range(1, n)))
    assert min(first) >= 0
    short = [1]
    for n in range(1, last + 1):
        short.append(sum(first[i]*short[n-i] for i in range(1, min(n, known)+1)))
    assert short[:known+1] == [ranks[i] for i in range(known+1)]
    two_sides = [sum(short[i]*short[n-i] for i in range(n+1))
                 for n in range(last-known)]
    x = 1 / target_rate**2
    dual = {}
    for n in range(last, known, -1):
        dual[n] = x**n - sum(dual[k]*two_sides[k-n] for k in range(n+1, last+1))
    assert all(a >= 0 for a in dual.values())
    for i in dual:
        assert sum(dual[n]*two_sides[n-i] for n in range(i, last+1)) == x**i
    bound = sum(first[i]*x**i for i in range(1, known+1))
    bound += sum(weight*(ranks[n]-short[n]) for n, weight in dual.items())
    assert bound > 1
    return first[1:], bound


def special_orthogonal_five(rate):
    # Even times are ordinary matching ranks. Odd times are the alternating
    # four-site ranks, computed equivalently with four holes.
    ranks = [1, 0, 3, 1, 15, 15, 105, 190, 945, 2355, 9890, 29095,
             112125, 359360, 1325740]
    first = [0]
    for n in range(1, len(ranks)):
        first.append(ranks[n] - sum(first[i]*ranks[n-i] for i in range(1, n)))
    assert all(value >= 0 for value in first)
    short = [1]
    for n in range(1, 17):
        short.append(sum(first[i]*short[n-i] for i in range(1, min(n, 14)+1)))
    assert short[:15] == ranks
    # At time 16 an excursion of length 15 cannot be completed by one step.
    assert first[1] == 0
    long_count = unit_eigenspace_bounds(5)[8] - short[16]
    assert long_count == 609717
    mass = sum(first[i]/rate**i for i in range(1, 15)) + long_count/rate**16
    assert mass > 1
    return first[1:], mass


if __name__ == '__main__':
    first, mass = special_orthogonal_five(Fraction('3.062281'))
    print(f'p=5, rate>3.062281, certified mass excess = {float(mass-1):.8g}')
    print('SO5 first returns through time 14:', first)
    cases = [(7, '3.202655', 13), (11, '3.448156', 21), (13, '3.518461', 25)]
    for prime, rate, last in cases:
        first, value = certificate(prime, Fraction(rate), last)
        print(f'p={prime}, rate>{rate}, last={last}, '
              f'certified mass excess = {float(value-1):.8g}')
