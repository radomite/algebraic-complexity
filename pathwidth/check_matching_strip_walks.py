"""Compute odd-prime matching ranks via integer walks on a strip and a cycle."""

from argparse import ArgumentParser
from math import comb, isqrt


def matching_ranks(prime, sites):
    """Return ranks at 2, 4, ..., sites for a supplied prime at least five."""
    path = [1] + [0] * (prime - 2)
    cycle = [1] + [0] * (prime - 1)
    path_returns = []
    ranks = []
    for steps in range(sites + 1):
        path_returns.append(path[0])
        if steps >= 2 and steps % 2 == 0:
            length = steps - 2
            # Choose which steps are horizontal, then close each projection.
            strip_return = sum(
                comb(length, h) * comb(h, h // 2) * path_returns[length - h]
                for h in range(0, length + 1, 2)
            )
            rank, remainder = divmod(2 * strip_return + cycle[0], 4)
            assert remainder == 0
            ranks.append(rank)
        path = [x + y for x, y in zip([0] + path[:-1], path[1:] + [0])]
        cycle = [x + y for x, y in zip(cycle[-1:] + cycle[:-1], cycle[1:] + cycle[:1])]
    return ranks


def check():
    from check_singular_wall_matching_ranks import return_counts

    for prime, sites in [(5, 70), (7, 30), (11, 20), (13, 16), (17, 16), (19, 16)]:
        calculated = matching_ranks(prime, sites)
        assert calculated == return_counts(prime, sites - 2)[::2]
        print(f'prime {prime}: character and walk calculations agree through {sites} sites')
    assert matching_ranks(5, 20)[-2:] == [16_045_535, 196_950_219]


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('prime', type=int, nargs='?')
    parser.add_argument('sites', type=int, nargs='?')
    args = parser.parse_args()
    if args.prime is None and args.sites is None:
        check()
    elif args.prime is None or args.sites is None:
        parser.error('give both prime and sites')
    elif args.prime < 5 or any(args.prime % d == 0 for d in range(2, isqrt(args.prime) + 1)):
        parser.error('the modulus must be a prime at least five')
    elif args.sites < 2 or args.sites % 2:
        parser.error('the site count must be positive and even')
    else:
        print(matching_ranks(args.prime, args.sites)[-1])
