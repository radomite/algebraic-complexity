"""Certify the three 64-edge path orders in the adjacent-tree-budget proof."""

from fractions import Fraction
from itertools import combinations
from math import comb


def has_common_cut(first, second, threshold):
    """Does some balanced cut have at most threshold changes in both orders?"""
    size = len(first)
    lower = (size + 2) // 3
    upper = size - lower
    first_position = {color: i for i, color in enumerate(first)}
    second_position = {color: i for i, color in enumerate(second)}
    # Inserting the next color splits one gap in the assigned subsequence.
    neighbors = []
    for i, color in enumerate(first):
        j = second_position[color]
        left = next((first_position[c] for c in reversed(second[:j])
                     if first_position[c] < i), None)
        right = next((first_position[c] for c in second[j + 1:]
                      if first_position[c] < i), None)
        neighbors.append((left, right))

    membership = [0] * size

    def visit(i, ones, changes_first, changes_second):
        if changes_first > threshold or changes_second > threshold:
            return False
        if ones > upper or ones + size - i < lower:
            return False
        if i == size:
            return True
        left, right = neighbors[i]
        removed = (left is not None and right is not None
                   and membership[left] != membership[right])
        for bit in (0, 1):
            membership[i] = bit
            added_left = left is not None and membership[left] != bit
            added_right = right is not None and bit != membership[right]
            next_first = changes_first + (membership[i - 1] != bit)
            next_second = changes_second - removed + added_left + added_right
            if visit(i + 1, ones + bit, next_first, next_second):
                return True
        return False

    # Complementing the cut preserves its balance and both change counts.
    return visit(1, 0, 0, 0)


def positive_compositions(total, parts):
    if parts == 0:
        return int(total == 0)
    if total < parts:
        return 0
    return comb(total - 1, parts - 1)


def low_change_strings(size, weight, threshold):
    count = 0
    for runs in range(1, threshold + 2):
        for first_bit in (0, 1):
            one_runs = (runs + first_bit) // 2
            count += (positive_compositions(weight, one_runs)
                      * positive_compositions(size - weight, runs - one_runs))
    return count


if __name__ == "__main__":
    size = 64
    threshold = 7
    orders = [
        tuple(range(size)),
        (
            17, 10, 46, 14, 21, 37, 52, 47, 59, 26, 32, 3, 50, 53, 38, 24,
            48, 13, 33, 56, 15, 57, 7, 4, 35, 12, 31, 2, 20, 22, 18, 5,
            25, 30, 16, 49, 6, 44, 28, 51, 61, 55, 42, 8, 40, 39, 36, 54,
            45, 34, 60, 9, 62, 19, 27, 63, 41, 23, 29, 43, 1, 58, 11, 0,
        ),
        (
            35, 53, 12, 0, 28, 18, 11, 5, 15, 62, 7, 51, 22, 25, 50, 57,
            23, 34, 19, 39, 48, 46, 60, 38, 10, 13, 20, 52, 6, 61, 1, 30,
            9, 44, 47, 33, 55, 56, 29, 16, 63, 32, 59, 8, 43, 24, 58, 54,
            49, 41, 37, 36, 26, 17, 14, 2, 45, 27, 42, 40, 3, 31, 21, 4,
        ),
    ]
    if any(sorted(order) != list(range(size)) for order in orders):
        raise ValueError("Each path must use every color exactly once")
    for i, j in combinations(range(len(orders)), 2):
        if has_common_cut(orders[i], orders[j], threshold):
            raise ValueError(f"Orders {i} and {j} admit a common low-change balanced cut")
    print("All three order pairs pass the balanced-cut test.")

    lower = (size + 2) // 3
    bound = 3 * sum(Fraction(low_change_strings(size, s, threshold) ** 2, comb(size, s))
                    for s in range(lower, size - lower + 1))
    expected = Fraction(187368417160424209463, 773329986985100907582)
    if bound != expected or bound >= 1:
        raise ValueError(f"Unexpected union bound {bound}")
    print(f"Independent random-order union bound: {bound} < 1.")
