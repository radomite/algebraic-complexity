"""Independently verify the 70 covered SO(5) moments using Lievis p-canonical data.

Pass the path to out-type.C~2.I.12.char.5.json from Gibson's Lievis dataset.
"""
from collections import Counter, defaultdict, deque
from functools import cache
import json
from pathlib import Path
import sys

from check_singular_wall_matching_ranks import chamber_step, return_counts


@cache
def image(word, point=(3, 1)):
    """Image in doubled coordinates under right-to-left affine reflections."""
    if not word:
        return point
    x, y = image(word[1:], point)
    if word[0] == '1':
        return y, x
    if word[0] == '2':
        return x, -y
    assert word[0] == '3'
    return 10 - x, y


def dominant(point):
    x, y = point
    return x > y > 0


def alcoves(max_length):
    words = {image(''): ''}
    queue = deque([''])
    while queue:
        word = queue.popleft()
        if len(word) == max_length:
            continue
        for reflection in '123':
            neighbor = word + reflection
            p = image(neighbor)
            if dominant(p) and p not in words:
                words[p] = neighbor
                queue.append(neighbor)
    return words


def main(path):
    data = json.loads(path.read_text())
    assert data['cartan'] == [[2, -1, -1], [-2, 2, 0], [-2, 0, 2]]
    assert data['char'] == 5 and data['sphSubset'] == [1, 2]
    raw = data['pcans']
    words = alcoves(max(map(len, raw)) + 2)
    p_basis = {words[image(w)]: {words[image(y)]: sum(c['coeffs']) for y, c in row.items()}
               for w, row in raw.items()}
    p_basis[''] = {'': 1}

    @cache
    def canonical(word):
        """Antispherical ordinary canonical basis in standard coordinates."""
        if not word:
            return {'': {0: 1}}
        prefix, reflection = word[:-1], word[-1]
        expansion = defaultdict(Counter)
        for y, poly in canonical(prefix).items():
            neighbor = image(y + reflection)
            if not dominant(neighbor):
                continue
            t = words[neighbor]
            degree = 1 if len(t) > len(y) else -1
            for k, v in poly.items():
                expansion[t][k] += v
                expansion[y][k + degree] += v
        for y in sorted(expansion, key=len, reverse=True):
            if y == word:
                continue
            assert not any(v and k < 0 for k, v in expansion[y].items())
            constant = expansion[y][0]
            if constant:
                for z, poly in canonical(y).items():
                    for k, v in poly.items():
                        expansion[z][k] -= constant * v
        return {y: {k: v for k, v in poly.items() if v}
                for y, poly in expansion.items() if any(poly.values())}

    @cache
    def singular_character(word):
        expansion = Counter()
        for z, c in p_basis[word].items():
            for y, poly in canonical(z).items():
                expansion[image(y, (5, 1))] += c * sum(poly.values())
        # Translate the maximal regular tilting back. Each of the two regular
        # sections belonging to a singular section contributes its coefficient.
        assert all(i % 2 == 0 for i in expansion.values())
        return {key: i // 2 for key, i in expansion.items()}

    maximal = {}
    for w in p_basis:
        neighbor = words.get(image(w + '3'))
        if neighbor is not None and len(neighbor) < len(w):
            maximal[image(w, (5, 1))] = w
    weights = {(3, 1): 1}
    computed = []
    for degree in range(1, 201):
        weights = chamber_step(weights)
        block = {k: v for k, v in weights.items()
                 if sorted(min(x % 10, -x % 10) for x in k) == [1, 5]}
        if any(k not in maximal for k in block):
            break
        for key in sorted(block, key=lambda a: (sum(a), a), reverse=True):
            c = block[key]
            assert c >= 0
            if key == (5, 1):
                break
            if c:
                char = singular_character(maximal[key])
                assert char[key] == 1
                for other, coefficient in char.items():
                    block[other] -= c * coefficient
        computed.append(block.get((5, 1), 0))
    assert degree == 71
    assert computed == return_counts(5, 69)
    print(f'All {len(computed)} covered multiplicities agree. First missing tensor degree {degree}.')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
