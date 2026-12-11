"""Verify the tetrahedron square-span lemma over the rationals.

Run with Python 3 and Singular on PATH. An optional first argument specifies
an alternative Singular executable. Each output row verifies one support orbit.
"""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import subprocess
import sys


WORDS = tuple(product(range(2), repeat=3))
INDEX = {word: i for i, word in enumerate(WORDS)}


def canonical_support(support):
    images = []
    for perm in permutations(range(3)):
        for flips in WORDS:
            def transform(word):
                return tuple(word[perm[i]] ^ flips[i] for i in range(3))
            images.append(tuple(support[INDEX[transform(word)]] for word in WORDS))
    return min(images)


def nonbasis_entries(support):
    """Independent exponent rows correspond to entries normalized to one."""
    basis = {}
    nonbasis = []
    for position, word in enumerate(WORDS):
        if not support[position]:
            continue
        row = list(map(Fraction, (1,) + word))
        for j in range(4):
            value = row[j]
            if not value:
                continue
            if j in basis:
                row = [a - value*b for a, b in zip(row, basis[j])]
            else:
                basis[j] = [a/value for a in row]
                break
        else:
            nonbasis.append(position)
    return nonbasis


def separator_ideal(support):
    nonbasis = nonbasis_entries(support)
    variables = [f'v{j}' for j in range(len(nonbasis))]
    separator = [f'l{j}' for j in range(4)]

    def monomial(positions):
        if not all(support[i] for i in positions):
            return None
        counts = Counter(positions)
        terms = []
        for i, variable in zip(nonbasis, variables):
            if counts[i]:
                terms.append(variable if counts[i] == 1 else f'{variable}^{counts[i]}')
        return '*'.join(terms)

    # For exterior word (i,j,k) and internal word (a,b,c), the three sites
    # in the oriented tetrahedron carry (i,b,c), (a,j,c), (a,b,k).
    sites = [[(INDEX[i,b,c], INDEX[a,j,c], INDEX[a,b,k]) for a,b,c in WORDS]
             for i,j,k in WORDS]
    coefficients = [Counter() for _ in range(27)]
    target = []
    for i, functional in enumerate(separator):
        opposite = 7-i
        entry = monomial((i, opposite))
        if entry is not None:
            target.append('*'.join(filter(None, (functional, entry))))
        for a, first in enumerate(WORDS):
            for b, second in enumerate(WORDS):
                entry = monomial(sites[i][a] + sites[opposite][b])
                if entry is None:
                    continue
                degree = sum((x+y) * 3**j for j, (x,y) in enumerate(zip(first, second)))
                term = '*'.join(filter(None, (functional, entry)))
                coefficients[degree][term] += 1
    equations = []
    for column in coefficients:
        if column:
            terms = [term if count == 1 else f'{count}*{term}' for term, count in column.items()]
            equations.append('+'.join(terms))
    equations.append('+'.join(target) + '-1')
    if variables:
        equations.append('h*' + '*'.join(variables) + '-1')
    names = separator + variables + (['h'] if variables else [])
    script = f"ring r=0,({','.join(names)}),dp;\nideal J={','.join(equations)};\n"
    script += 'option(redSB); ideal B=std(J);\n'
    script += 'if (size(B)==1 && B[1]==1) {\n'
    script += 'matrix T=lift(J,ideal(1));\n'
    script += 'if (matrix(J)*T==matrix(ideal(1))) {print("UNIT");}\n}\nquit;\n'
    return script, len(nonbasis)


def main():
    engine = sys.argv[1] if len(sys.argv) > 1 else 'Singular'
    orbits = Counter(canonical_support(support) for support in product(range(2), repeat=8)
                     if any(support[i] and support[7-i] for i in range(4)))
    assert len(orbits) == 13 and sum(orbits.values()) == 256-3**4
    for support in sorted(orbits, key=lambda bits: (sum(bits), bits)):
        script, parameters = separator_ideal(support)
        result = subprocess.run([engine, '-q'], input=script, capture_output=True, text=True, check=True)
        lines = (result.stdout + result.stderr).splitlines()
        assert lines.count('UNIT') == 1 and not any(line.lstrip().startswith('?') for line in lines), lines
        print(''.join(map(str, support)), orbits[support], parameters, 'unit ideal')
    print('The other 81 support patterns have zero antipodal product vector.')


if __name__ == '__main__':
    main()
