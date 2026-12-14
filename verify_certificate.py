import json
from functools import lru_cache
from itertools import combinations, permutations, product
from operator import itemgetter, mul
from pathlib import Path


LABELS = range(4)
TRANSLATIONS = [bytes(perm) + bytes(252) for perm in permutations(LABELS)]
EDGES = [(left, right) for left, right in combinations(range(6), 2)
         if left // 2 != right // 2]
DEN = 256 * 200 ** 3
COPIES = 2400


def require(condition, message):
    if not condition:
        raise ValueError(message)


def words(size):
    return map(bytes, product(LABELS, repeat=size))


def target():
    triples = list(words(3))
    weights = {triple: {1: 25, 2: 1, 3: 5}[len(set(triple))] for triple in triples}
    require(sum(weights.values()) == 256, 'ideal normalization')
    noisy = {}
    for output in triples:
        total = 0
        for source in triples:
            term = weights[source]
            for before, after in zip(source, output):
                term *= 197 if before == after else 1
            total += term
        noisy[output] = total
    require(sum(noisy.values()) == DEN, 'noisy normalization')
    for label in LABELS:
        require(sum(val for key, val in noisy.items() if key[0] == label) == DEN // 4,
                'single marginal')
    return noisy


def normalize(word):
    names = {}
    return bytes(names.setdefault(label, len(names)) for label in word)


def actions():
    for order in permutations(range(3)):
        for bits in product(range(2), repeat=3):
            image = [2 * order[vertex // 2] + (vertex % 2 ^ bits[vertex // 2])
                     for vertex in range(6)]
            indices = [EDGES.index(tuple(sorted((image[left], image[right]))))
                       for left, right in EDGES]
            yield itemgetter(*indices)


def restricted(prefix, limit):
    if len(prefix) == 12:
        yield prefix
    else:
        for label in range(min(limit + 1, 4)):
            yield from restricted(prefix + bytes([label]), max(limit, label + 1))


def matrix(rows, size):
    require(type(rows) is list and len(rows) == size, 'row count')
    width = len(rows[0])
    require(all(type(row) is list and len(row) == width and
                all(type(val) is int for val in row) for row in rows), 'integer matrix')
    return rows


def centered(entries, law):
    require(all(type(val) is int for val in entries.values()), 'integer score')
    values = {bytes(map(int, key)): val for key, val in entries.items()}
    require(all(len(key) == 6 and normalize(key) == key for key in values), 'score keys')
    result = {}
    for tail in words(6 - len(next(iter(law)))):
        scores = {head: values.get(normalize(head + tail), 0) for head in law}
        mean = sum(law[head] * val for head, val in scores.items())
        for head, val in scores.items():
            result[head + tail] = DEN * val - mean
    return result


def main():
    cert = json.loads(Path(__file__).with_name('integer.json').read_text(encoding='ascii'))
    law = target()
    print('Noisy numerators (000, 001, 012):', *(law[bytes(map(int, key))]
          for key in ('000', '001', '012')), 'denominator:', DEN)
    edge = centered(cert['edge'], {key: DEN // 4 for key in words(1)})
    triangle = centered(cert['triangle'], law)
    pair = matrix(cert['pair'], 1024)
    stars = {bytes(map(int, key)): matrix(rows, 256) for key, rows in cert['star'].items()}
    options = {core: [(perm, stars[core.translate(perm)]) for perm in TRANSLATIONS
                      if core.translate(perm) in stars] for core in words(4)}
    index = {word: number for size in (4, 5) for number, word in enumerate(words(size))}

    def diagonal(rows):
        return [sum(map(mul, row, row)) for row in rows]

    pair_diag = diagonal(pair)
    star_diag = {key: diagonal(rows) for key, rows in stars.items()}

    @lru_cache(maxsize=None)
    def pair_score(key):
        left, right = key[:5], key[5:]
        cross = diag = 0
        for perm in TRANSLATIONS:
            first = index[left.translate(perm)]
            second = index[right.translate(perm)]
            cross += sum(map(mul, pair[first], pair[second]))
            diag += pair_diag[first]
        return cross, diag

    def score(word):
        linear = edge[word[0:1] + word[5:8] + word[10:12]]
        linear += triangle[bytes((word[0], word[2], word[8], word[5], word[7], word[11]))]
        quadratic, diag = pair_score(normalize(word[:9:2] + word[1:8:2] + word[11:12]))
        for perm, rows in options[word[8:]]:
            left = index[word[:4].translate(perm)]
            right = index[word[4:8].translate(perm)]
            quadratic += sum(map(mul, rows[left], rows[right]))
            diag += star_diag[word[8:].translate(perm)][left]
        return 24 * linear + DEN * quadratic, DEN * diag

    group = list(actions())
    seen = set()
    count = 0
    maximum = None
    finite_max = None
    for word in restricted(b'', 0):
        if word in seen:
            continue
        orbit = [bytes(action(word)) for action in group]
        seen.update(map(normalize, orbit))
        parts, diagonals = zip(*map(score, orbit))
        total = sum(parts)
        finite = (COPIES - 1) * total + sum(diagonals)
        if finite_max is None or finite > finite_max:
            finite_max = finite
            finite_worst = word
        if maximum is None or total > maximum:
            maximum = total
            worst = word
        count += 1
    require(len(seen) == 700075 and count == 15418, 'orbit coverage')
    print('Label classes:', len(seen), 'full orbits:', count)
    print('Maximum integer score:', maximum, 'at', ''.join(map(str, worst)))
    print('Copies per source:', COPIES)
    print('Maximum corrected score:', finite_max, 'at', ''.join(map(str, finite_worst)))
    require(maximum < 0, 'strict separation failed')
    require(COPIES >= 2 and finite_max < 0, 'finite inflation failed')
    print('PASS: strict integer inflation separation')


if __name__ == '__main__':
    main()
