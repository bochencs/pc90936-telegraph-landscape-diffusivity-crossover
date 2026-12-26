"""Independent finite checks for the diffusion and projection laws in PC-090936."""
import csv
from itertools import groupby, product
from math import exp
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# For each word construct the long-time limiting projection on a reflecting
# interval. Directly verify both generator equations and the rank.
word_count = 0
for length in range(1, 11):
    for bits in product((0, 1), repeat=length):
        generator = np.zeros((length, length))
        for i in range(length):
            for j in (i - 1, i + 1):
                if 0 <= j < length and bits[j] >= bits[i]:
                    generator[i, j] = 1
                    generator[i, i] -= 1
        projection = np.zeros_like(generator)
        runs = [list(group) for bit, group in groupby(range(length), key=bits.__getitem__) if bit]
        if not runs:
            runs = [list(range(length))]
        for run in runs:
            projection[np.ix_(run, run)] = 1 / len(run)
        projection[:runs[0][0]] = projection[runs[0][0]]
        projection[runs[-1][-1] + 1:] = projection[runs[-1][-1]]
        for left, right in zip(runs, runs[1:]):
            a, b = left[-1], right[0]
            for i in range(a + 1, b):
                projection[i] = ((b-i)*projection[a] + (i-a)*projection[b])/(b-a)
        assert np.max(np.abs(projection @ projection - projection)) < 1e-14
        assert np.max(np.abs(generator @ projection)) < 1e-14
        assert np.max(np.abs(projection @ generator)) < 1e-14
        assert np.linalg.matrix_rank(generator) == length - len(runs)
        word_count += 1
print('Reflecting words checked', word_count)

# Independently use the bracket of the compensated displacement martingale.
path = Path(__file__).resolve().parent / 'rings.csv'
errors = []
for row in csv.DictReader(path.open()):
    n = int(row['sites'])
    q, kappa = exp(-2 * float(row['gamma'])), float(row['kappa'])
    words = list(product((0, 1), repeat=n))
    index = {word: i for i, word in enumerate(words)}
    jumps = []
    for i, word in enumerate(words):
        for d in (-1, 1):
            j = index[word[d:] + word[:d]]
            jumps.append((i, j, q if word[0] > word[d] else 1, d))
        for site in range(n):
            j = index[word[:site] + (1-word[site],) + word[site+1:]]
            jumps.append((i, j, kappa, 0))
    source, target, rate, dx = map(np.array, zip(*jumps))
    drift = np.bincount(source, rate * dx)
    gen = coo_matrix((np.r_[rate, -rate], (np.r_[source, source], np.r_[target, source]))).tocsc()
    # Use the final state for the gauge condition and normalize the adjoint.
    last = len(words) - 1
    mu = np.r_[spsolve(gen[:-1, :-1].T, -gen[last, :-1].toarray().ravel()), 1]
    mu /= mu.sum()
    u = np.r_[spsolve(gen[:-1, :-1], -drift[:-1]), 0]
    bracket = np.sum(mu[source]*rate*(dx + u[target] - u[source])**2)/2
    errors.append(abs(bracket - float(row['D'])))
print('Rings checked', len(errors), 'max absolute error', max(errors))
assert max(errors) < 5e-9
