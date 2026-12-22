"""Count faces of a cube by enumerating patterns of fixed and free coordinates."""
from itertools import product
from math import comb


def counts(n):
    totals = [0] * (n + 1)
    for face in product("01*", repeat=n):
        totals[face.count("*")] += 1
    return totals


if __name__ == "__main__":
    for n in range(11):
        row = counts(n)
        assert row == [comb(n, k) * 2**(n-k) for k in range(n+1)]
        assert sum(row) == 3**n
        print(n, row)
