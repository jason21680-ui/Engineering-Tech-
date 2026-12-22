# Divisibility matching

Find the smallest width f for which every integer k from 1 through n can be assigned a different multiple of k in (n, n+f].

Run `python3 matching.py` here. Each divisor has a list of eligible multiples. A depth-first search tries to reassign earlier choices when a number is already taken. Testing starts at width n because the assignment needs n distinct numbers.

The script finds widths 14, 28 and 59 at n = 10, 20 and 40. These are finite computations. The growth rate remains outside this experiment.
