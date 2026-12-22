# Counting faces of a hypercube

Represent a face by a string of fixed coordinates (0 or 1) and free coordinates (*). For example, `0**` describes one square face of a cube.

Choose k free coordinates and assign each remaining coordinate one of two values. The standard count is

$$f_k=\binom{n}{k}2^{n-k}.$$

Run `python3 cube.py` here. The script independently enumerates all patterns through dimension 10, checks the formula and checks that the row sums to three raised to the dimension. A five-dimensional cube gives 32 vertices, 80 edges, 80 squares, 40 cubes, 10 four-dimensional facets and the whole cube.

This is a computational illustration of a known identity. It makes no claim of a machine-checked Lean proof.
