# tridiagonal-signs

Count the strictly negative eigenvalues of a real symmetric tridiagonal
matrix with integer entries. No dependencies, no numerical tolerance.
Copy `tridiagonal_signs.py` into a Python 3.9+ project.

    >>> from tridiagonal_signs import negative_count, bounds
    >>> negative_count([3, 1, 3], [2, -2])
    1
    >>> bounds([3, 1, 3], [2, -2], [2, 2, 1])
    (1, 1)
    >>> negative_count([0, 0, 0, -1], [0, 1, 0])
    2
    >>> negative_count([], [])
    0

Supply the diagonal first, then the entries immediately above it.
The matrix below the diagonal is its reflection.

* `negative_count` uses the sign variations of successive leading
  determinants within each irreducible block. It skips zero terms and
  restarts at every zero coupling. There are linearly many integer
  operations; the determinants themselves can have linearly many bits.
* `bounds` provides an inclusive lower and upper bound without computing
  large determinants. It selects small negative principal minors separated
  by a spare row. These supply independent, mutually uncoupled negative
  directions. For the upper bound, choose a positive integer pivot target
  per row. A comparison matrix with pivots t has diagonal t[j] plus the
  squared preceding coupling divided by t[j-1] (just t[0] initially).
  Increasing each deficient diagonal to that value produces a positive
  definite matrix. Each increase removes at most one negative direction.
  The actual comparison uses integer cross-products.

Run `python -m unittest` and `python -m doctest README.md`. The tests use
an independent permutation expansion of the characteristic polynomial
for small matrices, including singular and disconnected cases. MIT.
