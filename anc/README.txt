Stable billiard orbits at the flat corner
Daniel Duncan

Python 3.10 or later with NumPy. Run from this ancillary directory:

    python -B refine_density.py
    python -B check_limit.py

The first command certifies the four aspect-ratio bands in the paper.
It prints their exact volumes, their sum 165755527699/274877906944,
the disk bounds, and the 16 bin heights for the figure. The reported
percentages are rounded down. The command uses up to four processes and
may take several minutes. Use --jobs 1 to run it in a single process.

The default run uses the ranges [1/256,1/64], [1/64,1/8], [1/8,1/2],
and [1/2,1]. It uses the chart partition and grid sizes in the paper.
The low-ratio charts try shifts near the chart index, and the two
intermediate bands also try shifts near the complementary index.
The lowest band uses a necessary left-face test to omit impossible
word candidates. Every counted cell has strict integer Bernstein
sign checks. A union of integer index intervals counts overlaps
between the words once. The disk bounds use decreasing-weight
minima at the right boundaries of the recorded blocks.

Each family row in corner_words.json and mined_words.json holds a
name, cap offsets and fan descriptors. A descriptor (s,m,c) gives a
first side s and an offset c - 2*m*j. The same shift index j is used
across the row. The verifier tries both (s,m,c) and (3-s,m,c) for
each shifted family. Only the three bands up to rho = 1/2 use the
six four-leg rows under low_ratio_families in mined_words.json.
Fixed words list triples (d,s,ell) directly.
halton_words.json lists words at the 200 points specified in the
paper, in index order beginning at zero. Null entries lack a
witness. The density replay uses the original short sample words
up to 24 legs, omitting the entries marked as later additions.

The second command uses only the Python standard library. It checks
the displayed regular orbits, including the period-four cap return
with rotation vector (2,-8,4,-32), and the sample of 195 positive-width
Halton itineraries. The replay prints the indices and lengths of the
five additions to the 190 original words. It checks the displayed
four-step tail examples and two paired one-step drifts with the same
nonzero change in X. Its finite tail-lattice diagnostic decomposes
256 rational inputs (248 distinct phase triples) into cycles and
finds drifting cycles at 43 inputs.

The first grid used in the project can be replayed with
python -B corner_grid.py. It gives 940,541 cells on a 128 by 128 by
128 grid. For a quick pilot use --grid 16 --maximum-shift 4.
