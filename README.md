# Stable billiard orbits at the flat corner

Daniel Duncan

The [paper](ultra-obtuse-billiards.pdf) studies periodic billiard paths as both acute angles tend to zero. A reversible limit map and exact strip tests give a lower limiting area fraction above 60.3015% for triangles admitting a stable periodic orbit, with a cutoff on the larger acute angle. The [LaTeX source](ultra-obtuse-billiards.tex) includes the figures and bibliography.

The [verification files](anc/README.txt) reproduce the exact density and disk bounds, the figure bins, and the rational orbit examples and Halton sample. Use Python 3.10 or later with NumPy. From the repository root, run

```sh
cd anc
python -B refine_density.py
python -B check_limit.py
```
