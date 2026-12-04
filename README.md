# Stable billiard orbits at the flat corner

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24766235.svg)](https://doi.org/10.5281/zenodo.24766235) · [CC BY 4.0](LICENSE)

**Keywords** · Triangular billiards, stable periodic orbits, orbit tiles, unfolding, interval certification, obtuse triangles, polygonal billiards, dynamical systems, piecewise affine map, limiting density

[Paper (PDF)](ultra-obtuse-billiards.pdf) · [LaTeX source](ultra-obtuse-billiards.tex) · [Verification files](anc/README.txt)

## Abstract

Let α ≤ β be the two smaller angles of an obtuse triangle. Among triangles with 0 &lt; α ≤ β ≤ b, the lower limiting area fraction that admits a stable periodic billiard orbit is at least 165755527699/274877906944 &gt; 3/5 as b → 0. The same certificate gives more than 55% for shrinking Euclidean disks in either the two acute angles or the plane of all three angles. The bound comes from a limit of alternating fans at the two acute vertices. A fan may have arbitrarily many reflections, but only its first and last rays of each parity enter the strip test. The resulting map is piecewise affine and admits an exact test for which limiting itineraries persist in finite triangles.

## Main results

**Theorem 1.** Let 0 &lt; α ≤ β be the two smaller angles of an obtuse triangle, Δ<sub>b</sub> = {(α, β) : 0 &lt; α ≤ β ≤ b}, and S be the set of triangles admitting a stable periodic billiard orbit. Then

lim inf<sub>b ↓ 0</sub> |S ∩ Δ<sub>b</sub>| / |Δ<sub>b</sub>| ≥ 165755527699 / 274877906944 &gt; 0.603015.

**Corollary.** Let γ = π − α − β. In the ordered sector 0 &lt; α ≤ β, the lower limiting density lim inf<sub>b ↓ 0</sub> |S ∩ E<sub>b</sub>| / |E<sub>b</sub>| satisfies the following bounds for shrinking Euclidean disk cutoffs E<sub>b</sub>:

| Cutoff | Lower bound |
| --- | --- |
| α<sup>2</sup> + β<sup>2</sup> ≤ b<sup>2</sup> | 57.0306% |
| α<sup>2</sup> + β<sup>2</sup> + (γ − π)<sup>2</sup> ≤ b<sup>2</sup> | 55.2796% |

## Reproducing the verification

Python 3.10 or newer and NumPy. `check_limit.py` uses only the standard library.

```sh
python -m pip install numpy
```

Run from the repository root.

```sh
cd anc
python -B refine_density.py
python -B check_limit.py
```

The density replay prints the exact sum `165755527699/274877906944`, the disk bounds, and the 16 figure bins. The ancillary guide reports that it may take several minutes. Add `--jobs 1` to `refine_density.py` to use a single process. The limit replay confirms positive widths for 195 of the 200 Halton itineraries.

## Repository contents

| File | Contents |
| --- | --- |
| [ultra-obtuse-billiards.pdf](ultra-obtuse-billiards.pdf) · [ultra-obtuse-billiards.tex](ultra-obtuse-billiards.tex) | Manuscript and LaTeX source |
| [anc/refine_density.py](anc/refine_density.py) | Exact four-band density certificate for Theorem 1, the disk corollary, and the figure bins |
| [anc/check_limit.py](anc/check_limit.py) | Limit-map orbit examples and exact Halton sample replay |
| [anc/corner_grid.py](anc/corner_grid.py) | Original exploratory grid calculation |
| [anc/corner_words.json](anc/corner_words.json) | Fixed words and shifted families for the density replay |
| [anc/mined_words.json](anc/mined_words.json) | Additional shifted families and fixed words |
| [anc/halton_words.json](anc/halton_words.json) | Orbit words for the 200 Halton sample points |
| [anc/README.txt](anc/README.txt) | Detailed verification instructions |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.24766235). Verification code and data are also covered by [CC BY 4.0](LICENSE).

```bibtex
@misc{duncan2026flatcorner,
  author       = {Duncan, Daniel},
  title        = {{Stable billiard orbits at the flat corner}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24766235},
  url          = {https://doi.org/10.5281/zenodo.24766235},
  keywords     = {Triangular billiards, stable periodic orbits, orbit tiles, unfolding, interval certification, obtuse triangles, polygonal billiards, dynamical systems, piecewise affine map, limiting density},
  copyright    = {Creative Commons Attribution 4.0 International}
}
```

## Related work by the author

[Stable billiard orbits on the 112.5° line](https://github.com/Vexpatrix/barrier-112-5-billiards) · [Hard-ball collisions beyond a single packing](https://github.com/Vexpatrix/ball-collisions)
