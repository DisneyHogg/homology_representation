# Action of Riemann surface automorphisms on homology.
This repository contains Sage code developed for the paper [Explicit Homology Representation for Finite Groups Acting on Riemann Surfaces](https://arxiv.org/abs/2606.13922), written by myself and S. Allen Broughton.

Given a generating vector for a group $G$ acting on a Riemann surface $S$ with quotient genus 0, the function `homology_representation` computes the representation of $G$ acting on $H_1(S; R)$ for appropriate rings $R$.

`Tutorial.py` demonstrates how the code may be used. The folder `Companion_Files` contains files used in the tutorial, including the method of BRR, precomputed files listing all topologically inequivalent generating vectors acting in genus $2 \leq \sigma \leq 12$, and the comparison of runtimes referred to in the paper.

## Installation and compatibility

Version `v1.0.0` was verified with SageMath 10.10. For SageMath 9.7 and 9.8, use the previous release, [`v0.0.0`](https://github.com/DisneyHogg/homology_representation/tree/v0.0.0).

Download or clone the source. Start SageMath from the repository directory and run `load("hom_reps.py")`. You can also load that file by absolute path in an existing Sage session.

From the repository directory, run the tutorial with SageMath's Python.

```bash
python Tutorial.py
```

The script runs the hyperelliptic and theta-characteristic examples and reads the archived timing data. To also rerun the BRR timing comparison for genera 2 and 3, install `kbmag` in SageMath's GAP installation and pass `--brr` after `Tutorial.py`.

See [the release notes](RELEASE_NOTES.md) for the verification record.

## Acknowledgements
Not all the code contained in this repository is written by me. I had no part in writing `polyB.sage`; this was programmed by [Antonino Behn and Anita Rojas](https://github.com/rojas-ani/sage-routines) for the paper [*Adapted hyperbolic polygons and symplectic representations for group actions on Riemann surfaces*](https://doi.org/10.1016/j.jpaa.2012.06.030) by Antonio Behn, Rubí E. Rodríguez and Anita M. Rojas. I have included it here for ease of access, as I use it for comparison.

