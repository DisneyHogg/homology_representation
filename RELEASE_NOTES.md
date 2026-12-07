# SageMath 10.10 compatibility release

## Changes

- Use SageMath's LibGAP conversion for the group and its cyclic subgroups when computing coset actions.
- Use an integer face count when constructing the diagonal matrix for the intersection form.
- Replace the notebook with `Tutorial.py`, which runs the examples and reads the archived timings. The BRR timing comparison is available via `--brr`.

The callable interface and homology algorithm are unchanged.

## Verification

Verified with SageMath 10.10 in the conda environment `sagemath-cyclepainter`.

- All six doctests in `hom_reps.py` passed using `conda run -n sagemath-cyclepainter python -m sage.doctest hom_reps.py`.
- `conda run -n sagemath-cyclepainter python Tutorial.py` passed. The genus-two hyperelliptic involution gave `-I` over the integers. The archived timings reproduced the saved statistic, approximately 0.491021439041811. Each of the modular curves `X(11)` and `X(13)` had one even invariant theta characteristic.
- Additional checks passed for the integral intersection form, the hyperelliptic example with consistency checking enabled, and reduction of the involution to the identity over `GF(2)`.

The BRR comparison using `kbmag` was not performed for this release. SageMath versions other than 10.10 were not tested for this release.

The earlier release for SageMath 9.7 and 9.8 is [`v0.0.0`](https://github.com/DisneyHogg/homology_representation/tree/v0.0.0).

## AI assistance

OpenAI Codex (GPT-6) assisted with reviewing the branch, making the SageMath compatibility edits, converting the tutorial to Python, running the checks, and drafting these notes and the installation instructions. The exact model identifier was unavailable in the session.
