"""Run with SageMath's Python.

Run the examples with `python Tutorial.py`. Add `--brr` to rerun the
optional BRR timing comparison for genera 2 and 3 with GAP's kbmag package.
"""

from argparse import ArgumentParser
from pathlib import Path
from time import perf_counter

import sage.all as sage
from sage.all import (
    CyclicPermutationGroup, GF, PermutationGroup, PermutationGroupElement,
    ZZ, libgap, log, matrix, prod, vector,
)
from sage.geometry.hyperplane_arrangement.affine_subspace import AffineSubspace
from sage.misc.persist import load as load_data
from sage.repl.load import load as load_source

ROOT = Path(__file__).resolve().parent
COMPANION = ROOT / "Companion_Files"
sage_globals = vars(sage).copy()
load_source(str(ROOT / "hom_reps.py"), sage_globals)
homology_representation = sage_globals["homology_representation"]


def hyperelliptic_example():
    """The genus-two hyperelliptic involution acts by minus the identity."""
    group = CyclicPermutationGroup(2)
    iota = group.gen()
    genus = 2
    generating_vector = 2 * (genus + 1) * [iota]
    representation = homology_representation(group, generating_vector, BR=ZZ, elms=[iota])
    assert representation[0] == -matrix.identity(2 * genus)
    print("Genus-two hyperelliptic involution acts by minus the identity.")


def geometric_mean_ratio(timings):
    return 10 ** (sum(log(ours / brr, 10) for ours, brr in timings).n() / len(timings))


def archived_timing_example():
    """Read the archived timings used in the paper."""
    timings = load_data(str(COMPANION / "BDH_vs_BRR_runtime_pairs_F2.sobj"))
    ratio = geometric_mean_ratio(timings)
    assert abs(ratio - 0.491021439041811) < 1e-12
    print(f"Archived geometric mean runtime ratio: {ratio}")


def theta_characteristic_example(p):
    """Compute the invariant theta characteristics of the modular curve X(p)."""
    f2 = GF(2)
    genus = (p + 2) * (p - 3) * (p - 5) // 24

    # Label x in F_p by x+1 and infinity by p+1. On this projective line,
    # translation x -> x+1 and inversion x -> -1/x generate PSL(2,p).
    translation = PermutationGroupElement([(x + 1) % p + 1 for x in range(p)] + [p + 1])
    inversion = PermutationGroupElement([p + 1] + [(-pow(x, -1, p)) % p + 1
                                                  for x in range(1, p)] + [1])
    group = PermutationGroup([translation, inversion])
    a = group(translation)
    c = group(inversion)
    b = a.inverse() * c
    generating_vector = [a, b, c]
    assert [element.order() for element in generating_vector] == [p, 3, 2]
    assert prod(generating_vector) == group.identity()

    reps, intersection = homology_representation(
        group, generating_vector, BR=f2, intersection_matrix=True, elms=[a, b]
    )
    _, change = intersection.symplectic_form()
    inverse_change = change.inverse()
    identity = matrix.identity(2 * genus, f2)

    # In a symplectic basis, the invariant characteristics are the common
    # solutions to the affine equations for the generators (Kallel and Sjerve).
    invariant = []
    for rep in reps:
        action = (change * rep * inverse_change).dense_matrix()
        shift = vector(f2, [sum(action[j, i] * action[j + genus, i] for j in range(genus))
                            for i in range(2 * genus)])
        equations = action - identity
        invariant.append(AffineSubspace(equations.solve_left(-shift), equations.kernel()))

    solutions = invariant[0].intersection(invariant[1])
    assert solutions and solutions.dimension() == 0
    characteristic = solutions.point()
    parity = sum(characteristic[i] * characteristic[i + genus] for i in range(genus))
    assert parity == 0
    print(f"X({p}), genus {genus}: one invariant theta characteristic, even parity.")


def compare_brr_timings():
    """Compare the two methods in genera 2 and 3. Requires GAP's kbmag."""
    if not libgap.LoadPackage("kbmag"):
        raise SystemExit("The BRR comparison requires the GAP package kbmag.")
    brr_globals = vars(sage).copy()
    load_source(str(COMPANION / "polyB.sage"), brr_globals)
    polygon_class = brr_globals["Poly"]

    def brr_representation(group, generating_vector, BR):
        polygon = polygon_class(group, generating_vector)
        return [polygon._representation(g).change_ring(BR) for g in polygon.generators]

    f2 = GF(2)
    timings = []
    for genus in range(2, 4):
        data = load_data(str(COMPANION / "invariant_generation_data"
                             / f"invariant_generation_data_g={genus}.sobj"))
        for entry in data:
            small_group = libgap.SmallGroup(*entry[1])
            group = PermutationGroup(gap_group=small_group.IsomorphismPermGroup().Image())
            generating_vector = entry[3]
            pair = []
            for method in (homology_representation, brr_representation):
                try:
                    start = perf_counter()
                    method(group, generating_vector, BR=f2)
                    pair.append(perf_counter() - start)
                except (ValueError, AttributeError) as error:
                    print(f"Could not time {method.__name__} for {entry[:-2]}: {error}")
                    break
            if len(pair) == 2:
                timings.append(pair)
    if not timings:
        raise SystemExit("No BRR timing pairs were collected.")
    print(f"New geometric mean runtime ratio: {geometric_mean_ratio(timings)}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--brr", action="store_true", help="also run the GAP kbmag timing comparison")
    args = parser.parse_args()
    hyperelliptic_example()
    archived_timing_example()
    for prime in (11, 13):
        theta_characteristic_example(prime)
    if args.brr:
        compare_brr_timings()
