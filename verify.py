#!/usr/bin/env python3
"""Reproduce the finite checks for total dominator coloring of binary hypercubes."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def neighbors(vertex, dimension):
    return [vertex ^ (1 << bit) for bit in range(dimension)]


def radius_one_covered(code, dimension):
    covered = set(code)
    for vertex in code:
        covered.update(neighbors(vertex, dimension))
    return len(covered)


def totally_dominated(vertices, dimension):
    covered = set()
    for vertex in vertices:
        covered.update(neighbors(vertex, dimension))
    return len(covered)


def hamming_code(dimension):
    # The binary parity-check columns are numbered 1 through 2^r - 1.
    require((dimension & (dimension + 1)) == 0, "Invalid Hamming-code length")
    code = set()
    for vertex in range(1 << dimension):
        syndrome = 0
        for bit in range(dimension):
            if vertex & (1 << bit):
                syndrome ^= bit + 1
        if syndrome == 0:
            code.add(vertex)
    return code


def weight_pair_code(left_bits, right_bits, allowed_pairs):
    left_mask = (1 << left_bits) - 1
    return {
        vertex for vertex in range(1 << (left_bits + right_bits))
        if ((vertex & left_mask).bit_count(), (vertex >> left_bits).bit_count())
        in allowed_pairs
    }


def witt_cover():
    # The cyclic translates of these starter blocks form an S(4,5,11).
    starters = (
        (0, 1, 2, 3, 5), (0, 3, 5, 6, 7), (0, 1, 3, 6, 8),
        (0, 2, 4, 6, 7), (0, 1, 4, 5, 6), (0, 1, 3, 4, 7),
    )
    blocks = {
        sum(1 << ((i + shift) % 11) for i in starter)
        for starter in starters for shift in range(11)
    }
    four_subsets = Counter()
    for block in blocks:
        four_subsets.update(block ^ (1 << i) for i in range(11) if block & (1 << i))
    require(len(blocks) == 66 and len(four_subsets) == 330
            and set(four_subsets.values()) == {1}, "Witt-design check failed")

    # Cohen, Lobstein and Sloane, (34). The coordinate groups have sizes 6 and 5.
    base = blocks | weight_pair_code(6, 5, {(0, 1), (0, 2), (2, 0)})
    mask = (1 << 11) - 1
    return base | {mask ^ word for word in base}


def cylinder(vertices, dimension):
    return vertices | {vertex | (1 << dimension) for vertex in vertices}


def double_dimension(vertices, dimension):
    # In a pair (x,y), the first block x occupies the low d bits.
    even_first = [x for x in range(1 << dimension) if x.bit_count() % 2 == 0]
    return {x | ((x ^ word) << dimension) for x in even_first for word in vertices}


def valid_total_dominator_coloring(classes, neighborhoods):
    return all(any(part & ~hood == 0 for part in classes) for hood in neighborhoods)


def coloring_with_at_most(dimension, limit):
    """Exhaust properly colored partitions up to color renaming; return the first witness."""
    order = 1 << dimension
    hoods = [sum(1 << u for u in neighbors(v, dimension)) for v in range(order)]
    classes = []

    def search(vertex):
        if vertex == order:
            if valid_total_dominator_coloring(classes, hoods):
                return classes.copy()
            return None

        # No class can become smaller later. If all colors have already been
        # used, any vertex without an eligible class now makes this branch fail.
        if len(classes) == limit and not valid_total_dominator_coloring(classes, hoods):
            return None

        bit = 1 << vertex
        for color, part in enumerate(classes):
            if part & hoods[vertex]:
                continue
            classes[color] |= bit
            answer = search(vertex + 1)
            classes[color] ^= bit
            if answer is not None:
                return answer

        # Use the first unused color only: all unused color names are equivalent.
        if len(classes) < limit:
            classes.append(bit)
            answer = search(vertex + 1)
            classes.pop()
            if answer is not None:
                return answer
        return None

    return search(0)


def exact_small_colorings():
    results = []
    for dimension in range(1, 5):
        order = 1 << dimension
        for colors in range(1, order + 1):
            parts = coloring_with_at_most(dimension, colors)
            if parts is None:
                continue
            witness = [[x for x in range(order) if p & (1 << x)] for p in parts]
            require(len(witness) == colors, "A smaller coloring was skipped")
            # Verify the witness directly by vertex labels, separately from the search.
            color_of = {x: i for i, block in enumerate(witness) for x in block}
            require(len(color_of) == order, "Coloring does not cover the cube")
            for x in range(order):
                hood = set(neighbors(x, dimension))
                require(all(color_of[x] != color_of[u] for u in hood), "Improper coloring")
                require(any(set(block) <= hood for block in witness), "Undominated coloring")
            results.append({"dimension": dimension, "minimum_colors": colors,
                            "color_classes": witness})
            break
    return results


def four_active_unions(side):
    """Enumerate unions of four disjoint active classes covering the opposite side of Q5."""
    source = [x for x in range(32) if x.bit_count() % 2 == side]
    target = [x for x in range(32) if x.bit_count() % 2 != side]
    source_mask = sum(1 << x for x in source)
    target_mask = sum(1 << x for x in target)

    # Every active class occurs as a nonempty subset of some open neighborhood.
    witnesses = {}
    for x in target:
        hood = sum(1 << u for u in neighbors(x, 5))
        part = hood
        while part:
            witnesses[part] = witnesses.get(part, 0) | (1 << x)
            part = (part - 1) & hood
    choices = {x: [(part, seen) for part, seen in witnesses.items() if seen & (1 << x)]
               for x in target}

    unions = set()

    def search(slots, occupied, seen):
        if slots == 0:
            if seen == target_mask:
                unions.add(occupied)
            return
        missing = target_mask & ~seen
        if not missing or missing.bit_count() > 5 * slots:
            return
        # In every completion at least one remaining class witnesses this vertex.
        first_missing = (missing & -missing).bit_length() - 1
        for part, witnessed in choices[first_missing]:
            if not occupied & part:
                search(slots - 1, occupied | part, seen | witnessed)

    search(4, 0, 0)
    return source_mask, unions


def check_q5_optimum(total_set):
    # Four classes on each side are needed even with no disjointness restriction:
    # each nonempty class has at most five witnesses and each side has 16 vertices.
    even, even_unions = four_active_unions(0)
    odd, odd_unions = four_active_unions(1)
    # With at most nine colors and no inactive class, some whole side must be
    # partitioned into four active classes.
    require(even not in even_unions and odd not in odd_unions,
            "An all-active coloring needs further investigation")
    # With one inactive class, that class contains both sides' leftovers.
    compatible = 0
    for occupied in even_unions:
        leftover = [x for x in range(32) if ((even & ~occupied) >> x) & 1]
        adjacent = {u for x in leftover for u in neighbors(x, 5)}
        adjacent_mask = sum(1 << u for u in adjacent)
        for other in odd_unions:
            if not adjacent_mask & (odd & ~other):
                compatible += 1
    require(compatible == 0, "A nine-color partition was found")

    classes = [{x} for x in sorted(total_set)]
    classes.extend({x for x in range(32) if x not in total_set and x.bit_count() % 2 == side}
                   for side in (0, 1))
    require(len(classes) == 10 and all(classes), "Q5 upper witness has wrong size")
    for x in range(32):
        hood = set(neighbors(x, 5))
        own = next(part for part in classes if x in part)
        require(not (own & hood) and any(part <= hood for part in classes),
                "Q5 upper witness is not a total dominator coloring")
    return {"minimum_colors": len(classes),
            "four_class_union_counts_by_parity": [len(even_unions), len(odd_unions)],
            "four_class_union_sizes": sorted({a.bit_count() for a in even_unions | odd_unions}),
            "compatible_pairs_for_one_inactive_class": compatible,
            "color_classes": [sorted(part) for part in classes]}


def check_large_q6_independent_sets():
    """Enumerate possible occupied matching fibers for an independent set of size at least 30."""
    counts = {}
    for holes in range(3):
        assignments = 0
        for missing in combinations(range(32), holes):
            fibers = set(range(32)).difference(missing)
            first = min(fibers)
            side_choice = {first: 0}
            stack = [first]
            while stack:
                x = stack.pop()
                for u in neighbors(x, 5):
                    if u not in fibers:
                        continue
                    if u not in side_choice:
                        side_choice[u] = 1 - side_choice[x]
                        stack.append(u)
                    else:
                        require(side_choice[u] != side_choice[x], "Fiber choices disagree")
            require(len(side_choice) == len(fibers), "A punctured Q5 is disconnected")
            # A connected set of fibers admits precisely two alternating choices.
            for flip in (0, 1):
                selected = {x | ((y ^ flip) << 5) for x, y in side_choice.items()}
                require(len({x.bit_count() % 2 for x in selected}) == 1, "Mixed-parity set")
                assignments += 1
        counts[str(32 - holes)] = assignments
    return {"independent_sets_by_size": counts, "mixed_parity_sets": 0}


def make_report():
    codes = {3: hamming_code(3), 5: weight_pair_code(2, 3, {(0, 0), (0, 3), (1, 0), (2, 2)}),
             6: weight_pair_code(3, 3, {(0, 1), (1, 3), (2, 0), (3, 2)}),
             7: hamming_code(7), 11: witt_cover()}
    codes[4] = cylinder(codes[3], 3)
    codes[8] = cylinder(codes[7], 7)
    expected_sizes = {3: 2, 4: 4, 5: 7, 6: 12, 7: 16, 8: 32, 11: 192}
    covers, td_sets, witnesses = [], {}, []
    for length, expected_size in expected_sizes.items():
        code = codes[length]
        require(len(code) == expected_size, f"Wrong code size at length {length}")
        covered = radius_one_covered(code, length)
        require(covered == 1 << length, f"A radius-one ball was missed at length {length}")
        covers.append({"length": length, "size": len(code), "covered": covered,
                       "words_as_integers": sorted(code)})
        dimension = length + 1
        td_sets[dimension] = cylinder(code, length)

    for dimension, witness in sorted(td_sets.items()):
        covered = totally_dominated(witness, dimension)
        require(covered == 1 << dimension, f"Total domination failed in Q_{dimension}")
        witnesses.append({"dimension": dimension, "witness_size": len(witness),
                          "covered_by_open_neighborhoods": covered})

    doubling = []
    for dimension in range(4, 9):
        even_set = double_dimension(td_sets[dimension], dimension)
        even_dim = 2 * dimension
        require(len(even_set) == (1 << (dimension - 1)) * len(td_sets[dimension]),
                f"Doubling size failed at dimension {dimension}")
        for final_dim, final_set in ((even_dim, even_set), (even_dim + 1, cylinder(even_set, even_dim))):
            require(totally_dominated(final_set, final_dim) == 1 << final_dim,
                    f"Lift failed in Q_{final_dim}")
            doubling.append({"source_dimension": dimension, "target_dimension": final_dim,
                             "witness_size": len(final_set), "vertices_checked": 1 << final_dim})

    # Report actual upper bounds on density for the initial interval. Bounds for
    # later dimensions can be propagated without materializing the larger cubes.
    densities = {}
    seeds = []
    for dimension in range(8, 16):
        start = 8 if dimension <= 11 else 12
        size = len(td_sets[start]) << (dimension - start)
        density = Fraction(size, 1 << dimension)
        densities[dimension] = density
        ratio = (dimension + 1) * density
        require(ratio <= Fraction(3, 2), f"Initial density failed at {dimension}")
        seeds.append({"dimension": dimension, "witness_size": size,
                      "normalized_bound": str(ratio)})

    for dimension in range(16, 65):
        densities[dimension] = densities[dimension // 2] / 2
        require((dimension + 1) * densities[dimension] <= Fraction(3, 2),
                f"Propagated density failed at {dimension}")

    derived_values = [{"dimension": d, "total_domination_number": 2 * len(codes[d - 1]),
                       "total_dominator_chromatic_number": 2 * len(codes[d - 1]) + 2}
                      for d in range(4, 10)]
    return {"closed_ball_cover_witnesses": covers, "total_domination_witness_checks": witnesses,
            "direct_optimal_coloring_search": exact_small_colorings(),
            "independent_Q5_coloring_enumeration": check_q5_optimum(td_sets[5]),
            "exceptional_Q6_independent_sets": check_large_q6_independent_sets(),
            "dimension_lift_checks": doubling, "density_induction_base": seeds,
            "last_dimension_arithmetically_checked": max(densities),
            "exact_values_from_the_theorem_and_published_domination_numbers": derived_values}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare against the committed results.json")
    args = parser.parse_args()
    output = json.dumps(make_report(), indent=2, ensure_ascii=False) + "\n"
    if args.check:
        reference = Path(__file__).with_name("results.json").read_text(encoding="utf-8")
        require(reference == output, "Regenerated output differs from results.json")
        print("All checks passed. The regenerated output matches results.json.")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
