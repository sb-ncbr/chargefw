"""Inspect the normalized molecules imported by ChargeFW.

Run with: python inspect_molecules.py input.sdf --format sdf --classifier bonded
"""

import argparse
from collections import Counter
from pathlib import Path

import chargefw
from chargefw.io import BondStrategy, ConformerSelection, InputFormat, RecordSelection

CLASSIFIERS = ("plain", "hbo", "bonded", "degree", "group")


def atom_types(molecule: chargefw.Molecule, classifier: str) -> list[tuple[str, str | None]]:
    """Return the element and classifier type of every atom, following the parameter-set format.

    The group classifier gives no type (None) to an atom outside every group.
    """

    symbols = [chargefw.periodic_table[number].symbol for number in molecule.atomic_numbers]
    neighbors: list[list[int]] = [[] for _ in symbols]
    highest_order = [0] * len(symbols)
    for first, second, order in molecule.bonds:
        neighbors[first].append(int(second))
        neighbors[second].append(int(first))
        highest_order[first] = max(highest_order[first], int(order))
        highest_order[second] = max(highest_order[second], int(order))

    degree = [len(bonded) for bonded in neighbors]

    def group(atom: int) -> str | None:
        """Carboxylate O, guanidinium N, or thiolate S, from the bonded atoms alone."""
        if symbols[atom] == "O" and degree[atom] == 1:
            carbon = neighbors[atom][0]
            terminal_oxygens = sum(
                symbols[other] == "O" and degree[other] == 1 for other in neighbors[carbon]
            )
            if symbols[carbon] == "C" and degree[carbon] == 3 and terminal_oxygens == 2:
                return "carboxylate"
        if symbols[atom] == "N" and degree[atom] == 3:
            for carbon in neighbors[atom]:
                nitrogens = sum(
                    symbols[other] == "N" and degree[other] == 3 for other in neighbors[carbon]
                )
                if symbols[carbon] == "C" and degree[carbon] == 3 and nitrogens == 3:
                    return "guanidinium"
        if symbols[atom] == "S" and degree[atom] == 1:
            carbon = neighbors[atom][0]
            terminal_sulfurs = sum(
                symbols[other] == "S" and degree[other] == 1 for other in neighbors[carbon]
            )
            if symbols[carbon] == "C" and degree[carbon] == 4 and terminal_sulfurs == 1:
                return "thiolate"
        return None

    types: list[str | None]
    if classifier == "plain":
        types = ["*"] * len(symbols)
    elif classifier == "hbo":
        types = [str(order) for order in highest_order]
    elif classifier == "bonded":
        types = ["".join(sorted(symbols[other] for other in bonded)) for bonded in neighbors]
    elif classifier == "degree":
        types = [str(len(bonded)) for bonded in neighbors]
    elif classifier == "group":
        types = [group(atom) for atom in range(len(symbols))]
    else:
        raise ValueError(f"unknown classifier {classifier!r}")
    return list(zip(symbols, types))


def inspect_molecules(
    input_path: str | Path,
    *,
    input_format: InputFormat,
    selection: RecordSelection = "all",
    bonds: BondStrategy | None = None,
    conformers: ConformerSelection = "all",
    classifier: str | None = None,
) -> None:
    """Print source identities, dimensions, formal charges, and optional atom-type counts."""

    molecules = chargefw.io.read(
        input_path,
        format=input_format,
        selection=selection,
        bonds=bonds,
        conformers=conformers,
    )
    print(f"Collection: {molecules.name or '<unnamed>'} ({len(molecules)} molecule(s))")

    for index, molecule in enumerate(molecules):
        print(
            f"[{index}] record={molecule.record_index} id={molecule.record_id!r} "
            f"name={molecule.name!r}"
        )
        print(
            f"    atoms={molecule.atom_count} bonds={molecule.bond_count} "
            f"conformers={molecule.conformer_count} "
            f"formal_charge={int(molecule.formal_charges.sum())}"
        )
        print(f"    conformer_names={molecule.conformer_names!r}")
        if classifier is None:
            continue
        counts = Counter(atom_types(molecule, classifier))
        for (symbol, atom_type), count in sorted(
            counts.items(), key=lambda item: (item[0][0], item[0][1] is None, item[0][1] or "")
        ):
            # An empty type (an atom without bonds) is quoted to keep it visible; an atom outside
            # every group has no group type.
            shown_type = "(none)" if atom_type is None else atom_type or '""'
            print(f"    {symbol:<3} {classifier}={shown_type}: {count}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--format", choices=chargefw.io.INPUT_FORMATS, required=True)
    parser.add_argument(
        "--selection", choices=("all", "polymers-and-ligands", "polymers"), default="all"
    )
    parser.add_argument("--bonds", choices=("none", "explicit", "templates", "hybrid"))
    parser.add_argument("--conformers", choices=("first", "all"), default="all")
    parser.add_argument("--classifier", choices=CLASSIFIERS, help="Count atoms by classifier type")
    arguments = parser.parse_args()
    inspect_molecules(
        arguments.input,
        input_format=arguments.format,
        selection=arguments.selection,
        bonds=arguments.bonds,
        conformers=arguments.conformers,
        classifier=arguments.classifier,
    )


if __name__ == "__main__":
    main()
