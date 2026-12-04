# Parameter-set format

ChargeFW's parameter sets are JSON files installed with ChargeFW; the
[parameter-set reference](parameter-sets.md) lists them. This page describes the file format and how a
parameter set matches atoms and bonds, for people who write or check parameter sets. The command line
uses the installed sets. Python and C++ can also load your own files, as described in [Methods and
parameter sets](../interfaces/python.md#methods-and-parameter-sets) for Python and for
[C++](../interfaces/cpp.md#methods-and-parameter-sets).

A parameter set holds the values for one method. The method determines which common, atom, and bond
parameter names must be present. Before a calculation, ChargeFW checks the required names and matches
the atoms and bonds that need parameters to entries in the set, as described below. Atoms kept as
[fixed ions](../guide/fixed-ions.md) are not matched.

## Document structure

```json
{
  "metadata": {
    "id": "example",
    "method": "sqeqp",
    "name": "Example",
    "publication": "10.0000/example",
    "notes": "Optional provenance",
    "priority": 0
  },
  "common": {
    "names": ["scale"],
    "values": [1.0]
  },
  "atom": {
    "names": ["electronegativity", "hardness", "width", "q0"],
    "data": [
      {
        "key": {"element": "C", "classifier": "hbo", "type": "1"},
        "values": [5.0, 10.0, 1.0, 0.0]
      }
    ]
  },
  "bond": {
    "names": ["kappa"],
    "data": [
      {
        "key": {
          "atoms": [
            {"element": "C", "classifier": "hbo", "type": "1"},
            {"element": "O", "classifier": "hbo", "type": "1"}
          ],
          "bond": {"classifier": "bo", "type": "1"}
        },
        "values": [0.5]
      }
    ]
  }
}
```

`metadata.id` and `metadata.method` are required. The non-empty ID names the parameter set, not the
file name, and no two loaded parameter sets may share it. `name`, `publication`, `notes`, and
`priority` are optional. `priority` is an integer from `0` to `65535`; automatic selection tries
sets with a higher priority first, and orders sets with equal priority by their ID. The optional
`format_version` is `1`, the version this page describes, and the default; a file with another
version is refused.

`common`, `atom`, and `bond` are optional. Each has a `names` array that gives the order of its
`values`: every `values` array has one finite number for each name, in that order. A name may appear
only once in its section.

`metadata` may hold members not described on this page, such as your own notes; ChargeFW ignores
them. Anywhere else, a member not described here is an error, and so is a parameter name the method
does not use: a set is refused rather than calculated without values it contains.

## Atom parameters

Each `atom.data` entry has an atom key and a values array:

```json
{
  "key": {"element": "C", "classifier": "bonded", "type": "CNO"},
  "values": [2.6846, 1.571, 0.5771, 0.8167]
}
```

The key fields are all required:

- `element` is a supported element symbol, or `"*"` to match every element.
- `classifier` selects how ChargeFW derives the atom's `type`.
- `type` is the expected string produced by that classifier.

## Bond parameters

Each `bond.data` entry uses two atom keys and one bond key:

```json
{
  "key": {
    "atoms": [
      {"element": "C", "classifier": "bonded", "type": "CNO"},
      {"element": "N", "classifier": "bonded", "type": "CCH"}
    ],
    "bond": {"classifier": "bo", "type": "1"}
  },
  "values": [0.5]
}
```

`atoms` has exactly two atom keys, and a bond matches the entry with its atoms in either order.
`bond` needs `classifier` and `type`, which describe the bond itself.

Some bond parameters belong to one of the two atoms. ABEEM applies `D` to the atom with the higher
atomic number, or with the lower atom index when both are the same element, and `C` to the other
one, whatever the order of the keys.

## Classifiers

Atom keys support these classifiers:

| Classifier | Derived type | Example |
| --- | --- | --- |
| `plain` | Always `"*"` | `{"element": "O", "classifier": "plain", "type": "*"}` |
| `hbo` | The highest order of the atom's bonds, as a string; `"0"` for an atom without bonds | An atom with a double bond has type `"2"` |
| `bonded` | The element symbols of the bonded atoms, one per bond, in alphabetical order; `""` for an atom without bonds | Carbon bonded to C, N, and O has type `"CNO"`; a methyl carbon bonded to another carbon `"CHHH"` |
| `degree` | The number of bonded atoms, as a string; `"0"` for an atom without bonds | Carbon bonded to C, N, and O has type `"3"`; a methyl carbon `"4"` |
| `group` | The ionized group the atom belongs to, from connectivity alone (explicit hydrogens): `"carboxylate"` (a terminal O on a C with three neighbors, two of them terminal O: also the CO₂⁻ of a carbamate or bicarbonate anion, but not carbonate, whose C has three terminal O), `"guanidinium"` (an N with three neighbors on a C bonded to three such N, as in arginine), or `"thiolate"` (a terminal S on a C with four neighbors and no other terminal S, as in deprotonated cysteine). An atom in no group, including the groups' central carbons, has no type, so no `group` entry matches it and it falls through to the entries behind; a `group` key must name a group | Both oxygens of a carboxylate have type `"carboxylate"` whichever oxygen the input charges; the oxygens of a carboxylic acid, the sulfur of a thiol, and a thiocarbonyl sulfur match no `group` entry |

The list of groups can grow in later versions. A parameter set that has no entry for a newly added
group is unaffected: the group's atoms fall through to the same entries as before, so every atom
selects the same entry. Names this version does not know are read and written unchanged and match no atom;
a later version that knows such a name matches its atoms.

Bond keys support these classifiers:

| Classifier | Derived type | Example |
| --- | --- | --- |
| `plain` | Always `"*"` | `{"classifier": "plain", "type": "*"}` |
| `bo` | Bond order as `"1"`, `"2"`, or `"3"` | A double bond has type `"2"` |
| `coordination` | Always `"*"`; matches only [coordination bonds](#coordination-bonds) | `{"classifier": "coordination", "type": "*"}` |

A `plain` or `coordination` key must have the type `"*"`; any other type is an error when the file is
loaded. `bonded`
uses only the elements of the bonded atoms, not bond orders or formal charges.

### Coordination bonds

Bond entries with the `coordination` classifier are for the
[coordination bonds](formats.md#metal-coordination) that a structure file records, such as a zinc
bound to a cysteine sulfur. Only these entries match coordination bonds, and they never match an
ordinary bond. Their atom keys work as for any bond entry and use the atom's ordinary bonds only: a
metal without ordinary bonds has `hbo` type `"0"` and `bonded` type `""`. Only SQE, SQE+q0, and
SQE+qp accept a set with such entries; the [other methods](../guide/methods.md#coordination-bonds)
reject it.

A coordination bond that no entry matches is left out of the calculation, as in a set without such
entries; it is not an error and is not missing. So is one with an atom that is a selected
[fixed ion](../guide/fixed-ions.md): the ion stays fixed.

## Entry selection

ChargeFW goes through the entries in the order of `data` and uses the first one that matches. Put a
more specific key before a broader one to give it precedence. Repeated or overlapping keys are
allowed; a later entry that also matches is not used.

## Strict and permissive matching

Strict matching is the default. With permissive matching (`parameter_matching="permissive"` in
Python, `--parameter-matching permissive` on the command line), an atom or bond that no entry matches tries again with
its `hbo` or `bo` type lowered by one: an atom with a double bond, type `"2"`, can then use an entry
for `"1"`, and a triple bond an entry for `"2"`. An atom without bonds, type `"0"`, can use an entry
for `"1"`. `plain` and `bonded` keys match the same way in both modes.
