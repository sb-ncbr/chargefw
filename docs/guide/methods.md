# Methods and parameter sets

A method is an empirical charge model, such as EEM or PEOE. Most methods also need a parameter set: the
element-specific values that the authors of a method, or later studies, fitted to reproduce a chosen
kind of reference charges, for example B3LYP/6-31G* NPA charges. ChargeFW includes 20 methods; the
[parameter-set reference](../reference/parameter-sets.md) lists the sets with
their publications. All methods calculate charges of finite molecules; periodic systems such as
crystals are outside their scope.

## Choosing a method

If you know which reference charges you need, choose the method and the parameter set fitted to them,
and name both. On the command line:

```bash
chargefw calculate --method eem --parameter-set EEM_Cheminf_b3lyp_npa molecule.sdf output
```

In Python:

```python
result = chargefw.calculate(molecules, method="eem", parameter_set="EEM_Cheminf_b3lyp_npa")
```

ChargeFW calculates exactly what you name. If the method or the parameter set cannot handle your
molecules, the calculation fails and reports why; ChargeFW does not switch to another model.

If you name nothing, or only the method, ChargeFW chooses for you. It tries the methods in the order of
the [table below](#available-methods) and, for each method, its parameter sets in the order of the
parameter-set reference. It uses the first combination that applies to every molecule in the
calculation, so all molecules get charges from the same model. The result records which method and
parameter set were used.

Some methods are included for their place in the history of empirical charges and for studying how
the models work, but their charges are not recommended for general use. The table marks the
recommended methods. Automatic selection uses only those. To use another method, name it, or let
automatic selection consider every method with `--method-scope all` on the command line, or
`method_scope="all"` in Python.

To see why a method or parameter set was not used, without calculating anything:

```bash
chargefw applicability molecule.sdf
```

In Python, `chargefw.assess()` returns the combinations of method and parameter set that apply, and
in `rejections` the reason for each one that does not; see
[Python](../interfaces/python.md#assessing-before-calculating).

When a parameter set is rejected because a few atoms of a large structure have no matching entry,
for example the oxygen of a water molecule without its hydrogens, [permissive
matching](../reference/parameter-format.md#strict-and-permissive-matching) lets those atoms use the
entry for the next lower bond order, and an atom without bonds the entry for single bonds:
`parameter_matching="permissive"` in Python, or `--parameter-matching permissive` on the command
line. The values were not fitted for those atoms, so their charges, and with methods that couple
every atom such as EEM the charges near them, are less reliable. To leave out the water instead,
read the structure with `--selection polymers-and-ligands`, or `selection="polymers-and-ligands"` in
Python.

`chargefw parameters --method METHOD` lists the parameter sets of a method, and
`chargefw parameters ID --keys` the atom and bond types a set has values for.

A new ChargeFW release can add parameter sets and so change what automatic selection picks. Name the
method and the parameter set whenever results must stay the same between releases.

## Available methods

The table lists the methods in the order automatic selection tries them. **Coordinates** shows whether
the method needs 3D coordinates; methods that do produce one set of charges per conformer. **Bonds**
marks methods that use the bonds of the molecule; ChargeFW refuses them for a molecule of several
atoms without bonds. For SQE, SQE+q0, and SQE+qp, [coordination bonds](#coordination-bonds) that the
parameter set has entries for count as bonds. The methods with a blank **Bonds** column use only
atoms and coordinates, so bonds matter for them only through parameter sets whose atom types depend
on bonds.
**Parameter sets** gives the number of bundled sets; methods marked "built-in" use element properties
included in ChargeFW instead. **Cutoff/cover** marks methods that can run the approximations for
[large structures](large-structures.md), and **Fixed ions** those that accept
[fixed ions](fixed-ions.md). **Time** is the calculation cost for $n$ atoms and $m$ bonds.
**Recommended** marks the methods whose charges are recommended for general use; automatic selection
uses only these.

| Method | ID | Coordinates | Bonds | Parameter sets | Cutoff/cover | Fixed ions | Time | Recommended |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| [SQE+qp](#sqeqp) | `sqeqp` | yes | yes | 3 | yes | yes | $O(m^3)$ | yes |
| [EEM](#eem) | `eem` | yes | | 28 | yes | yes | $O(n^3)$ | yes |
| [ABEEM](#abeem) | `abeem` | yes | yes | 1 | yes | | $O((n+m)^3)$ | yes |
| [SFKEEM](#sfkeem) | `sfkeem` | yes | | 1 | yes | | $O(n^3)$ | yes |
| [QEq](#qeq) | `qeq` | yes | | 1 | yes | | $O(n^3)$ | yes |
| [SMP/QEq](#smpqeq) | `smpqeq` | yes | | 1 | | | $O(n^3)$ | |
| [EQeq](#eqeq) | `eqeq` | yes | | built-in | yes | | $O(n^3)$ | yes |
| [EQeq+C](#eqeqc) | `eqeqc` | yes | | 2 | yes | | $O(n^3)$ | yes |
| [DelRe](#delre) | `delre` | | yes | 1 | | | $O(n^3)$ | |
| [PEOE](#peoe) | `peoe` | | yes | 1 | | | $O(n + m)$ | yes |
| [MPEOE](#mpeoe) | `mpeoe` | | yes | 1 | | | $O(n + m)$ | yes |
| [GDAC](#gdac) | `gdac` | yes | yes | 1 | | | $O(n + m)$ | |
| [SQE](#sqe) | `sqe` | yes | yes | 3 | yes | yes | $O(m^3)$ | yes |
| [SQE+q0](#sqeq0) | `sqeq0` | yes | yes | 3 | yes | yes | $O(m^3)$ | yes |
| [MGC](#mgc) | `mgc` | | yes | built-in | | | $O(n^3)$ | yes |
| [KCM](#kcm) | `kcm` | | yes | 2 | | | $O(n^3)$ | yes |
| [TSEF](#tsef) | `tsef` | | yes | 1 | | | $O(n^3)$ | yes |
| [DENR](#denr) | `denr` | | yes | 1 | | | $O(n^3)$ | yes |
| [Charge2](#charge2) | `charge2` | | yes | 1 | | | $O(n + m)$ | |
| [VEEM](#veem) | `veem` | | | built-in | | | $O(n)$ | |

Two further IDs are not charge models: `formal` returns the formal charges of your input unchanged, and
`dummy` returns zero for every atom. Automatic selection never uses them; name them to use them.

`chargefw methods METHOD` on the command line, or `chargefw.methods["METHOD"]` in Python, shows a
method's options and their defaults. Options belong to the method you name: set one with
`method="peoe", method_options={"iters": 8}` in Python, or `--method peoe --method-option iters=8`
on the command line; see
[Choosing the model](../interfaces/cli.md#choosing-the-model) and
[Calculating charges](../interfaces/python.md#calculating-charges).

## Method descriptions

The symbols used throughout: $q_i$ stands for the charge on the $i$th atom, $Q$ is the total charge of
the molecule, $N$ is the number of atoms, and $R_{i,j}$ is the distance between atoms $i$ and $j$ in Å.

A bonded part is a group of atoms joined by bonds that has no bond to the rest of the input, such as
each ion of a salt, or a protein chain, a ligand, or a water molecule in a structure. Several
methods move charge only along bonds, so each bonded part keeps its total charge.

### Coordination bonds

SQE, SQE+q0, and SQE+qp also move charge along the [coordination bonds](../reference/formats.md#metal-coordination)
that the input records, when the parameter set has
[entries for them](../reference/parameter-format.md#coordination-bonds). A metal ion and its ligands
are then one bonded part, and charge moves between them. Coordination bonds without an entry are left
out, as with the bundled sets, which have no such entries: the ion is then a bonded part of its own,
which keeps its formal charge in SQE+q0 and SQE+qp and which SQE rejects when that charge is not
zero. The other
methods do not use coordination bonds and reject a parameter set with entries for them. Cutoff and
cover [treat them as bonds](large-structures.md#how-cutoff-and-cover-work), and a
[fit](../interfaces/fitting.md#making-a-template) can include their entries.

Each description explains the method as published. **When to use** follows for methods whose charges
are not recommended for general use, and **In ChargeFW** gives the options, what the molecule must
satisfy, and where ChargeFW differs from the publication.

Methods derived from one another are kept together. Such families follow the year of their first
method, and the methods within a family follow their own years.

The figure shows the families by year of publication; a line joins a method to the one it derives
from. Select a method to go to its description.

<svg viewBox="0 0 800 543" role="img" aria-label="Families of the methods by year of publication" style="width: 100%; max-width: 800px; font-family: inherit">
<line x1="60" y1="498" x2="790" y2="498" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="503" style="fill: var(--color-foreground-muted, #666); font-size: 15px">1960</text>
<line x1="60" y1="428" x2="790" y2="428" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="433" style="fill: var(--color-foreground-muted, #666); font-size: 15px">1970</text>
<line x1="60" y1="358" x2="790" y2="358" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="363" style="fill: var(--color-foreground-muted, #666); font-size: 15px">1980</text>
<line x1="60" y1="288" x2="790" y2="288" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="293" style="fill: var(--color-foreground-muted, #666); font-size: 15px">1990</text>
<line x1="60" y1="218" x2="790" y2="218" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="223" style="fill: var(--color-foreground-muted, #666); font-size: 15px">2000</text>
<line x1="60" y1="148" x2="790" y2="148" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="153" style="fill: var(--color-foreground-muted, #666); font-size: 15px">2010</text>
<line x1="60" y1="78" x2="790" y2="78" style="stroke: var(--color-background-border, #ccc)"/>
<text x="10" y="83" style="fill: var(--color-foreground-muted, #666); font-size: 15px">2020</text>
<line x1="355" y1="20" x2="355" y2="538" style="stroke: var(--color-foreground-muted, #666); stroke-dasharray: 4 4"/>
<text x="205" y="22" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 16px; font-weight: bold">Topology</text>
<text x="580" y="22" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 16px; font-weight: bold">Geometry</text>
<line x1="250" y1="294" x2="200" y2="343" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="420" y1="217" x2="250" y2="273" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="100" y1="168" x2="110" y2="196" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="470" y1="245" x2="520" y2="301" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="560" y1="182" x2="520" y2="301" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="600" y1="161" x2="680" y2="266" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="690" y1="140" x2="680" y2="266" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="642" y1="108" x2="668" y2="129" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="755" y1="182" x2="680" y2="266" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="755" y1="140" x2="755" y2="161" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<line x1="755" y1="77" x2="755" y2="119" style="stroke: var(--color-foreground-muted, #666); stroke-width: 1.2"/>
<a href="#delre"><text x="150" y="513" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">DelRe<title>DelRe, 1958</title></text></a>
<a href="#peoe"><text x="200" y="359" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">PEOE<title>PEOE, 1980</title></text></a>
<a href="#charge2"><text x="100" y="345" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">Charge2<title>Charge2, 1982</title></text></a>
<a href="#mpeoe"><text x="250" y="289" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">MPEOE<title>MPEOE, 1990</title></text></a>
<a href="#mgc"><text x="110" y="212" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">MGC<title>MGC, 2001</title></text></a>
<a href="#kcm"><text x="100" y="163" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">KCM<title>KCM, 2008</title></text></a>
<a href="#tsef"><text x="190" y="163" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">TSEF<title>TSEF, 2008</title></text></a>
<a href="#denr"><text x="280" y="163" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">DENR<title>DENR, 2008</title></text></a>
<a href="#veem"><text x="150" y="142" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">VEEM<title>VEEM, 2011</title></text></a>
<a href="#gdac"><text x="420" y="212" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">GDAC<title>GDAC, 2001</title></text></a>
<a href="#eem"><text x="520" y="317" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">EEM<title>EEM, 1986</title></text></a>
<a href="#abeem"><text x="470" y="240" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">ABEEM<title>ABEEM, 1997</title></text></a>
<a href="#sfkeem"><text x="560" y="177" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">SFKEEM<title>SFKEEM, 2006</title></text></a>
<a href="#qeq"><text x="680" y="282" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">QEq<title>QEq, 1991</title></text></a>
<a href="#smpqeq"><text x="600" y="156" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">SMP/QEq<title>SMP/QEq, 2009</title></text></a>
<a href="#eqeq"><text x="690" y="135" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">EQeq<title>EQeq, 2012</title></text></a>
<a href="#eqeqc"><text x="610" y="114" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">EQeq+C<title>EQeq+C, 2015</title></text></a>
<a href="#sqe"><text x="755" y="177" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">SQE<title>SQE, 2006</title></text></a>
<a href="#sqeq0"><text x="755" y="135" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">SQE+q0<title>SQE+q0, 2012</title></text></a>
<a href="#sqeqp"><text x="755" y="72" text-anchor="middle" style="fill: var(--color-foreground-primary, #000); font-size: 15px; font-weight: bold">SQE+qp<title>SQE+qp, 2021</title></text></a>
</svg>

### Topology-based methods

These methods use only the molecular graph: atoms, bonds, and formal charges. GDAC, which derives
from PEOE and MPEOE, also needs coordinates. VEEM uses only the atoms, not the bonds.

(delre)=
#### DelRe

The method of Del Re ([Del Re 1958](https://doi.org/10.1039/JR9580004031)) starts with a system of linear
equations:

$$
\delta_i = \delta_i^0 + \sum_j \gamma_{i \leftarrow j}\,\delta_j
$$

where $j$ runs over the atoms bonded to $i$, $\delta_i^0$ is an atom parameter, and $\gamma$ is a
bond parameter with a separate value for each direction of the bond. Solving for $\delta$ gives the
bond charges:

$$
q_{i,j} = \frac{\delta_i - \delta_j}{2\varepsilon_{i,j}}
$$

where $\varepsilon_{i,j}$ is another bond parameter. Atom $i$ loses the bond charge and atom $j$ gains
it; the charge on each atom is the sum over its bonds.

**When to use.** DelRe is the oldest method in ChargeFW and is included for its place in the
development of empirical charges. Its bundled parameters cover only bonds of carbon to H, C, N, O, F,
and Cl and of N–H and O–H, and its charges are not recommended for general use.

**In ChargeFW.** The formal charges of every bonded part must add up to zero. Each parameter entry
names two elements and gives $\gamma$ for both directions: for a C–H entry, first
$\gamma_{\mathrm{C} \leftarrow \mathrm{H}}$, then $\gamma_{\mathrm{H} \leftarrow \mathrm{C}}$. For
bonds between two atoms of the same element, the bundled parameters give both directions the same
value.

(peoe)=
#### PEOE

Partial Equalization of Orbital Electronegativity
([Gasteiger 1980](https://doi.org/10.1016/0040-4020(80)80168-2)) is an iterative scheme in which charge
moves along the bonds from the more electropositive atom to the more electronegative one. The
electronegativity of an atom is a function of its charge and is recomputed at the start of each
iteration $\alpha$:

$$
\chi_i = A_i + B_i q_i + C_i q_i^2
$$

where $A$, $B$, and $C$ are atom parameters. For every bond $i$–$j$ with $\chi_j > \chi_i$, the charge
of atom $i$ increases and the charge of atom $j$ decreases by:

$$
\Delta q = \left(\frac{1}{2}\right)^{\alpha} \frac{\chi_j - \chi_i}{A_i + B_i + C_i}
$$

The damping factor $(1/2)^\alpha$ accounts for the electrostatic field of the charges already
transferred. For hydrogen, the denominator is a hydrogen-specific value. The final charges are the initial
charges plus the transfers of all iterations.

**In ChargeFW.** `iters` sets the number of iterations (default 6). With the default
`initial_charges=zero`, the formal charges of every bonded part must add up to zero;
`initial_charges=formal` starts from the formal charges and allows charged molecules.

(mpeoe)=
#### MPEOE

Modified Partial Equalization of Orbital Electronegativity
([No 1990](https://doi.org/10.1021/j100374a066)) differs from [PEOE](#peoe) by expressing electronegativity
as a linear function of charge:

$$
\chi_i = A_i + B_i q_i
$$

The damping factor $(1/2)^\alpha$ is replaced by a bond parameter $f_{i,j}$:

$$
\Delta q = f_{i,j}^{\,\alpha}\, \frac{\chi_j - \chi_i}{A_i + B_i}
$$

As in PEOE, hydrogen uses a hydrogen-specific denominator.

**In ChargeFW.** `iters` sets the number of iterations (default 7). `initial_charges` and the charge
requirement are the same as for PEOE.

(gdac)=
#### GDAC

Geometry-Dependent Atomic Charges ([Cho 2001](https://doi.org/10.1021/jp0023213)) modifies the damping
factor of [MPEOE](#mpeoe) to depend on the geometry:

$$
f_{i,j} = 1 - \frac{R_{i,j}}{R_i^\mathrm{vdW} + R_j^\mathrm{vdW}}
$$

where $R^\mathrm{vdW}$ is the van der Waals radius. The denominator is $A_i + B_i$ for all atoms,
including hydrogen. The parameters were fitted to the dipole moments of 50 small molecules that model
the backbone and side chains of proteins.

**When to use.** GDAC is included for its approach to geometry dependence. Its charges are not
recommended for general use: outside the molecules it was fitted to, the iteration can move charges of
many electrons, and ChargeFW's atom types make this happen for amides (see below).

**In ChargeFW.** `iters` sets the number of iterations (default 7); the publication iterates until
the charges converge. The publication starts charged molecules from assigned initial charges;
ChargeFW does not, so the formal charges of every bonded part must add up to zero.

The bundled parameter set tells atoms apart by element and highest bond order, and has the
publication's values for H, C, N, O, and S with single or double bonds. The publication treats the
nitrogen of an amide as sp2. Its bonds are all single, however, so ChargeFW gives it the sp3 values,
whose $B$ is negative (−2.47). This lets the charges of amides and peptides grow to tens or hundreds
of electrons. The publication's values for aromatic rings, arginine, histidine, and charged groups
are not included.

ChargeFW uses the van der Waals radii of Bondi (C 1.70, N 1.55, O 1.52 Å); the publication used those
of Rowland and Taylor (C 1.77, N 1.64, O 1.58 Å).

(charge2)=
#### Charge2

Charge2 ([Abraham 1982](https://doi.org/10.1002/jcc.540030316)) is an iterative method in which atoms one,
two, and three bonds apart contribute charge increments to a central atom. Each increment is transferred
between two atoms, so the total charge is conserved:

$$
\begin{aligned}
q_i(\alpha) &= \sum_j \frac{\chi_j - \chi_i}{a}\\
q_i(\beta) &= \sum_k \frac{(\chi_k - \chi_\mathrm{H}) P_i}{b}\\
q_i(\gamma) &= \sum_l \frac{(\chi_l - \chi_\mathrm{H}) P_i}{bc}
\end{aligned}
$$

where the sums run over all paths of one, two, and three bonds from atom $i$ that do not return to an
atom already on the path, and $j$, $k$, and $l$ are the atoms at their ends. In rings, an atom reached
by several such paths contributes once for each of them, and a bonded atom can also contribute through
a three-bond path. $\chi$ is an atom parameter, $\chi_\mathrm{H} = 7.17$ is the electronegativity of
hydrogen, and $b$ and $c$ are common parameters. The one-bond increment is taken from atom $j$; the two- and three-bond increments are taken
from the neighbor of $i$ on the path. The denominator $a$ is one of three common parameters, chosen by
whether both atoms are in period 2, one of them is hydrogen, or neither. The polarizability $P_i$
depends on the charge:

$$
P_i = \max\left(0,\; P_i^0 \left(1 + \alpha(q_i^0 - q_i)\right)\right)
$$

where $P^0$ and $q^0$ are atom parameters and $\alpha$ is a common parameter.

**When to use.** Charge2 is included for its place in the development of empirical charges; its charges
are not recommended for general use.

**In ChargeFW.** The iteration stops when no charge changes by more than $10^{-5}$, or after `iters`
iterations (default 10). The formal charges of every bonded part must add up to zero.

(mgc)=
#### MGC

Molecular Graph Charge model ([Oliferenko 2001](https://doi.org/10.1002/poc.378)) uses the molecular
graph, inspired by electrical circuits and Kirchhoff's laws; no atomic coordinates or parameters are
used. MGC constructs the matrix:

$$
\mathbf{S} = \mathbf{I} + \mathbf{D} - \mathbf{A}
$$

where $\mathbf{A}$ is the connectivity matrix with bond orders as entries, $\mathbf{D}$ is the diagonal
matrix of their row sums, and $\mathbf{I}$ is the identity matrix. Equalized electronegativities are
obtained from those of isolated atoms by solving:

$$
\mathbf{S} \boldsymbol{\chi} = \boldsymbol{\chi}^0
$$

The charges are the differences between equalized and isolated-atom electronegativities, divided by the
geometric mean $\chi_M$ of the isolated-atom electronegativities:

$$
\mathbf{q} = \frac{\boldsymbol{\chi} - \boldsymbol{\chi}^0}{\chi_M}
$$

**In ChargeFW.** The formal charges of every bonded part must add up to zero.

(kcm)=
#### KCM

Kirchhoff Charge Model ([Yakovenko 2008](https://doi.org/10.1002/jcc.20892)) builds a Laplacian matrix
$\mathbf{L}$ as:

$$
\mathbf{L} = \mathbf{B}^{\mathsf T} \mathbf{W} \mathbf{B}
$$

where $\mathbf{B}$ is the bond–atom incidence matrix and $\mathbf{W}$ is a diagonal softness matrix with
$w_{i-j} = 1 / (\eta_i + \eta_j)$ for each bond, where $\eta$ is the atom hardness. The charges are:

$$
\mathbf{q} = (\mathbf{I} + \mathbf{L})^{-1} \boldsymbol{\chi}^0 - \boldsymbol{\chi}^0
$$

where $\boldsymbol{\chi}^0$ is the vector of atom electronegativities.

**In ChargeFW.** The formal charges of every bonded part must add up to zero. The publication
distinguishes 49 atom types derived from MMFF94, including aromatic and resonance types. The bundled
parameter sets tell atoms apart only by element and highest bond order and have values for 8 such
types; nitrogen has values only with single bonds.

(denr)=
#### DENR

Dynamical Electronegativity Relaxation ([Shulga 2008](https://doi.org/10.1080/10629360701844142)) is an
iterative scheme in which charges are derived using a Laplacian matrix:

$$
\mathbf{q}^{(n+1)} = \left(\mathbf{I} + \Delta t\, \mathbf{L} \boldsymbol{\eta}\right)^{-1}
\left(\mathbf{q}^{(n)} - \Delta t\, \mathbf{L} \boldsymbol{\chi}^0\right)
$$

where $\mathbf{L}$ is the Laplacian of the molecular graph, $\boldsymbol{\eta}$ is the diagonal matrix
of atom hardnesses, $\boldsymbol{\chi}^0$ is the vector of atom electronegativities, and
$\mathbf{q}^{(0)} = \mathbf{0}$.

**In ChargeFW.** `step` sets $\Delta t$ (default 0.1) and `iters` the number of steps (default 3).
The formal charges of every bonded part must add up to zero.

(tsef)=
#### TSEF

Topologically Symmetrical Energy Function ([Shulga 2008](https://doi.org/10.1080/10629360701844142)) is
based on electronegativity equalization, like [EEM](#eem), but replaces the Euclidean distance with the
bond distance, which makes TSEF independent of the conformation:

$$
\chi_i = \chi_i^0 + \eta_i q_i + \sum_{j \neq i} \phi_{i,j} q_j
$$

$$
\phi_{i,j} = 14.4 \cdot K(\mathrm{MDP}_{i,j}) \cdot \frac{1}{0.84\, \mathrm{MDP}_{i,j} + 0.46}
$$

where $\chi^0$ and $\eta$ are atom parameters, $\mathrm{MDP}$ is the minimal distance path, i.e., the
minimal number of bonds between two atoms, and $K$ is 0.556, 0.778, 1.000, 1.053, 1.087, and 1.091 for
paths of 1 to 6 bonds and 1.091 for longer paths.

**In ChargeFW.** All atoms must be joined by bonds into one bonded part.

(veem)=
#### VEEM

Valence Electrons Equalization Method ([Wu 2011](https://doi.org/10.1088/1674-0068/24/01/31-39))
calculates atomic charges from the numbers of valence electrons. First, the equalized electronegativity
is calculated for the whole molecule:

$$
\chi_{ve} = \frac{\sum_i \chi_i N_{ve,i}}{\sum_i N_{ve,i}}
$$

where $\chi_i$ is the electronegativity of the isolated atom $i$ and $N_{ve,i}$ is its number of valence
electrons. The charge of atom $i$ is:

$$
q_i = N_{ve,i}\, \frac{\chi_{ve} - \chi_i}{\chi_{ve}}
$$

**When to use.** VEEM is included for comparison; its charges are not recommended for general use. A
charge depends only on the element and on which elements the molecule contains, not on bonds or
geometry, so all atoms of one element get the same charge. Because the charge scales with the number
of valence electrons, oxygen gets large charges: in ethanol, both carbons get +0.24 e, every hydrogen
+0.19 e, and the oxygen −1.61 e.

**In ChargeFW.** The molecule must be neutral.

### Geometry-dependent methods

These methods also need 3D coordinates and give one set of charges per conformer.

(eem)=
#### EEM

Electronegativity Equalization Method ([Mortier 1986](https://doi.org/10.1021/ja00275a013)) is based on
Sanderson's principle: the electronegativity of each atom gets equalized when atoms bond to form a
molecule. The electronegativity of an atom in a molecule is expressed as:

$$
\chi_i = A_i + B_i q_i + \kappa \sum_{j \neq i} \frac{q_j}{R_{i,j}}
$$

where $A$ and $B$ are atom parameters and $\kappa$ is a common parameter. Setting every $\chi_i$ equal
to $\bar\chi$, together with the total charge:

$$
Q = \sum_i q_i
$$

yields a system of $N + 1$ linear equations:

$$
\begin{bmatrix}
B_1 & \kappa R_{1,2}^{-1} & \cdots & \kappa R_{1,N}^{-1} & 1 \\
\kappa R_{2,1}^{-1} & B_2 & \cdots & \kappa R_{2,N}^{-1} & 1 \\
\vdots & \vdots & \ddots & \vdots & \vdots \\
\kappa R_{N,1}^{-1} & \kappa R_{N,2}^{-1} & \cdots & B_N & 1 \\
1 & 1 & \cdots & 1 & 0
\end{bmatrix}
\begin{bmatrix} q_1 \\ q_2 \\ \vdots \\ q_N \\ -\bar\chi \end{bmatrix}
=
\begin{bmatrix} -A_1 \\ -A_2 \\ \vdots \\ -A_N \\ Q \end{bmatrix}
$$

**In ChargeFW.** EEM supports charged molecules and
[fixed ions](fixed-ions.md#what-the-approximation-does).

(abeem)=
#### ABEEM

Atom-Bond Electronegativity Equalization Method ([Yang 1997](https://doi.org/10.1021/jp9711048)) extends
[EEM](#eem) to also include bond electronegativities in the equalization. The electronegativity of atom
$i$ is expressed as:

$$
\chi_i = a_i + b_i q_i + c_i \sum_{i-j} q_{i-j} + k \sum_{j \neq i} \frac{q_j}{R_{i,j}}
  + k \sum_{k-l \neq i-j} \frac{q_{k-l}}{R_{i,k-l}}
$$

where $a$, $b$, and $c$ are atom parameters, $k$ is a common parameter, and $q_{i-j}$ is the charge on
the bond $i-j$. The electronegativity of a bond $i-j$ has the form:

$$
\chi_{i-j} = A_{i-j} + B_{i-j} q_{i-j} + C_{i-j} q_i + D_{i-j} q_j
  + k \sum_{l \neq i,j} \frac{q_l}{R_{i-j,l}} + k \sum_{k-l \neq i-j} \frac{q_{k-l}}{R_{i-j,k-l}}
$$

where $A$, $B$, $C$, and $D$ are bond parameters; $D$ applies to the atom with the higher atomic number.
Atomic and bond charges together sum to $Q$.

Each bond charge is placed at the point on the bond whose distances from the two nuclei are proportional
to their covalent radii. Half of each bond charge is then added to each of its two atoms, giving the
final atomic charges.

(sfkeem)=
#### SFKEEM

Selfconsistent Functional Kernel Equalized Electronegativity Method
([Chaves 2006](https://doi.org/10.1021/ci050505e)) builds on [EEM](#eem) with a different hardness matrix:

$$
\chi_i = A_i + 2 B_i q_i + \sum_{j \neq i} 2\sqrt{B_i B_j}\, \operatorname{sech}(\sigma R_{i,j})\, q_j
$$

where $A$ and $B$ are atom parameters, $\sigma$ is a common parameter, and $\operatorname{sech}$ is the
hyperbolic secant.

(qeq)=
#### QEq

Charge Equilibration ([Rappé 1991](https://doi.org/10.1021/j100161a070)) is similar to [EEM](#eem):

$$
\chi_i = \chi_i^0 + J_i q_i + \sum_{j \neq i} J_{i,j} q_j
$$

where $\chi^0$ and $J$ are atom parameters in eV. In the publication, the hardness of hydrogen depends
on its charge, which makes QEq iterative, and the Coulomb term $J_{i,j}$ is obtained from *ab initio*
calculations.

**In ChargeFW.** The hardness of hydrogen is a fixed parameter, so the system is solved once. The
Coulomb term $J_{i,j}$ is one of several empirical expressions developed to replace the *ab initio*
one; `overlap_term` selects it. The terms are those compared by Oda and Hirono (*J. Mol. Struct.
THEOCHEM* 634, 159, 2003), with $k = 14.4$ eV·Å, $R_{i,j}$ in Å, and $a_0 = 0.529177$ Å:

| `overlap_term` | $J_{i,j}$ |
| --- | --- |
| `Nishimoto-Mataga` (default) | $\dfrac{k}{R_{i,j} + 2k / (J_i + J_j)}$ |
| `Nishimoto-Mataga-Weiss` | $\dfrac{1.2\,k}{R_{i,j} + 2.4\,k / (J_i + J_j)}$ |
| `Ohno` | $\dfrac{k}{\sqrt{R_{i,j}^2 + \left(2k / (J_i + J_j)\right)^2}}$ |
| `Ohno-Klopman` | $\dfrac{k}{\sqrt{R_{i,j}^2 + \left(k / (2J_i) + k / (2J_j)\right)^2}}$ |
| `DasGupta-Huzinaga` | $\dfrac{k}{R_{i,j} + 2k \big/ \left((J_i + J_j)\, e^{0.4 R_{i,j} / a_0}\right)}$ |

(smpqeq)=
#### SMP/QEq

Self-Consistent Charge Equilibration Method ([Zhang 2009](https://doi.org/10.1021/jp8063273)) builds on
[QEq](#qeq) with a hardness that is a function of charge, which makes the scheme iterative:

$$
\chi_i = A_i + 2\lambda(q_i)\, q_i + \sum_{j \neq i} J_{i,j} q_j
$$

where

$$
\lambda(q_i) = B_i + \frac{C_i}{4} q_i + \frac{D_i}{12} q_i^2
$$

and

$$
J_{i,j} = \frac{14.4}{\left[\left(14.4 / 2\sqrt{B_i B_j}\right)^3 + R_{i,j}^3\right]^{1/3}}
$$

where $A$, $B$, $C$, and $D$ are atom parameters. Starting from zero charges, $\lambda$ is evaluated with
the charges of the previous step until the charges converge.

**When to use.** SMP/QEq is not recommended for general use with ChargeFW: its published parameters
cover only Li, Na, K, Rb, Cu, Ag, Au, and Al, so it does not apply to organic or biological molecules.

**In ChargeFW.** The iteration stops when no charge changes by more than $10^{-10}$; a calculation that
has not converged after 100 steps fails.

(eqeq)=
#### EQeq

Extended Charge Equilibration Method ([Wilmer 2012](https://doi.org/10.1021/jz3008485)) builds on
[QEq](#qeq). For a molecule without periodic images and with neutral charge centers:

$$
\chi_i = \chi_i^0 + J_i q_i + \frac{\lambda k}{2} \sum_{j \neq i} q_j \left(\frac{1}{R_{i,j}} + O_{i,j}\right)
$$

where

$$
\chi_i^0 = \frac{\mathrm{IP}_i + \mathrm{EA}_i}{2}, \qquad J_i = \mathrm{IP}_i - \mathrm{EA}_i
$$

IP and EA are the ionization potential and electron affinity in eV, with EA $= -2.0$ eV for hydrogen,
$k = 14.4$ eV·Å, and $\lambda = 1.2$. The overlap term is:

$$
O_{i,j} = e^{-a^2 R_{i,j}^2} \left(2a - a^2 R_{i,j} - \frac{1}{R_{i,j}}\right), \qquad
a = \frac{\sqrt{J_i J_j}}{k}
$$

**In ChargeFW.** ChargeFW calculates only this case. The publication also treats periodic crystals,
such as metal–organic frameworks, with Ewald sums, and charge centers other than zero. A unit cell
calculated in ChargeFW is treated as an isolated cluster, so its charges are not those of the
crystal.

(eqeqc)=
#### EQeq+C

Bond-order-corrected Extended Charge Equilibration Method
([Martin-Noble 2015](https://doi.org/10.1021/acs.jctc.5b00037)) follows the same procedure as
[EQeq](#eqeq) and then adds corrections to the charges:

$$
q_i = q_i^0 + \sum_{j \neq i} T_{i,j} B_{i,j}
$$

where $q_i^0$ is the EQeq charge and

$$
T_{i,j} = D_i - D_j, \qquad B_{i,j} = e^{-\alpha (R_{i,j} - r_i - r_j)}
$$

where $D$ is an atom parameter, $\alpha$ is a common parameter, and $r$ is the covalent radius. The sum
runs over all atom pairs; the bonds of the input are not used.

(sqe)=
#### SQE

Split-charge Equilibration ([Nistor 2006](https://doi.org/10.1063/1.2346671)) is based on
electronegativity equalization. Unlike EEM or QEq, it calculates split charges: charges that move
across the bonds, from which the atomic charges follow. The split charges $\mathbf{p}$ and the
atomic charges $\mathbf{q}$ are:

$$
\left(\mathbf{T} \mathbf{H} \mathbf{T}^{\mathsf T} + \operatorname{diag}(\boldsymbol{\kappa})\right) \mathbf{p}
= -\mathbf{T} \boldsymbol{\chi}, \qquad
\mathbf{q} = \mathbf{T}^{\mathsf T} \mathbf{p}
$$

where $\mathbf{T}$ is the incidence matrix describing the molecular topology,
$\operatorname{diag}(\boldsymbol{\kappa})$ is the diagonal matrix of bond hardnesses,
$\boldsymbol{\chi}$ is the vector of atomic electronegativities, and $\mathbf{H}$ is the hardness matrix
with the atomic hardnesses on the diagonal and the interactions:

$$
H_{i,j} = \frac{\operatorname{erf}\left(R_{i,j} \big/ \sqrt{2 w_i^2 + 2 w_j^2}\right)}{R_{i,j}}
$$

where $w$ is an atom parameter for the charge width.

**In ChargeFW.** The formal charges of every bonded part must add up to zero; use [SQE+q0](#sqeq0)
for charged molecules. SQE supports [fixed ions](fixed-ions.md#what-the-approximation-does).

(sqeq0)=
#### SQE+q0

SQE+q0 ([Verstraelen 2012](https://doi.org/10.1021/ct200512e)) extends [SQE](#sqe) by using the
formal charges $\mathbf{q}_0$ as starting charges:

$$
\left(\mathbf{T} \mathbf{H} \mathbf{T}^{\mathsf T} + \operatorname{diag}(\boldsymbol{\kappa})\right) \mathbf{p}
= -\mathbf{T} \left(\boldsymbol{\chi} + \mathbf{H} \mathbf{q}_0 - \boldsymbol{\eta} * \mathbf{q}_0\right),
\qquad
\mathbf{q} = \mathbf{T}^{\mathsf T} \mathbf{p} + \mathbf{q}_0
$$

where $\boldsymbol{\eta}$ is the vector of atomic hardnesses and $*$ is the element-wise product.
Each bonded part keeps the sum of its formal charges.

**In ChargeFW.** SQE+q0 supports charged molecules and
[fixed ions](fixed-ions.md#what-the-approximation-does).

(sqeqp)=
#### SQE+qp

SQE+qp ([Schindler 2021](https://doi.org/10.1186/s13321-021-00528-w)) replaces the formal charges with
parameterized ones, $\mathbf{q}_p$. To preserve the total charge of the molecule, they are normalized
first:

$$
\mathbf{q}_{pn} = \mathbf{q}_p - \frac{1}{N}\left(\mathbf{1}^{\mathsf T} \mathbf{q}_p - Q\right)
$$

where $\mathbf{1}^{\mathsf T}$ is a row vector of ones, $N$ the number of atoms, and $Q$ the total
charge. The rest of the procedure is the same as in [SQE+q0](#sqeq0), with $\mathbf{q}_{pn}$ in place
of $\mathbf{q}_0$.

**In ChargeFW.** The normalization is applied to each bonded part, with its own $N$ and its formal
charge as $Q$. Charge moves only along bonds, so each bonded part, such as a protein chain, a
ligand, or a water molecule, keeps its formal charge, as in SQE+q0. For a molecule that is one
bonded part, this is the published formula. The publication normalizes over all atoms of the
molecule, which, for a structure of several bonded parts, gives each one a total that depends on the
size and parameters of the others. SQE+qp supports charged molecules and
[fixed ions](fixed-ions.md#what-the-approximation-does).

## Calculation cost

The **Time** column above, and the memory that `chargefw methods` reports, show how the cost of one
full calculation grows with the number of atoms $n$ and bonds $m$: $O(n^3)$ means that twice as many
atoms take about eight times as long. Memory is what the method needs on top of the molecule itself.
These terms compare methods; they do not give seconds or bytes.

For your molecules, ChargeFW also estimates the memory and the amount of work of each method and
parameter set before calculating, counting iterative methods at their maximum number of iterations.
Use the estimates to compare the possibilities, not to predict the run time;
[Threads and estimates](large-structures.md#threads-and-estimates) explains them.
