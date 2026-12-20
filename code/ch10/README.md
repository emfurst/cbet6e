# `code/ch10/` — Vapor-liquid equilibrium in mixtures

Chapter 10 is where the mixture models of Chapter 9 are put to work on phase diagrams.
Naming follows the ch6 convention, `<method>_<topic>_<substance>_<role>`; see
[`code/ch6/README.md`](../ch6/README.md).

## Notebooks

| notebook | backs | QR key | uses |
|---|---|---|---|
| [`raoult_diagrams_pentane_heptane_example.ipynb`](raoult_diagrams_pentane_heptane_example.ipynb) | **Illustration 10.1-1** | `i10.1-1` | `GammaPhi`, `Ideal`, `ClausiusClapeyron` |
| [`hexane_triethylamine_diagrams_figure.ipynb`](hexane_triethylamine_diagrams_figure.ipynb) | **Figures 10.1-1 … 10.1-5** | `f10.1-1` … `f10.1-5` | `GammaPhi`, `Ideal`, `psat_from_database` |
| [`azeotrope_to_vanlaar_benzene_cyclohexane_example.ipynb`](azeotrope_to_vanlaar_benzene_cyclohexane_example.ipynb) | **Illustration 10.2-1** | `i10.2-1` | `VanLaar`, `RegularSolution`, `azeotrope` |
| [`pressure_swing_methyl_acetate_methanol_example.ipynb`](pressure_swing_methyl_acetate_methanol_example.ipynb) | **Illustrations 10.2-2 / 10.2-3**; **Figures 10.2-2 / 10.2-3** | `i10.2-2`, `i10.2-3`, `f10.2-2`, `f10.2-3` | `VanLaar`, `txy`, `azeotrope`, `total_reflux_steps` |
| [`vle_correlation_benzene_TMP_example.ipynb`](vle_correlation_benzene_TMP_example.ipynb) | **Illustration 10.2-4**; **Figure 10.2-7** | `i10.2-4`, `f10.2-7` | `RedlichKisterGex`, `VanLaar`, `fit_binary` |
| [`excess_properties_benzene_TMP_figure.ipynb`](excess_properties_benzene_TMP_figure.ipynb) | **Figure 10.2-6** | `f10.2-6` | `RedlichKisterGex` |
| [`azeotrope_test_ethyl_acetate_benzene_homework.ipynb`](azeotrope_test_ethyl_acetate_benzene_homework.ipynb) | **Problem 10.2-72** | `p10.2-72` | `UNIFAC`, `VanLaar`, `txy`, `azeotrope` |

## The two benzene / 2,2,4-trimethyl pentane notebooks are a pair

They share a data set and split it the way the chapter does. `vle_correlation` reduces
**one** isotherm at 55 °C to activity coefficients and a Redlich-Kister correlation;
`excess_properties` uses **all five** of Weissman and Wood's temperatures, because
$H^{ex}$ and $S^{ex}$ come from a temperature derivative and one isotherm cannot supply
one. Read together they carry the section's real argument: the excess Gibbs energy is
what a VLE measurement gives you, and everything else costs accuracy to get.

**The source paper (*J. Chem. Phys.* **32**, 1153) settles two points**, and the
notebooks show both:

1. The Redlich-Kister constants Illustration 10.2-4 prints, (1389.0, 419.45, 109.83)
   J/mol, are **not** Weissman and Wood's. Theirs at 55 °C are (1354.7, 424.5, 101.0).
2. Figure 10.2-7's consistency test fails on the printed numbers and **passes on the same
   measurements** once the vapor-phase correction the illustration drops is restored. The
   data is consistent; the reduction is what fails.

## Section 10.2's worked example: methyl acetate / methanol

Illustrations 10.2-2 and 10.2-3 and Figures 10.2-2 and 10.2-3 design a two-column
pressure-swing distillation for **methyl acetate / methanol**, whose azeotrope is real
(computed 0.655 at 53.35 °C against a reported 0.654 at 53.5 °C, from Table 9.5-1's own
constants with no tuning). Problem 10.2-72 asks whether ethyl acetate / benzene has an azeotrope
at all, and the ethyl acetate / benzene notebook works it.

**Two features of this system matter.**

1. **The pressure swing runs upward.** Lowering the pressure moves *this* azeotrope away
   from the feed (x_az = 0.655 at 1.013 bar, 0.713 at 0.5 bar, 0.831 at 0.1013 bar), so a
   low-pressure second column cannot work at any pressure. The second column is at **3 bar**,
   the smallest extrapolation of Table 9.5-1's 53.7–64.6 °C fit range that separates.
2. **Both products leave as bottoms**, and which product leaves which port is *computed*, not
   assumed: `total_reflux_steps` applies the equilibrium curve or its inverse rather than
   presuming the staircase's direction.

**How the column figures are drawn.** Each column is stepped off **from its own feed in both
directions**: down toward the reboiler, which reaches the 95 % product in 3 stages (column 1)
and 4 (column 2), and up toward the condenser, which **pinches** against that pressure's
azeotrope and stops. Every corner of a staircase lies on the equilibrium curve.

- **The bottoms line marks where the staircase lands, not the specification.** An integer
  stage count cannot meet a specification exactly — column 1 runs 0.400 → 0.209 → 0.075 →
  0.022, so two stages miss 0.05 and three overshoot. The line is drawn at the achieved
  composition with the specification named in the label: `bottoms 0.022 (spec 0.05 met)`.
- **A stage count needs two stated compositions.** Started at the azeotrope, which is a
  fixed point of the recursion, column 1 takes 22 stages, because the first eleven steps move
  the composition by less than 0.001. From the feed, as specified, it takes 3. The distillate
  of an azeotropic column is not a usable starting composition.

**Figures 10.1-1 and 10.1-2 carry real data, transcribed from the source paper.**
Humphrey and Van Winkle, *J. Chem. Eng. Data* **12**, 526 (1967), Table II
— nine points for triethylamine / *n*-hexane
at 60 °C. The values are read from the paper's own
table, never digitized from the printed figure.
**The paper's component 1 is triethylamine and the book's abscissa is hexane**, so
every composition is flipped once, explicitly, on read.

**The transcription was checked against the table's own identity**, not by re-reading
the scan — the page is a two-column layout interleaving six binaries, so a slipped column
would be silent. Solving γᵢ = yᵢP/(xᵢPᵢˢᵃᵗ) row by row gives nine independent estimates of
each pure vapor pressure: triethylamine 0.3904 ± 0.0032 bar, hexane 0.7559 ± 0.0055.
Scatter under 1.5 % is what proves the columns are aligned.

Those imply pure vapor pressures 1.6 % and 0.3 % from the **0.3843 / 0.7583** SIS
prints. The Raoult lines are drawn from the book's values (what §10.1's prose and
Fig. 10.1-3 use) and the points plotted as measured; the ~0.002 bar offset is why the
points do not sit exactly on the lines at the ends, and the notebook states it.

The figures keep their "[Based on data of J. L. Humphrey and M. Van Winkle…]" credit —
recomputing the lines does not change whose the points are.

## The two modules this chapter added

Chapter 10 needed machinery Chapter 9 did not have, and it went into the package rather
than into the notebooks.

**[`thermo/vle.py`](../thermo/vle.py)** — the γ-φ method. Activity coefficients in the
liquid, ideal gas in the vapor. Vapor-pressure correlations (`Antoine`,
`ClausiusClapeyron`, `TabulatedPsat`), the `Ideal` activity model, `GammaPhi` with
bubble/dew/flash, and the curve generators `pxy`, `txy`, `azeotrope`.

**[`thermo/vle_chart.py`](../thermo/vle_chart.py)** — the drawing layer. `pxy_chart`,
`txy_chart`, `xy_chart`, `tie_lines`, `mark_azeotrope`, `mccabe_thiele`. Lazily loaded,
so `from thermo import GammaPhi` stays free of matplotlib.

**Why the split is where it is.** The curve *generators* are in `vle.py`, in the
physics tier — the opposite of where `ph_chart.py` keeps `dome` and `isotherm`. A
saturation dome exists in order to be drawn; a VLE curve does not. This chapter prints
these numbers as **tables** (Illustration 10.1-1's *x*, *y*, *P*; Illustration 10.1-5's
L = 1.0 → 0.0 sweep; Table 10.2-3, which Illustration 10.2-6 generates), and a notebook
that wants numbers and draws nothing should not have to import matplotlib to get them.

**One generator serves both halves of the chapter.** `GammaPhi`'s solvers carry the
same names and signatures as `PRMixture`'s, so `pxy(model, T)` never learns which it was
handed. Sections 10.1 and 10.2 (γ-φ) and Section 10.3 (φ-φ) draw their diagrams through
the same code — verified, not assumed. It is the same trick as `ActivityModel.gamma(x, T)`
in Chapter 9.

**Region labels are placed, not hard-coded.** `pxy_chart`/`txy_chart` put `Liquid` and
`Vapor` where each region is actually widest, by scanning the abscissa for the largest gap
between the bounding curve and its edge of the frame. A fixed offset from the axis limits
can put a label across a phase boundary. Override with `region_pos=((x, v), (x, v))` in display
units, rename with `region_labels=`, or drop them with `regions=False`.

## Conventions

- **SI throughout** — T in K, P in Pa. The vapor-pressure correlations take the book's
  constants **exactly as printed in bar** and convert internally.
- **Three correlation forms, not one.** The chapter uses ln P = A − B/(T+C),
  ln P = A − ΔH_vap/RT, and log₁₀ P = −A/T + B. A module offering only "Antoine" cannot
  run the chapter.
- **Do not filter NaNs before plotting.** `pxy`/`txy` return NaN where the model has no
  solution, and the gap is the result — Figure 10.3-13 prints exactly such a gap
  ("region of nonconvergence with k₁₂ = 0"), which `pr_mixture` reproduces.
- **Black, not gray.** Every line, marker and label in `vle_chart.py` is pure black,
  because gray rules disappear in offset printing at small sizes.

  What separates one line from another is weight, dash and geometry:

  | element | style |
  |---|---|
  | envelope (bubble + dew) | solid, `LW["sat"]` — heaviest on the chart |
  | tie lines | solid, 0.6 — short horizontals inside the envelope |
  | x = y diagonal | **dashed**, 0.8 — the only dashed line on an x-y chart |
  | operating lines | solid, 0.9 — straight, against a curved equilibrium |
  | stage steps | solid, 0.7 — a staircase, against everything else |
  | measured data | open markers, never filled |
