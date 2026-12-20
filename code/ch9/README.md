# `code/ch9/` — Estimation of the Gibbs energy and fugacity of a component in a mixture

Chapter 9 is where the mixture models live. Naming follows the ch6 convention,
`<method>_<topic>_<substance>_<role>`; see [`code/ch6/README.md`](../ch6/README.md).

## Notebooks

| notebook | backs | uses |
|---|---|---|
| [`PR_species_fugacity_ethane_butane_example.ipynb`](PR_species_fugacity_ethane_butane_example.ipynb) | Illustrations 9.4-2, **9.4-3** | `PRMixture`, Table 9.4-1 |
| [`Lewis_Randall_vs_PR_CO2_methane_example.ipynb`](Lewis_Randall_vs_PR_CO2_methane_example.ipynb) | **Illustration 9.4-4** | `PRMixture`, `PengRobinson` |
| [`activity_coefficient_correlation_benzene_TMP_example.ipynb`](activity_coefficient_correlation_benzene_TMP_example.ipynb) | **Illustration 9.5-1**, Figs. 9.5-4, 9.5-5 | `OneConstantMargules`, `VanLaar` |
| [`regular_solution_benzene_TMP_example.ipynb`](regular_solution_benzene_TMP_example.ipynb) | **Illustration 9.6-1**, Fig. 9.6-1 | `RegularSolution`, Table 9.6-1 |
| [`UNIFAC_benzene_TMP_example.ipynb`](UNIFAC_benzene_TMP_example.ipynb) | Illustrations **9.5-2**, **9.6-2**, Fig. 9.6-2 | `UNIFAC`, `UNIQUACModel`, Table 9.5-2 |
| [`Gex_composition_curves_figure.ipynb`](Gex_composition_curves_figure.ipynb) | Figs. **9.5-1**, **9.5-2** | all the correlative models |
| [`Margules_activity_coefficients_figure.ipynb`](Margules_activity_coefficients_figure.ipynb) | Fig. **9.5-3** | `OneConstantMargules` |
| [`Debye_Huckel_HCl_NaCl_example.ipynb`](Debye_Huckel_HCl_NaCl_example.ipynb) | Illustrations **9.10-1**, **9.10-2**, Fig. **9.10-2** and Illustration 9.10-2's plot | `DebyeHuckel`, Table 9.10-1 |
| [`hemoglobin_activity_coefficient_example.ipynb`](hemoglobin_activity_coefficient_example.ipynb) | **Illustration 9.7-1** and its plot | `LogPolynomialActivity` |
| [`Wong_Sandler_mixing_rule_acetone_water_example.ipynb`](Wong_Sandler_mixing_rule_acetone_water_example.ipynb) | **Sec. 9.9** (no illustration, no figure) | `WongSandler`, `GexFromUNIFAC` |

**Three of these are one system through three models.** The correlation, regular
solution and UNIFAC notebooks all use benzene / 2,2,4-trimethyl pentane at 55 °C — the
same seven data points, correlated, then predicted two different ways. Read them in that
order; the last one carries the comparison table. The models genuinely disagree, and the
ranking (fitted correlation > UNIFAC > regular solution) is the chapter's argument.

**Where the data come from.** Illustration 9.5-1 says only *"the points in Figs. 9.5-4 and
9.5-5."* The numbers are printed in **Illustration 10.2-4** — Weissman and Wood's
vapor–liquid equilibrium measurements — and that is the source used here. Digitizing the
figure art would be a worse source than the table the figure was drawn from.

## Digitizing Table 9.5-2

`code/data/unifac_subgroups.csv` is **Table 9.5-2** transcribed. The transcription was
audited against the checks the table itself makes possible, which found five defects in
the legacy machine-readable copy; the CSV carries the corrected values.

**The electrolyte notebook is the odd one out, and says so.** Every other notebook here
computes activity coefficients from mole fractions. §9.10's independent variable is ionic
strength, and its answer is a single *mean* coefficient for the salt, because
electroneutrality makes the individual ion coefficients unmeasurable. It is also the only
ch9 notebook Chapter 15 reuses.

**The Wong–Sandler notebook is the other odd one out, for the opposite reason.** It
backs a *section*, not an illustration or a figure, because §9.9 has none of either —
it is prose from end to end, and it is the one place the book teaches a method its own
author invented. It is the only notebook in the book whose printed key is a **section
key**, `s9.9`. Having nothing printed to reproduce, it checks the derivation against
itself instead: the two boundary conditions the mixing rule is built from, verified to
machine precision, and Eq. 9.9-8 confirmed by taking the equation of state to
$10^{11}$ bar.
