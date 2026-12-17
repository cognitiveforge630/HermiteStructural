# HermiteStructural bug report and numerical limitations

**16 December 2026** · Public [main branch at e3508f7](https://github.com/cognitiveforge630/HermiteStructural/tree/e3508f70c5e767e73ccb7762a1249bece20cbea8) · Open findings · [Back to the README](../README.md)

**Use a fresh output directory for each load case.** Check the mesh, loads, support and sampling method before comparing saved results. Two workflows can combine results from different loads without warning. The review found no evidence of a general translation–rotation indexing error in the tested Hermite assembly. The linear formulation has a separate sensitivity to the support model.

## 1. A new cubic run can inherit an old stress result

[The runner](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/tutorials/cantilever.py#L211-L225) records whether it performed stress screening. [The comparison reader](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/tools/cubic_refinement.py#L27-L66) tries a matching filename even when the new result says screening was skipped. The modulus and section count can match across different loads.

The reproduction used a 4 × 5 × 5 vertex mesh, the default fixed-spin support, unit subdivision and eight one-sided 95% inset corners per element. The last column gives the peak longitudinal tension read by the comparison tool.

| Run | End force | Stress audit | Reported peak |
|---|---:|---|---:|
| Original | −12.8 lbf | Full | 115.79180 psi |
| Same output name | −24.0 lbf | Skipped with `--section-only` | 115.79180 psi |
| Fresh output name | −24.0 lbf | Full | 146.89482 psi |

The reused value was **21.17% low** relative to the fresh audit. The new tip displacement agreed with the fresh run at the changed load. These are sampled results on a coarse mesh.

**Recommended patch.** Reject a missing or skipped audit in the local-stress reader. Write a shared run identifier into the result and its companion audit. Verify that identifier and the mesh, load, support, material and sampling settings before combining data. Mark the audit complete only after it has been written. Use the section comparison workflow for section-only results. Preserve explicitly labeled historical data separately.

## 2. A convergence report can compare different end loads

[The Hex27/Hex64 report builder](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/tools/convergence_study.py#L185-L207) reads saved files by mesh and order. It calculates the change from the previous tip value without checking whether the applied loads agree. [The report text](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/tools/convergence_study.py#L120-L128) tells the reader the loads are identical.

The test compared the same Hex27 meshes (3 × 5 × 5 and 3 × 5 × 7) twice. The report showed **23.05778%** tip change when the end force changed from −12.8 to −24.0 lbf. Holding both at −12.8 lbf gave **0.36292%**. The two percentages fall on opposite sides of a 2% comparison threshold. A single pair cannot establish convergence.

**Recommended patch.** Check the result metadata against the requested mesh and family, then check equal loads, geometry, material, support and sampling definitions across the series. Reject an incompatible comparison or split the results into separate groups. Omit any change percentage across incompatible cases.

## 3. A retry can return zero von Mises stress

[The inherited method](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/elements/base.py#L521-L542) assigns a zero-filled array to the beam before filling it. The [nonlocal formulation](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/elements/linear.py#L177-L180) correctly rejects the old local strain operator. After that exception, the next lookup treats the untouched zeros as a completed cache.

On the 4 × 5 × 5 default-load cubic solve, the test queried the point at parent coordinates (−0.95, −0.95, −0.95) in element 0. The first call raised `NotImplementedError`. The next call returned **0 psi**. Direct source stress at the same point gave **110.03181 psi** von Mises. All three Hermite variants showed the failed-call and zero-retry behavior. The current tutorials and viewers do not call this inherited method. [The active sampler](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/visualization/sampling.py#L130-L147) uses the nonlocal reconstruction.

**Recommended patch.** Disable the inherited method for recovered elements before any cache is created, or route it through the actual one-sided source evaluation. A failed calculation must leave no usable cache. Any retained cache must be tied to its solution state.

## 4. Two narrower verification gaps

| Code path | Reproduction | Recommended change |
|---|---|---|
| [Face constraints](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/solvers/constraints.py#L44-L96) | For cubic recovery with free spins and explicit face order 2, the solver reported a maximum displacement error of 1.39 × 10⁻¹⁷ in. A separate 5 × 5 check on the same face found 1.03 × 10⁻⁶ in, above the solver's 10⁻⁸ in threshold. The default order 4 passed. | Require sufficient points for the bicubic face, or independently verify the full trace and reject underconstrained results. The face order is separate from the section integration order. |
| [Element mechanics verifier](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/verification/nodal_hex.py#L150-L154) | The test supplied all-zero shared stiffness matrices for Hex27 and Hex64. Both checks passed. The verifier reads the order and [builds a fresh reference case](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/verification/nodal_hex.py#L60-L68). | Test the supplied instance when promising per-element verification. Give the family-level benchmark a distinct name. There is no evidence that the stock solves used zero stiffness. |

## 5. Open research question about the linear clamp

The following measurements document a formulation sensitivity. The cause warrants investigation before changing the support model.

The [recovered vertex slopes](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/elements/linear.py#L38-L77) depend on neighboring translations. The [full face constraint](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/core/solvers/constraints.py#L62-L85) therefore creates equations on interior translations even though only the support nodes are explicitly fixed.

On the 4 × 5 × 9 linear mesh, the first interior layer is at z = 15 in. After fixing the support translations and spins, the face equations had rank **59 on the 60 translation unknowns** in that layer. The one remaining translation pattern was uniform motion along Z. This statement concerns the layer's nodal translations. The layer's rotations and the field inside the cells can still vary.

| Support at z = 0 | Largest absolute Y motion at first interior nodes | Signed tip Y motion |
|---|---:|---:|
| Fixed displacement and spins | 4.03 × 10⁻¹⁸ in | −0.03096243 in |
| Fixed displacement, free spins | 0.00348465 in | −0.06224802 in |

The two supports impose different physical assumptions. This is evidence of an artificial restriction on bending in the linear discretization. It does not establish which support describes a real fixture. Keep both cases labeled and test a boundary-specific recovery rule against prescribed bending and refinement before changing the default. Do not transfer the measured rank to the quadratic or cubic variants.

## Checks and scope

- On the 4 × 5 × 5 grid each Hermite variant had 600 nodal unknowns, a 600 × 600 stiffness matrix and six rigid modes. Total Y force was −79.616 lbf. The applied X moment, including nodal couples, was +5,544.96 lbf·in. Three independent spot checks per variant compared strains against numerical derivatives of displacement. The largest relative discrepancy was below 2 × 10⁻¹¹.
- A second check solved a 5 × 5 × 33 cubic case using the same element contributions assembled in batches to limit memory. The repository's constrained solve and a separate null-space solution of those same equations differed in tip displacement by 0.00228%. This checks the linear algebra only. It does not establish local stress convergence. The separate mixed-mesh and stub studies were outside this public checkout.
- The existing suite ran 116 tests with one checksum failure for [shear_comparison.py](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/docs/ACTIVE_SOURCE_SHA256.json#L42), two missing [sample archive errors](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/tests/test_documentation_and_charts.py#L35-L43), and two skipped graphics checks. The repository's ignore rules exclude [NPZ archives](https://github.com/cognitiveforge630/HermiteStructural/blob/e3508f70c5e767e73ccb7762a1249bece20cbea8/.gitignore#L4). All 229 source and sample files in the reviewed commit matched their Git blob hashes after testing.
