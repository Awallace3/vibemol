# QCSchema fixtures

Psi4 1.11 (QCElemental 0.51.4) wrote these documents with
`psi4.schema_wrapper.run_qcschema`, using the `stdout: false` protocol.
[make_psi4_qcschema.py](../../../tools/fixtures/make_psi4_qcschema.py)
regenerates every file. Each reference records the SHA-256 of its QCSchema
document.

| Fixture | Calculation | Reference |
| --- | --- | --- |
| `water_rhf_ccpvdz_psi4.qcschema.json` | v1 energy, RHF/cc-pVDZ, spherical, `orbitals_and_eigenvalues` (no occupations) | `.amplitudes.json`: `compute_phi` × coefficients of a separate Psi4 run, 200 points |
| `neon_rhf_ccpvqz_psi4.qcschema.json` | v1 energy, RHF/cc-pVQZ, spherical s–g | `.amplitudes.json`: `compute_phi` × this document's coefficients mapped back to Psi4's native AO order, 64 points |
| `methylene_uhf_631gs_psi4.qcschema.json` | v2 gradient, triplet UHF/6-31G*, Cartesian d, `all` protocol | `.amplitudes.json`: alpha and beta, separate Psi4 run, 200 points |
| `water_rhf_ccpvdz_hessian_psi4.qcschema.json` | v1 analytic Hessian, RHF/cc-pVDZ, no wavefunction | `.reference.json`: `psi4.frequency` frequencies and unit-norm modes |

Orbital phases differ between separate runs, so the test aligns each
orbital's sign. Neon's degenerate blocks can rotate between runs, so its
reference evaluates the document's own coefficients instead.
