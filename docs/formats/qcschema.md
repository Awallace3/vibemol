# QCSchema import

VibeMol opens [QCSchema](https://molssi-qc-schema.readthedocs.io/) JSON
documents by content, regardless of the file suffix. The reader is
`assets/app/js/qcschema-format.js` (`window.VibeMolQCSchema`). It translates a
QCSchema document into a [VibeMol results v1](vibemol-results-v1.md) document,
which the ordinary results reader then validates and loads. Errors name the
QCSchema path, for example `$.wavefunction.scf_orbitals_a`.

## Accepted documents

| `schema_name` | Version | Loaded as |
| --- | --- | --- |
| `qcschema_output` | 1 (AtomicResult) | Structure, ground state, orbitals and vibrations when present |
| `qcschema_atomic_result` | 2 (AtomicResult) | The same. Driver and model are read from `input_data.specification` |
| `qcschema_molecule` | 2 or 3 | Structure only |

A result with `success: false` is refused and reports the error type and the
last line of its message. The working scene is not changed.

## Mapping

- **Structure.** `molecule.geometry` is read in bohr, the QCSchema unit.
  `atomic_numbers` is used when present; otherwise the symbols are looked up.
  An integer `molecular_charge` and `molecular_multiplicity` are kept. Ghost
  atoms (`real: false`) are refused because results v1 has no ghost atoms.
- **Ground state.** `properties.return_energy` (or `return_result` for the
  energy driver) becomes state 0. A gradient comes from `return_result` for
  the gradient driver, otherwise from `properties.return_gradient`. The
  dipole is Psi4's `extras.qcvars["CURRENT DIPOLE"]`, or
  `properties.scf_dipole_moment` when the result energy is the SCF energy.
  A correlated result with only an SCF dipole omits the dipole and warns
  `qcschema-dipole-omitted`.
- **Orbitals.** Read when `wavefunction` holds a basis and orbitals. The
  `orbitals_a`, `eigenvalues_a` and `occupations_a` fields name the returned
  quantities (for example `scf_orbitals_a`). Coefficients are an
  `(nao, nmo)` row-major matrix. Without occupations, for example under the
  `orbitals_and_eigenvalues` protocol, the lowest `calcinfo_nalpha` and
  `calcinfo_nbeta` orbitals by energy are occupied. A restricted
  wavefunction gives one restricted set; otherwise alpha and beta sets.
  Shells through g (l ≤ 4) are supported, including sp shells and general
  contractions. Numeric strings in basis data are accepted.
- **Vibrations.** A Hessian from the hessian driver's `return_result`, or
  `properties.return_hessian`, is analyzed in the browser using
  `molecule.masses`. The analysis projects out rigid translations and
  rotations in mass-weighted coordinates, diagonalizes the rest, and reports
  ascending wavenumbers (negative when imaginary) with unit-norm Cartesian
  modes. It matches `python/vibemol/vibrations.py`, including the CODATA 2018
  conversion factor. Without masses, standard atomic weights are used with the
  warning `qcschema-average-masses`.

## Psi4 conventions

Psi4's QCSchema writer differs from the QCSchema/CCA description in three
ways. The reader corrects all three when `provenance.creator` is `Psi4`:

1. **Spherical AO order.** Psi4 labels its spherical functions CCA but writes
   them in descending m, `+l … −l`. Its map takes Psi4's native order
   (`0, +1, −1, +2, −2, …`) at indices `2l−1, …, 3, 1, 0, 2, 4, …, 2l`.
   The reader reverses each spherical shell. This holds for Psi4 1.10, 1.11
   and master as of December 2026.
2. **Shell coefficients** include each primitive's axial normalization. The
   reader removes it, as `vibemol.psi4` does.
3. **Cartesian components** share the axial radial factor. The reader scales
   the MO coefficients to individually normalized CCA components, as
   `vibemol.psi4` does.

Other producers are read as standard QCSchema (CCA order, coefficients for
normalized primitives) with the warning `qcschema-unverified-producer`. Only
Psi4 output has been checked against an independent evaluator.

## Verification

`tests/unit/qcschema-format.test.mjs` loads four Psi4 1.11 documents from
`tests/fixtures/qcschema/` (see its README) through the app's own Molden shell
evaluator:

| Fixture | Checks | Worst result |
| --- | --- | --- |
| Water RHF/cc-pVDZ, v1, spherical | 24 orbitals × 200 points against `BasisSet.compute_phi` | 0.38 of the float32 storage bound |
| Ne RHF/cc-pVQZ, v1, spherical s–g | 55 orbitals × 64 points | 0.40 of the bound |
| CH₂ triplet UHF/6-31G*, v2, Cartesian d | 19 alpha + 19 beta orbitals × 200 points | 0.47 of the bound |
| Water RHF/cc-pVDZ Hessian, v1 | Frequencies and modes against `psi4.frequency` | 9.1e-13 cm⁻¹; mode overlaps 1 within 2.2e-16 |

The storage bound is `2**-23 * sum(abs(C * AO)) + 1e-12`, as for the results
reader. Frequencies are compared on Psi4's recorded CODATA 2014 factor. With
the spherical reversal disabled, water exceeds the bound by a factor of
4.7e9 and neon by 6.5e7, while the Cartesian and Hessian cases still pass.
