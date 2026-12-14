"""Record Psi4 QCSchema outputs and independent references from the same Psi4 build.

Each QCSchema document is written by Psi4's own schema runner. The references come
from ordinary Psi4 calculations with the same settings: orbital amplitudes from
``BasisSet.compute_phi`` and frequencies/modes from Psi4's harmonic analysis.
"""

from argparse import ArgumentParser
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import psi4


ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "tests" / "fixtures" / "qcschema"
WATER = """0 1
O 0 0 0.1173
H 0 0.7572 -0.4692
H 0 -0.7572 -0.4692
no_com
no_reorient
symmetry c1
"""
METHYLENE = """0 3
C 0 0 -0.1031
H 0 0.9957 0.3093
H 0 -0.9957 0.3093
no_com
no_reorient
symmetry c1
"""


def _points(seed=20261203, count=200):
    points = []
    for _ in range(count):
        point = []
        for _ in range(3):
            seed = (1664525 * seed + 1013904223) % 2**32
            point.append(seed / 2**32 * 8 - 4)
        points.append(point)
    return points


def _run_schema(geometry, specification, schema_version):
    """Run Psi4's QCSchema runner on a molecule built by Psi4 itself."""
    # QCSchema v1 inputs carry molecule schema 2; v2 inputs require molecule schema 3.
    molecule = psi4.geometry(geometry).to_schema(dtype=2 if schema_version == 1 else 3)
    if schema_version == 1:
        request = {"schema_name": "qcschema_input", "schema_version": 1, "molecule": molecule, **specification}
    else:
        request = {"schema_name": "qcschema_atomic_input", "schema_version": 2, "molecule": molecule,
                   "specification": specification}
    result = psi4.schema_wrapper.run_qcschema(request)
    document = json.loads(result.model_dump_json() if hasattr(result, "model_dump_json") else result.json())
    if not document.get("success"):
        raise RuntimeError(document.get("error"))
    return document


def _write(path, document):
    path.write_text(json.dumps(document, separators=(",", ":"), allow_nan=False) + "\n")
    return sha256(path.read_bytes()).hexdigest()


def _amplitudes(wavefunction, points, spins):
    """Psi4's own AO values times this wavefunction's coefficients, in energy order."""
    basis = wavefunction.basisset()
    ao = np.asarray([basis.compute_phi(*point) for point in points])
    by_spin = {}
    for spin in spins:
        beta = spin == "beta"
        coefficients = wavefunction.aotoso().nph[0] @ (wavefunction.Cb() if beta else wavefunction.Ca()).nph[0]
        energies = (wavefunction.epsilon_b() if beta else wavefunction.epsilon_a()).nph[0]
        order = np.argsort(energies, kind="stable")
        coefficients = coefficients[:, order]
        by_spin[spin] = {
            "energies": energies[order].tolist(),
            "valuesByOrbital": (ao @ coefficients).T.tolist(),
            "absoluteTermsByOrbital": (np.abs(ao) @ np.abs(coefficients)).T.tolist(),
        }
    return by_spin


def _provenance(method, evaluator):
    return {
        "program": "Psi4", "version": psi4.__version__,
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "script": "tools/fixtures/make_psi4_qcschema.py", "method": method, "evaluator": evaluator,
    }


def _water_orbitals(directory):
    name = "water_rhf_ccpvdz_psi4"
    keywords = {"scf_type": "pk", "puream": True}
    document = _run_schema(WATER, {
        "driver": "energy", "model": {"method": "hf", "basis": "cc-pvdz"}, "keywords": keywords,
        "protocols": {"wavefunction": "orbitals_and_eigenvalues", "stdout": False},
    }, schema_version=1)
    digest = _write(directory / f"{name}.qcschema.json", document)
    psi4.core.clean()
    psi4.set_options({"basis": "cc-pvdz", "reference": "rhf", **keywords})
    energy, wavefunction = psi4.energy("hf", molecule=psi4.geometry(WATER), return_wfn=True)
    assert abs(energy - document["properties"]["return_energy"]) < 1e-9
    points = _points()
    _write(directory / f"{name}.amplitudes.json", {
        "provenance": _provenance("RHF/cc-pVDZ (PK)", "BasisSet.compute_phi times the AO coefficients"),
        "qcschemaSha256": digest, "pointsBohr": points,
        "spins": _amplitudes(wavefunction, points, ["restricted"]),
    })


def _water_hessian(directory):
    name = "water_rhf_ccpvdz_hessian_psi4"
    keywords = {"scf_type": "pk"}
    document = _run_schema(WATER, {
        "driver": "hessian", "model": {"method": "hf", "basis": "cc-pvdz"}, "keywords": keywords,
        "protocols": {"stdout": False},
    }, schema_version=1)
    digest = _write(directory / f"{name}.qcschema.json", document)
    psi4.core.clean()
    psi4.set_options({"basis": "cc-pvdz", "reference": "rhf", **keywords})
    _, wavefunction = psi4.frequency("hf", molecule=psi4.geometry(WATER), return_wfn=True)
    analysis = wavefunction.frequency_analysis
    vibrational = [i for i, label in enumerate(analysis["TRV"].data) if label == "V"]
    modes = np.asarray(analysis["x"].data)[:, vibrational].T
    modes /= np.linalg.norm(modes, axis=1, keepdims=True)
    hessian = np.asarray(document["return_result"]).reshape(9, 9)
    assert np.max(np.abs(hessian - np.asarray(wavefunction.hessian()))) < 1e-8
    _write(directory / f"{name}.reference.json", {
        "provenance": _provenance("RHF/cc-pVDZ (PK) analytic Hessian",
                                  "psi4.frequency harmonic analysis (TRV == 'V' rows)"),
        "qcschemaSha256": digest,
        "frequencies": np.real(np.asarray(analysis["omega"].data)[vibrational]).tolist(),
        "modes": modes.reshape(len(vibrational), -1, 3).tolist(),
    })


def _methylene_orbitals(directory):
    name = "methylene_uhf_631gs_psi4"
    keywords = {"scf_type": "pk", "reference": "uhf", "puream": False}
    document = _run_schema(METHYLENE, {
        "driver": "gradient", "model": {"method": "hf", "basis": "6-31g*"}, "keywords": keywords,
        "protocols": {"wavefunction": "all", "stdout": False},
    }, schema_version=2)
    digest = _write(directory / f"{name}.qcschema.json", document)
    psi4.core.clean()
    psi4.set_options({"basis": "6-31g*", **keywords})
    _, wavefunction = psi4.gradient("hf", molecule=psi4.geometry(METHYLENE), return_wfn=True)
    assert abs(wavefunction.energy() - document["properties"]["return_energy"]) < 1e-9
    assert not wavefunction.basisset().has_puream()
    points = _points(20261205)
    _write(directory / f"{name}.amplitudes.json", {
        "provenance": _provenance("UHF/6-31G* (PK, Cartesian d)", "BasisSet.compute_phi times the AO coefficients"),
        "qcschemaSha256": digest, "pointsBohr": points,
        "spins": _amplitudes(wavefunction, points, ["alpha", "beta"]),
    })


def _neon_orbitals(directory):
    """Spherical f and g shells exercise the full angular order of Psi4's writer."""
    name = "neon_rhf_ccpvqz_psi4"
    geometry = "0 1\nNe 0 0 0\nno_com\nno_reorient\nsymmetry c1\n"
    keywords = {"scf_type": "pk", "puream": True}
    document = _run_schema(geometry, {
        "driver": "energy", "model": {"method": "hf", "basis": "cc-pvqz"}, "keywords": keywords,
        "protocols": {"wavefunction": "orbitals_and_eigenvalues", "stdout": False},
    }, schema_version=1)
    digest = _write(directory / f"{name}.qcschema.json", document)
    psi4.core.clean()
    psi4.set_options({"basis": "cc-pvqz", "reference": "rhf", **keywords})
    energy, wavefunction = psi4.energy("hf", molecule=psi4.geometry(geometry), return_wfn=True)
    assert abs(energy - document["properties"]["return_energy"]) < 1e-9
    assert wavefunction.basisset().max_am() == 4
    # Ne cc-pVQZ has degenerate p, d, f and g blocks. Evaluate the QCSchema
    # run's own coefficients, mapped back to Psi4's native AO order, so the
    # reference does not depend on an arbitrary rotation within a block.
    native = []
    offset = 0
    basis = wavefunction.basisset()
    for index in range(basis.nshell()):
        shell = basis.shell(index)
        size = shell.nfunction
        # Psi4 native pure order is m = 0, +1, -1, +2, -2, ... Psi4's writer
        # put native index (2l-1, ..., 1, 0, 2, ..., 2l) at position k.
        l = shell.am
        writer = list(range(2 * l - 1, 0, -2)) + [0] + list(range(2, 2 * l + 1, 2))
        inverse = [writer.index(i) for i in range(size)]
        native.extend(offset + k for k in inverse)
        offset += size
    nmo = len(document["wavefunction"]["scf_eigenvalues_a"])
    coefficients = np.asarray(document["wavefunction"]["scf_orbitals_a"]).reshape(basis.nbf(), nmo)[native, :]
    points = _points(20261204, 64)
    ao = np.asarray([basis.compute_phi(*point) for point in points])
    _write(directory / f"{name}.amplitudes.json", {
        "provenance": _provenance(
            "RHF/cc-pVQZ (PK, spherical)",
            "BasisSet.compute_phi times the QCSchema coefficients restored to Psi4 native AO order"),
        "qcschemaSha256": digest, "pointsBohr": points,
        "spins": {"restricted": {
            "energies": document["wavefunction"]["scf_eigenvalues_a"],
            "valuesByOrbital": (ao @ coefficients).T.tolist(),
            "absoluteTermsByOrbital": (np.abs(ao) @ np.abs(coefficients)).T.tolist(),
        }},
    })


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    psi4.core.be_quiet()
    psi4.set_num_threads(1)
    _water_orbitals(args.output)
    _water_hessian(args.output)
    _methylene_orbitals(args.output)
    _neon_orbitals(args.output)


if __name__ == "__main__":
    main()
