import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import vm from 'node:vm';
import { loadGlobalModules } from './load-global-module.mjs';

// Psi4 1.11 wrote these QCSchema documents. Their references come from separate
// Psi4 calculations with the same settings (tools/fixtures/make_psi4_qcschema.py).
const fixtures = new URL('../fixtures/qcschema/', import.meta.url);
const app = readFileSync(new URL('../../assets/app/js/app.js', import.meta.url), 'utf8');
const { VibeMolResultsFormat, VibeMolQCSchema } = loadGlobalModules(
  ['assets/app/js/parsers.js', 'assets/app/js/results-format.js', 'assets/app/js/qcschema-format.js'],
  { globals: { structuredClone, ATOM_SYMBOL_TO_Z: { H: 1, C: 6, O: 8 }, ATOM_Z_TO_DATA: { 1: { mass: 1.00784 }, 8: { mass: 15.999 } } } },
);

function appFunction(name) {
  const start = app.indexOf(`  function ${name}(`);
  const end = app.indexOf('\n  }\n', start);
  assert.ok(start >= 0 && end > start, name);
  return vm.runInNewContext(`(${app.slice(start, end + 4)})`, {});
}
const gridAxis = appFunction('buildMoldenAxisTables');
const count = appFunction('countMoldenShellFunctionCount');
const accumulate = appFunction('accumulateMoldenShellContribution');

// Values built inside the vm context are arrays of another realm.
const plain = value => JSON.parse(JSON.stringify(value));

function read(stem, suffix) {
  const bytes = readFileSync(new URL(`${stem}.${suffix}.json`, fixtures));
  return { bytes, json: JSON.parse(bytes) };
}

function load(stem) {
  const { bytes, json } = read(stem, 'qcschema');
  const translated = VibeMolQCSchema.toResults(json);
  const records = VibeMolResultsFormat.toRecords(translated.doc);
  return { bytes, source: json, ...translated, ...records };
}

// The app's own Molden shell evaluator, accumulated in float64 (as in
// results-orbitals.test.mjs) so only the float32 coefficient storage differs.
function evaluate(volume, point, index) {
  const data = new Float64Array(1);
  const { molden } = volume;
  const coefficients = molden.mos[index].coefficients;
  let offset = 0;
  for (const block of molden.basis.atomBlocks) {
    const atom = volume.atoms[block.atomIndex];
    const axes = point.map((value, axis) => gridAxis(1, value, 0, atom['xyz'[axis]]));
    for (const shell of block.shells) {
      const flags = shell.angularRepresentation
        ? { ...molden.angularFlags, [shell.label]: shell.angularRepresentation }
        : molden.angularFlags;
      const end = offset + count(shell.label, flags);
      accumulate(data, [1, 1, 1], ...axes, shell, coefficients.subarray(offset, end), flags);
      offset = end;
    }
  }
  assert.equal(offset, coefficients.length);
  return data[0];
}

function compareOrbitals(stem, volume, spinOffsets) {
  const { bytes } = read(stem, 'qcschema');
  const reference = read(stem, 'amplitudes').json;
  assert.equal(createHash('sha256').update(bytes).digest('hex'), reference.qcschemaSha256);
  const points = reference.pointsBohr;
  const failures = [];
  const worst = { ratio: 0, energy: 0 };
  for (const [spin, offset] of Object.entries(spinOffsets)) {
    const expected = reference.spins[spin];
    expected.valuesByOrbital.forEach((values, orbital) => {
      const mo = volume.molden.mos[offset + orbital];
      const energyError = Math.abs(mo.energy - expected.energies[orbital]);
      const actual = points.map(point => evaluate(volume, point, offset + orbital));
      // Orbital phases are arbitrary between the two Psi4 runs.
      const sign = actual.reduce((sum, value, i) => sum + value * values[i], 0) < 0 ? -1 : 1;
      let ratio = 0, at = 0;
      actual.forEach((value, i) => {
        const bound = 2 ** -23 * expected.absoluteTermsByOrbital[orbital][i] + 1e-12;
        const r = Math.abs(sign * value - values[i]) / bound;
        if (r > ratio) { ratio = r; at = i; }
      });
      const receipt = { stem, spin, orbital, ratio, energyError, point: points[at], actual: sign * actual[at], expected: values[at] };
      console.log('[qcschema-mo] ' + JSON.stringify(receipt));
      worst.ratio = Math.max(worst.ratio, ratio);
      worst.energy = Math.max(worst.energy, energyError);
      if (!(ratio <= 1) || !(energyError <= 1e-9)) failures.push(receipt);
    });
  }
  console.log('[qcschema-mo-worst] ' + JSON.stringify({ stem, ...worst }));
  assert.deepEqual(failures, []);
}

test('Psi4 v1 RHF water orbitals match Psi4 compute_phi at 200 points', () => {
  const { doc, volume, warnings, source } = load('water_rhf_ccpvdz_psi4');
  assert.deepEqual(plain(warnings), []);
  assert.equal(doc.orbitals.sets.length, 1);
  assert.equal(doc.orbitals.sets[0].spin, 'restricted');
  // The orbitals_and_eigenvalues protocol omits occupations; five doubly
  // occupied orbitals follow from calcinfo_nalpha/nbeta.
  assert.deepEqual(plain(doc.orbitals.sets[0].occupations), [2, 2, 2, 2, 2, ...new Array(19).fill(0)]);
  assert.equal(doc.states[0].label, 'S0');
  assert.equal(doc.states[0].energy, source.properties.return_energy);
  assert.equal(doc.states[0].dipole.length, 3);
  assert.equal(volume.molden.moCount, 24);
  compareOrbitals('water_rhf_ccpvdz_psi4', volume, { restricted: 0 });
});

test('Psi4 v2 UHF Cartesian methylene orbitals match Psi4 compute_phi for both spins', () => {
  const { doc, volume, source, warnings } = load('methylene_uhf_631gs_psi4');
  assert.deepEqual(plain(warnings), []);
  assert.deepEqual(plain(doc.orbitals.sets.map(set => set.spin)), ['alpha', 'beta']);
  assert.ok(doc.basis.shells.every(shell => !shell.pure));
  assert.equal(doc.structure.multiplicity, 3);
  assert.equal(doc.states[0].label, 'T0');
  assert.deepEqual(plain(doc.states[0].gradient.flat()), source.return_result);
  assert.deepEqual(plain(doc.orbitals.sets.map(set => set.occupations.reduce((a, b) => a + b, 0))), [5, 3]);
  compareOrbitals('methylene_uhf_631gs_psi4', volume, { alpha: 0, beta: 19 });
});

test('Psi4 spherical neon through g shells matches Psi4 compute_phi', () => {
  const { doc, volume, warnings } = load('neon_rhf_ccpvqz_psi4');
  assert.deepEqual(plain(warnings), []);
  assert.deepEqual(plain([...new Set(doc.basis.shells.map(shell => shell.l))]), [0, 1, 2, 3, 4]);
  assert.ok(doc.basis.shells.every(shell => shell.pure));
  assert.equal(volume.molden.moCount, 55);
  compareOrbitals('neon_rhf_ccpvqz_psi4', volume, { restricted: 0 });
});

test('Psi4 hessian harmonic analysis matches Psi4 frequencies and modes', () => {
  const { doc, vibrationPayload, warnings, source } = load('water_rhf_ccpvdz_hessian_psi4');
  assert.deepEqual(plain(warnings), []);
  assert.equal(doc.orbitals, undefined);
  const reference = read('water_rhf_ccpvdz_hessian_psi4', 'reference').json;
  // Psi4's harmonic analysis uses CODATA 2014; VibeMol uses CODATA 2018.
  // Compare on Psi4's recorded factor.
  const psi4Factor = JSON.parse(readFileSync(new URL('../fixtures/results/psi4-wavenumber-factor.json', import.meta.url))).factor;
  // CODATA 2018 E_h, a_0 and m_u with the exact speed of light, as in vibrations.py.
  const codata2018 = Math.sqrt(4.3597447222071e-18 / (1.66053906660e-27 * 5.29177210903e-11 ** 2))
    / (2 * Math.PI * 100 * 299792458);
  const factorRatio = psi4Factor / codata2018;
  assert.equal(doc.vibrations.frequencies.length, 3);
  assert.equal(doc.vibrations.state, 0);
  assert.equal(vibrationPayload.frequencies.length, 3);
  const failures = [];
  doc.vibrations.frequencies.forEach((frequency, mode) => {
    const scaled = frequency * factorRatio;
    const frequencyError = Math.abs(scaled - reference.frequencies[mode]);
    const overlap = Math.abs(doc.vibrations.modes[mode].flat().reduce((sum, value, i) => sum + value * reference.modes[mode].flat()[i], 0));
    const receipt = { mode, frequency, scaled, expected: reference.frequencies[mode], frequencyError, overlap };
    console.log('[qcschema-vibration] ' + JSON.stringify(receipt));
    if (!(frequencyError <= 1e-6) || !(Math.abs(overlap - 1) <= 1e-8)) failures.push(receipt);
  });
  assert.deepEqual(failures, []);
  assert.equal(source.return_result.length, 81);
});

test('QCSchema molecules load as structures and invalid inputs are refused with paths', () => {
  const molecule = { schema_name: 'qcschema_molecule', schema_version: 2, symbols: ['O', 'H', 'H'],
    geometry: [0, 0, 0, 0, 1.43, 1.1, 0, -1.43, 1.1], name: 'water', molecular_charge: 0, molecular_multiplicity: 1 };
  const { doc } = VibeMolQCSchema.toResults(molecule);
  assert.deepEqual(plain(VibeMolResultsFormat.validate(doc).warnings), []);
  assert.deepEqual(plain(doc.structure), { atomicNumbers: [8, 1, 1], coordinates: [[0, 0, 0], [0, 1.43, 1.1], [0, -1.43, 1.1]], charge: 0, multiplicity: 1 });
  assert.equal(VibeMolQCSchema.isQCSchema({ schema: 'vibemol.results' }), false);

  assert.throws(() => VibeMolQCSchema.toResults({ ...molecule, real: [true, false, true] }),
    { code: 'unsupported', path: '$.real' });
  assert.throws(() => VibeMolQCSchema.toResults({ ...molecule, geometry: [0, 0, 0] }),
    { code: 'invalid-shape', path: '$.geometry' });

  const { json } = read('water_rhf_ccpvdz_psi4', 'qcschema');
  const unconverted = structuredClone(json);
  unconverted.wavefunction.basis.center_data['CC-PVDZ_O1'].electron_shells[0].angular_momentum = [5];
  assert.throws(() => VibeMolQCSchema.toResults(unconverted), { code: 'unsupported' });
  const truncated = structuredClone(json);
  truncated.wavefunction.scf_orbitals_a.pop();
  assert.throws(() => VibeMolQCSchema.toResults(truncated), { code: 'invalid-shape', path: '$.wavefunction.scf_orbitals_a' });
  const other = structuredClone(json);
  other.provenance.creator = 'Other';
  assert.deepEqual(plain(VibeMolQCSchema.toResults(other).warnings.map(warning => warning.code)), ['qcschema-unverified-producer']);
});
