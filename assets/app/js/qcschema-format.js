(function (global) {
  'use strict';

  // Translate a QCSchema document into a VibeMol results v1 document. The
  // results reader then validates it and builds the scene records, so QCSchema
  // input follows the same validated path as native results files.
  //
  // Accepted documents: AtomicResult (v1 "qcschema_output", v2
  // "qcschema_atomic_result") and Molecule ("qcschema_molecule"). QCSchema
  // stores bohr, hartree and e*bohr, which match the results units directly.

  const RESULT_SCHEMAS = Object.freeze(['qcschema_output', 'qcschema_atomic_result']);
  const MOLECULE_SCHEMA = 'qcschema_molecule';
  const PRODUCER = 'VibeMol QCSchema reader';

  // CODATA 2018 SI values of E_h, a_0 and m_u, and the exact SI speed of light.
  // The same factor as python/vibemol/vibrations.py.
  const HARTREE_J = 4.3597447222071e-18;
  const BOHR_M = 5.29177210903e-11;
  const AMU_KG = 1.66053906660e-27;
  const SPEED_OF_LIGHT_M_S = 299792458;
  const WAVENUMBER_FACTOR = Math.sqrt(HARTREE_J / (AMU_KG * BOHR_M ** 2))
    / (2 * Math.PI * 100 * SPEED_OF_LIGHT_M_S);

  class QCSchemaError extends Error {
    constructor(code, path, message) {
      super(`QCSchema ${path}: ${message}`);
      this.name = 'QCSchemaError';
      this.code = code;
      this.path = path;
    }
  }

  function fail(code, path, message) {
    throw new QCSchemaError(code, path, message);
  }

  function isObject(value) {
    return value !== null && typeof value === 'object' && !Array.isArray(value);
  }

  function isQCSchema(doc) {
    return isObject(doc) && (RESULT_SCHEMAS.includes(doc.schema_name) || doc.schema_name === MOLECULE_SCHEMA);
  }

  // QCSchema permits numbers serialized as strings in basis data (for example
  // Basis Set Exchange exports). Every other value must already be numeric.
  function toNumber(value, path) {
    const number = typeof value === 'string' && value.trim() ? Number(value) : value;
    if (typeof number !== 'number' || !Number.isFinite(number)) fail('invalid-number', path, 'Expected a finite number.');
    return number;
  }

  function numbers(values, path, length) {
    if (!Array.isArray(values)) fail('invalid-type', path, 'Expected an array.');
    const flat = values.flat(Infinity).map((value, i) => toNumber(value, `${path}[${i}]`));
    if (length !== undefined && flat.length !== length) {
      fail('invalid-shape', path, `Expected ${length} values, found ${flat.length}.`);
    }
    return flat;
  }

  function rows(flat, width) {
    return Array.from({ length: flat.length / width }, (_, i) => flat.slice(i * width, (i + 1) * width));
  }

  function nearInteger(value, path) {
    const rounded = Math.round(toNumber(value, path));
    return Math.abs(rounded - value) <= 1e-8 ? rounded : null;
  }

  // ---- Molecule -----------------------------------------------------------

  function readMolecule(molecule, path) {
    if (!isObject(molecule)) fail('missing-field', path, 'A molecule object is required.');
    const symbols = molecule.symbols;
    if (!Array.isArray(symbols) || !symbols.length) fail('missing-field', `${path}.symbols`, 'Expected atom symbols.');
    const count = symbols.length;
    if (Array.isArray(molecule.real) && molecule.real.some(real => real === false)) {
      fail('unsupported', `${path}.real`, 'Ghost atoms are not supported.');
    }
    const table = global.ATOM_SYMBOL_TO_Z || {};
    const atomicNumbers = Array.isArray(molecule.atomic_numbers)
      ? molecule.atomic_numbers.map((z, i) => toNumber(z, `${path}.atomic_numbers[${i}]`))
      : symbols.map((symbol, i) => {
        const z = table[String(symbol).trim().toUpperCase()];
        if (!Number.isInteger(z)) fail('invalid-value', `${path}.symbols[${i}]`, `Unknown element "${symbol}".`);
        return z;
      });
    if (atomicNumbers.length !== count) fail('invalid-shape', `${path}.atomic_numbers`, 'Expected one atomic number per symbol.');
    const coordinates = rows(numbers(molecule.geometry, `${path}.geometry`, 3 * count), 3);
    const structure = { atomicNumbers, coordinates };
    if (molecule.molecular_charge !== undefined) {
      const charge = nearInteger(molecule.molecular_charge, `${path}.molecular_charge`);
      if (charge !== null) structure.charge = charge;
    }
    if (molecule.molecular_multiplicity !== undefined) {
      const multiplicity = nearInteger(molecule.molecular_multiplicity, `${path}.molecular_multiplicity`);
      if (multiplicity !== null && multiplicity >= 1) structure.multiplicity = multiplicity;
    }
    let masses = null;
    if (Array.isArray(molecule.masses)) masses = numbers(molecule.masses, `${path}.masses`, count);
    return { structure, masses, name: typeof molecule.name === 'string' ? molecule.name : '' };
  }

  // ---- Basis --------------------------------------------------------------

  function oddDoubleFactorial(power) {
    let product = 1;
    for (let k = 2 * power - 1; k > 1; k -= 2) product *= k;
    return product;
  }

  // Psi4 writes its internal shell coefficients, which already include each
  // primitive's axial normalization. Remove it so the coefficients multiply
  // normalized primitives (python/vibemol/psi4.py applies the same correction).
  function psi4Coefficient(l, exponent, coefficient) {
    const normalization = (2 * exponent / Math.PI) ** 0.75 * (4 * exponent) ** (l / 2);
    return coefficient * Math.sqrt(oddDoubleFactorial(l)) / normalization;
  }

  // Psi4 Cartesian functions share the axial radial factor. These MO factors
  // convert them to individually unit-normalized CCA components.
  function psi4CartesianScales(l) {
    const axial = oddDoubleFactorial(l);
    const scales = [];
    for (let x = l; x >= 0; x--) {
      for (let y = l - x; y >= 0; y--) {
        scales.push(Math.sqrt(oddDoubleFactorial(x) * oddDoubleFactorial(y) * oddDoubleFactorial(l - x - y) / axial));
      }
    }
    return scales;
  }

  // Psi4's QCSchema writer (1.10 through master as of December 2026) labels
  // its spherical AOs as CCA but writes them in descending m (+l ... -l): its
  // map takes Psi4's native order (0, +1, -1, +2, -2, ...) at indices
  // 2l-1, ..., 3, 1, 0, 2, 4, ..., 2l. Reverse each spherical shell to obtain
  // CCA order (-l ... +l). The fixture tests compare against Psi4 compute_phi.
  function shellSourceOrder(l, pure, psi4) {
    const size = pure ? 2 * l + 1 : (l + 1) * (l + 2) / 2;
    const order = Array.from({ length: size }, (_, i) => i);
    return psi4 && pure ? order.reverse() : order;
  }

  function readBasis(basis, atomCount, psi4) {
    const path = '$.wavefunction.basis';
    if (!isObject(basis) || !isObject(basis.center_data) || !Array.isArray(basis.atom_map)) {
      fail('missing-field', path, 'Expected center_data and atom_map.');
    }
    if (basis.atom_map.length !== atomCount) {
      fail('invalid-shape', `${path}.atom_map`, `Expected ${atomCount} entries, one per atom.`);
    }
    const shells = [];
    const scales = [];
    const order = [];
    basis.atom_map.forEach((label, atom) => {
      const center = basis.center_data[label];
      if (!isObject(center) || !Array.isArray(center.electron_shells)) {
        fail('missing-field', `${path}.center_data.${label}`, 'Expected electron_shells.');
      }
      center.electron_shells.forEach((shell, shellIndex) => {
        const at = `${path}.center_data.${label}.electron_shells[${shellIndex}]`;
        const exponents = numbers(shell.exponents, `${at}.exponents`);
        const momenta = Array.isArray(shell.angular_momentum) ? shell.angular_momentum : [];
        const contractions = Array.isArray(shell.coefficients) ? shell.coefficients : [];
        if (!momenta.length || !contractions.length) fail('missing-field', at, 'Expected angular_momentum and coefficients.');
        // One coefficient row per momentum (for example an sp shell), or a
        // general contraction of a single momentum with several rows.
        if (momenta.length !== 1 && momenta.length !== contractions.length) {
          fail('invalid-shape', at, 'Expected one coefficient row per angular momentum.');
        }
        const pure = shell.harmonic_type === 'spherical';
        if (!pure && shell.harmonic_type !== 'cartesian') {
          fail('invalid-value', `${at}.harmonic_type`, 'Expected "spherical" or "cartesian".');
        }
        contractions.forEach((row, rowIndex) => {
          const l = toNumber(momenta.length === 1 ? momenta[0] : momenta[rowIndex], `${at}.angular_momentum`);
          if (!Number.isInteger(l) || l < 0 || l > 4) {
            fail('unsupported', `${at}.angular_momentum`, 'Only s through g shells (l = 0–4) are supported.');
          }
          let coefficients = numbers(row, `${at}.coefficients[${rowIndex}]`, exponents.length);
          if (psi4) coefficients = coefficients.map((c, i) => psi4Coefficient(l, exponents[i], c));
          shells.push({ atom, l, pure, exponents: exponents.slice(), coefficients });
          const offset = order.length;
          const sourceOrder = shellSourceOrder(l, pure, psi4);
          order.push(...sourceOrder.map(i => offset + i));
          scales.push(...(psi4 && !pure ? psi4CartesianScales(l) : new Array(sourceOrder.length).fill(1)));
        });
      });
    });
    if (!shells.length) fail('missing-field', path, 'The basis contains no shells.');
    if (basis.nbf !== undefined && basis.nbf !== scales.length) {
      fail('invalid-shape', `${path}.nbf`, `Shells define ${scales.length} functions, not ${basis.nbf}.`);
    }
    return { shells, scales, order };
  }

  // ---- Orbitals -----------------------------------------------------------

  // Wavefunction fields such as orbitals_a name the field that holds the
  // returned quantity (for example "scf_orbitals_a").
  function resolve(wavefunction, key, fallback) {
    const pointer = wavefunction[key];
    if (typeof pointer === 'string' && wavefunction[pointer] !== undefined) return { value: wavefunction[pointer], name: pointer };
    if (Array.isArray(pointer)) return { value: pointer, name: key };
    if (wavefunction[fallback] !== undefined) return { value: wavefunction[fallback], name: fallback };
    return { value: undefined, name: key };
  }

  function aufbau(energies, count) {
    const order = energies.map((energy, i) => [energy, i]).sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    const occupations = new Array(energies.length).fill(0);
    order.slice(0, count).forEach(([, i]) => { occupations[i] = 1; });
    return occupations;
  }

  function readSpin(wavefunction, suffix, layout, electrons) {
    const { order, scales } = layout;
    const nbf = order.length;
    const path = '$.wavefunction';
    const orbitals = resolve(wavefunction, `orbitals_${suffix}`, `scf_orbitals_${suffix}`);
    const eigenvalues = resolve(wavefunction, `eigenvalues_${suffix}`, `scf_eigenvalues_${suffix}`);
    if (orbitals.value === undefined) return null;
    if (eigenvalues.value === undefined) fail('missing-field', `${path}.eigenvalues_${suffix}`, 'Orbitals need eigenvalues.');
    const energies = numbers(eigenvalues.value, `${path}.${eigenvalues.name}`);
    const nmo = energies.length;
    const matrix = numbers(orbitals.value, `${path}.${orbitals.name}`, nbf * nmo);
    const occupationField = resolve(wavefunction, `occupations_${suffix}`, `scf_occupations_${suffix}`);
    let occupations;
    if (occupationField.value !== undefined) {
      occupations = numbers(occupationField.value, `${path}.${occupationField.name}`, nmo);
    } else if (Number.isInteger(electrons)) {
      occupations = aufbau(energies, electrons);
    } else {
      fail('missing-field', `${path}.occupations_${suffix}`,
        'Orbital occupations are missing and no electron count is available.');
    }
    // QCSchema stores coefficients as an (nao, nmo) matrix in row-major order.
    const coefficients = Array.from({ length: nmo }, (_, mo) =>
      Array.from({ length: nbf }, (_, ao) => matrix[order[ao] * nmo + mo] * scales[ao]));
    return { energies, occupations, coefficients };
  }

  function readOrbitals(doc, atomCount, warnings) {
    const wavefunction = doc.wavefunction;
    if (!isObject(wavefunction) || !wavefunction.basis) return null;
    const creator = String(doc.provenance?.creator || '').trim().toLowerCase();
    const psi4 = creator === 'psi4';
    if (!psi4) {
      warnings.push({
        code: 'qcschema-unverified-producer', path: '$.provenance.creator',
        message: `Basis conventions were verified for Psi4 only; read "${doc.provenance?.creator || 'unknown'}" as standard QCSchema.`,
      });
    }
    const layout = readBasis(wavefunction.basis, atomCount, psi4);
    const { shells } = layout;
    const properties = isObject(doc.properties) ? doc.properties : {};
    const alpha = readSpin(wavefunction, 'a', layout, properties.calcinfo_nalpha);
    if (!alpha) return null;
    const beta = readSpin(wavefunction, 'b', layout, properties.calcinfo_nbeta);
    let sets;
    if (wavefunction.restricted !== false) {
      const occupations = alpha.occupations.map((occupation, i) => occupation + (beta ? beta.occupations[i] : occupation));
      sets = [{ spin: 'restricted', energies: alpha.energies, occupations, coefficients: alpha.coefficients }];
    } else {
      if (!beta) fail('missing-field', '$.wavefunction.orbitals_b', 'An unrestricted wavefunction needs beta orbitals.');
      sets = [{ spin: 'alpha', ...alpha }, { spin: 'beta', ...beta }];
    }
    return {
      basis: { conventions: { sphericalOrder: 'cca', cartesianOrder: 'cca', primitives: 'normalized' }, shells },
      orbitals: { sets },
    };
  }

  // ---- Harmonic analysis --------------------------------------------------

  function dot(a, b) {
    let sum = 0;
    for (let i = 0; i < a.length; i++) sum += a[i] * b[i];
    return sum;
  }

  function orthogonalize(vector, basis) {
    // Two passes of modified Gram-Schmidt keep the basis orthonormal to
    // machine precision.
    for (let pass = 0; pass < 2; pass++) {
      for (const q of basis) {
        const projection = dot(vector, q);
        for (let i = 0; i < vector.length; i++) vector[i] -= projection * q[i];
      }
    }
    return Math.sqrt(dot(vector, vector));
  }

  // Orthonormal mass-weighted basis perpendicular to rigid translations and
  // rotations, as in python/vibemol/vibrations.py.
  function internalBasis(coordinates, masses) {
    const n = 3 * masses.length;
    const total = masses.reduce((sum, m) => sum + m, 0);
    const center = [0, 1, 2].map(axis => coordinates.reduce((sum, row, i) => sum + masses[i] * row[axis], 0) / total);
    const centered = coordinates.map(row => row.map((value, axis) => value - center[axis]));
    const radius = Math.sqrt(centered.reduce((sum, row) => sum + dot(row, row), 0)) || 1;
    const rigid = [];
    for (let axis = 0; axis < 3; axis++) {
      const translation = new Float64Array(n);
      const rotation = new Float64Array(n);
      masses.forEach((mass, i) => {
        const root = Math.sqrt(mass);
        translation[3 * i + axis] = root;
        const [x, y, z] = centered[i];
        const cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]][axis];
        for (let k = 0; k < 3; k++) rotation[3 * i + k] = root * cross[k] / radius;
      });
      rigid.push(translation, rotation);
    }
    const tolerance = 1e-8 * Math.sqrt(total);
    const external = [];
    for (const vector of rigid) {
      const norm = orthogonalize(vector, external);
      if (norm > tolerance) external.push(vector.map(value => value / norm));
    }
    // Complete the space with Cartesian unit vectors, choosing the largest
    // remaining residual each time (pivoted Gram-Schmidt).
    const internal = [];
    const candidates = Array.from({ length: n }, (_, k) => {
      const vector = new Float64Array(n);
      vector[k] = 1;
      orthogonalize(vector, external);
      return vector;
    });
    while (internal.length < n - external.length) {
      let best = -1, bestNorm = 0;
      candidates.forEach((candidate, i) => {
        const norm = Math.sqrt(dot(candidate, candidate));
        if (norm > bestNorm) { best = i; bestNorm = norm; }
      });
      if (best < 0 || bestNorm < 1e-6) break;
      const [chosen] = candidates.splice(best, 1);
      const norm = orthogonalize(chosen, [...external, ...internal]);
      const q = chosen.map(value => value / norm);
      internal.push(q);
      for (const candidate of candidates) {
        const projection = dot(candidate, q);
        for (let i = 0; i < n; i++) candidate[i] -= projection * q[i];
      }
    }
    if (internal.length !== n - external.length) {
      fail('numerical', '$.molecule', 'Could not construct the internal vibrational coordinates.');
    }
    return internal;
  }

  // Cyclic Jacobi diagonalization of a dense symmetric matrix (row arrays).
  function eigenSymmetric(a) {
    const n = a.length;
    const v = Array.from({ length: n }, (_, i) => Float64Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
    const scale = Math.sqrt(a.reduce((sum, row) => sum + dot(row, row), 0)) || 1;
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
      if (Math.sqrt(off) <= 1e-15 * scale) break;
      for (let p = 0; p < n - 1; p++) {
        for (let q = p + 1; q < n; q++) {
          if (Math.abs(a[p][q]) <= 1e-300) continue;
          const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
          const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
          const c = 1 / Math.sqrt(t * t + 1);
          const s = t * c;
          for (let k = 0; k < n; k++) {
            const akp = a[k][p], akq = a[k][q];
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
          }
          for (let k = 0; k < n; k++) {
            const apk = a[p][k], aqk = a[q][k];
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
          }
          for (let k = 0; k < n; k++) {
            const vkp = v[k][p], vkq = v[k][q];
            v[k][p] = c * vkp - s * vkq;
            v[k][q] = s * vkp + c * vkq;
          }
        }
      }
    }
    const order = Array.from({ length: n }, (_, i) => i).sort((i, j) => a[i][i] - a[j][j]);
    return {
      values: order.map(i => a[i][i]),
      vectors: order.map(i => Float64Array.from({ length: n }, (_, k) => v[k][i])),
    };
  }

  // Return ascending wavenumbers (cm^-1, negative when imaginary) and
  // unit-norm Cartesian modes with shape (nmodes, natoms, 3).
  function harmonicAnalysis(coordinates, masses, hessian) {
    const n = 3 * masses.length;
    if (hessian.length !== n * n) fail('invalid-shape', '$.return_result', `Expected a ${n} × ${n} Hessian.`);
    if (!masses.every(m => m > 0)) fail('invalid-value', '$.molecule.masses', 'Masses must be positive.');
    const inverseRoots = Array.from({ length: n }, (_, k) => 1 / Math.sqrt(masses[Math.floor(k / 3)]));
    const weighted = Array.from({ length: n }, (_, i) => Float64Array.from({ length: n }, (_, j) =>
      0.5 * (hessian[i * n + j] + hessian[j * n + i]) * inverseRoots[i] * inverseRoots[j]));
    const basis = internalBasis(coordinates, masses);
    const projected = basis.map(qi => {
      const wq = Float64Array.from({ length: n }, (_, i) => dot(weighted[i], qi));
      return basis.map(qj => dot(qj, wq));
    }).map(row => Float64Array.from(row));
    const { values, vectors } = eigenSymmetric(projected);
    const frequencies = values.map(value => Math.sign(value) * Math.sqrt(Math.abs(value)) * WAVENUMBER_FACTOR);
    const modes = vectors.map(vector => {
      const cartesian = new Float64Array(n);
      basis.forEach((q, k) => { for (let i = 0; i < n; i++) cartesian[i] += vector[k] * q[i]; });
      for (let i = 0; i < n; i++) cartesian[i] *= inverseRoots[i];
      const norm = Math.sqrt(dot(cartesian, cartesian));
      return rows(Array.from(cartesian, value => value / norm), 3);
    });
    return { frequencies, modes };
  }

  function averageMasses(atomicNumbers, warnings) {
    const table = global.ATOM_Z_TO_DATA || {};
    warnings.push({
      code: 'qcschema-average-masses', path: '$.molecule.masses',
      message: 'The molecule has no masses; using standard atomic weights for the harmonic analysis.',
    });
    return atomicNumbers.map((z, i) => {
      const mass = table[z]?.mass;
      if (!(mass > 0)) fail('missing-field', `$.molecule.masses[${i}]`, `No mass is available for Z = ${z}.`);
      return mass;
    });
  }

  // ---- Document -----------------------------------------------------------

  function multiplicityPrefix(multiplicity) {
    return { 1: 'S', 2: 'D', 3: 'T', 4: 'Q' }[multiplicity] || `M${multiplicity}-`;
  }

  function specification(doc) {
    // v1 keeps driver/model at the top level; v2 nests them under input_data.
    const spec = isObject(doc.input_data?.specification) ? doc.input_data.specification : doc;
    return { driver: spec.driver, model: isObject(spec.model) ? spec.model : {} };
  }

  function groundState(doc, structure, driver, warnings) {
    const properties = isObject(doc.properties) ? doc.properties : {};
    const energy = properties.return_energy ?? (driver === 'energy' ? doc.return_result : undefined);
    if (typeof energy !== 'number' || !Number.isFinite(energy)) return null;
    const atomCount = structure.atomicNumbers.length;
    const multiplicity = structure.multiplicity ?? 1;
    const state = { index: 0, label: `${multiplicityPrefix(multiplicity)}0`, energy, multiplicity };
    const gradient = driver === 'gradient' ? doc.return_result : properties.return_gradient;
    if (gradient != null) state.gradient = rows(numbers(gradient, '$.return_result', 3 * atomCount), 3);
    // Use a dipole consistent with the state energy: Psi4's CURRENT DIPOLE,
    // or the SCF dipole when the result is itself an SCF energy.
    const current = doc.extras?.qcvars?.['CURRENT DIPOLE'];
    const scfLevel = typeof properties.scf_total_energy === 'number'
      && Math.abs(properties.scf_total_energy - energy) <= 1e-10;
    const dipole = current ?? (scfLevel ? properties.scf_dipole_moment : undefined);
    if (dipole != null) state.dipole = numbers(dipole, '$.properties.dipole', 3);
    else if (properties.scf_dipole_moment != null) {
      warnings.push({ code: 'qcschema-dipole-omitted', path: '$.properties.scf_dipole_moment',
        message: 'The SCF dipole does not describe this correlated energy and was not attached.' });
    }
    return state;
  }

  function title(name, structure, model, creator) {
    const label = name || structure.atomicNumbers.length + ' atoms';
    const method = [model.method && String(model.method).toUpperCase(), model.basis].filter(Boolean).join('/');
    return [label, method, creator && `(${creator})`].filter(Boolean).join(' ');
  }

  function toResults(doc) {
    if (!isQCSchema(doc)) fail('invalid-schema', '$.schema_name', 'Expected a QCSchema result or molecule.');
    const warnings = [];
    if (doc.schema_name === MOLECULE_SCHEMA) {
      const { structure, name } = readMolecule(doc, '$');
      return {
        doc: {
          schema: 'vibemol.results', version: 1, title: name || 'QCSchema molecule',
          source: { program: '', programVersion: '', method: '', producer: PRODUCER, created: '' },
          units: { length: 'bohr', energy: 'hartree', gradient: 'hartree/bohr', dipole: 'e*bohr', frequency: 'cm^-1', mass: 'amu' },
          structure,
        },
        warnings,
      };
    }
    if (doc.success === false) {
      const error = doc.error || {};
      const message = String(error.error_message || '').trim().split('\n').filter(Boolean).pop() || 'no message';
      fail('failed-calculation', '$.success', `The calculation failed (${error.error_type || 'error'}): ${message}`);
    }
    const molecule = doc.molecule ?? doc.input_data?.molecule;
    const { structure, masses, name } = readMolecule(molecule, '$.molecule');
    const { driver, model } = specification(doc);
    const creator = String(doc.provenance?.creator || '');
    const results = {
      schema: 'vibemol.results', version: 1, title: title(name, structure, model, creator),
      source: {
        program: creator, programVersion: String(doc.provenance?.version || ''),
        method: [model.method, model.basis].filter(Boolean).join('/'), producer: PRODUCER, created: '',
      },
      units: { length: 'bohr', energy: 'hartree', gradient: 'hartree/bohr', dipole: 'e*bohr', frequency: 'cm^-1', mass: 'amu' },
      structure,
    };
    const orbitals = readOrbitals(doc, structure.atomicNumbers.length, warnings);
    if (orbitals) Object.assign(results, orbitals);
    const state = groundState(doc, structure, driver, warnings);
    if (state) results.states = [state];
    const hessian = driver === 'hessian' ? doc.return_result : doc.properties?.return_hessian;
    if (hessian != null) {
      const atomCount = structure.atomicNumbers.length;
      const flat = numbers(hessian, '$.return_result', 9 * atomCount * atomCount);
      const { frequencies, modes } = harmonicAnalysis(structure.coordinates, masses
        || averageMasses(structure.atomicNumbers, warnings), flat);
      if (frequencies.length) {
        results.vibrations = {
          method: [results.source.method, 'Hessian'].filter(Boolean).join(' '),
          frequencies, modes, ...(state ? { state: 0 } : {}),
        };
      }
    }
    return { doc: results, warnings };
  }

  global.VibeMolQCSchema = Object.freeze({ isQCSchema, toResults, harmonicAnalysis });
})(typeof window !== 'undefined' ? window : globalThis);
