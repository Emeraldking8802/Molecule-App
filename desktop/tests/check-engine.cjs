/** End-to-end bridge checks using the frozen Windows helper, without Electron. */
const assert = require('node:assert/strict');
const { resolve, dirname } = require('node:path');
const { EngineClient } = require('../../dist-electron/engine.js');
const { validateRequest } = require('../../dist-electron/contracts.js');

async function verify() {
  const executable = resolve(process.argv[2] || 'build/chemistry-sidecar/chemistry-sidecar.exe');
  const launch = { executable, cwd: dirname(dirname(executable)), args: [], packaged: true };
  const notices = [];
  const resolver = new EngineClient(launch, msg => notices.push(msg));
  const models = new EngineClient(launch, msg => notices.push(msg));
  const call = (name, raw) => {
    const { command, payload } = validateRequest(name, raw);
    const worker = command === 'geometry' ? models : resolver;
    return worker.request(command, payload);
  };
  const lookup = input => call('resolve', { input, input_kind: 'auto' });
  try {
    const ready = await call('health');
    assert.equal(ready.rdkit_available, true);
    const [water, co2, co, pair] = await Promise.all(['water', 'CO₂', 'CO', 'C₃H₆O'].map(lookup));
    assert.equal(water.selected.formula, 'H2O');
    assert.equal(co2.formula, 'CO2');
    assert.equal(co.kind, 'ambiguous');
    assert.ok(pair.candidates.some(m => m.name.toLowerCase() === 'acetone'));
    assert.ok(pair.candidates.some(m => m.name.toLowerCase() === 'propanal'));
    await assert.rejects(lookup('H0'));
    assert.equal((await call('health')).status, 'ok');
    assert.ok((await call('library')).length >= 2);

    const { smiles, name } = water.selected;
    const geometry = await call('geometry', { smiles, seed: 12648430 });
    assert.equal(geometry.atoms.length, 3);
    const restored = await call('restore', { name, smiles, geometry });
    assert.equal(restored.name, name);
    assert.equal(restored.smiles, smiles);
    await assert.rejects(call('restore', { name: 'different', smiles, geometry }));
    assert.deepEqual(notices, []);

    await resolver.stop(true);
    assert.equal(notices.length, 1);
    assert.deepEqual(await call('health'), ready);
    assert.equal((await lookup('water')).selected.smiles, smiles);
    console.log('Frozen engine passed IPC, UTF-8, identity, model, restore, failure and restart checks.');
  } finally {
    await Promise.all([resolver.stop(), models.stop()]);
  }
}

verify().catch(error => { console.error(error); process.exitCode = 1; });
