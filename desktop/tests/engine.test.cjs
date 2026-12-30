const test = require('node:test');
const assert = require('node:assert/strict');
const { join } = require('node:path');
const { EngineClient } = require('../../dist-electron/engine.js');
const { validateRequest } = require('../../dist-electron/contracts.js');

function setup(t, executable = process.execPath) {
  const notices = [];
  const client = new EngineClient({
    cwd: __dirname, executable,
    args: [join(__dirname, 'connection-fixture.cjs')],
    packaged: true,
  }, message => notices.push(message));
  t.after(() => client.stop());
  return { client, notices };
}

test('command boundary accepts only supported data', () => {
  assert.deepEqual(validateRequest('resolve', { input: 'O₃', injected: true }),
    { command: 'resolve', payload: { input: 'O₃', input_kind: 'auto' } });
  assert.deepEqual(validateRequest('health', { input: 'x' }), { command: 'health', payload: {} });
  assert.throws(() => validateRequest('invalid', {}), /Unsupported/);
  assert.throws(() => validateRequest('geometry', { smiles: 'O', seed: NaN }), /seed/);
  assert.throws(() => validateRequest('resolve', { input: 'C\nC' }), /single line/);
  assert.throws(() => validateRequest('resolve', { input: 'CO', input_kind: 'xyz' }), /SMILES/);
  assert.throws(() => validateRequest('restore', { smiles: 'O', name: 'Water', geometry: {} }), /geometry/);
});

test('Unicode survives chunk boundaries and a subsequent health request', async t => {
  const { client, notices } = setup(t);
  const input = 'CO₂ ⚠ × → NH₄⁺';
  assert.equal(await client.request('resolve', { input }), input);
  assert.deepEqual(await client.request('health', {}), { status: 'ok' });
  assert.deepEqual(notices, []);
});

test('replies arriving in reverse order stay attached to the correct promises', async t => {
  const { client } = setup(t);
  const first = client.request('resolve', { input: 'reversed' });
  const next = client.request('resolve', { input: 'second' });
  assert.deepEqual(await Promise.all([first, next]), ['reversed', 'second']);
});

test('a structured rejection leaves the engine usable', async t => {
  const { client, notices } = setup(t);
  await assert.rejects(client.request('resolve', { input: 'bad input' }), /valid input/);
  assert.deepEqual(await client.request('health', {}), { status: 'ok' });
  assert.deepEqual(notices, []);
});

for (const [input, reason] of [
  ['broken', /invalid reply/], ['invalid UTF8', /invalid reply/], ['end', /stopped/], ['hang', /too long/],
]) {
  test('auto recovery after ' + input, async t => {
    const { client, notices } = setup(t);
    const pending = client.request('resolve', { input: 'reversed' });
    const problem = client.request('resolve', { input }, input === 'hang' ? 120 : 5000);
    await Promise.all([assert.rejects(pending, reason), assert.rejects(problem, reason)]);
    assert.equal(notices.length, 1);
    assert.deepEqual(await client.request('health', {}), { status: 'ok' });
    assert.equal(notices.length, 1);
  });
}

test('a canceled geometry request cannot poison the new worker', async t => {
  const { client, notices } = setup(t);
  const old = client.request('geometry', { input: 'hang' });
  const rejected = assert.rejects(old, /canceled/);
  const stopping = client.stop();
  const newRequest = client.request('health', {});
  await Promise.all([rejected, stopping]);
  assert.deepEqual(await newRequest, { status: 'ok' });
  assert.deepEqual(notices, []);
});

test('forced offline event is explicit and recoverable', async t => {
  const { client, notices } = setup(t);
  await client.request('health', {});
  await client.stop(true);
  assert.match(notices[0], /Retry/);
  assert.deepEqual(await client.request('health', {}), { status: 'ok' });
});

test('missing packaged helper rejects promptly', async t => {
  const { client, notices } = setup(t, join(__dirname, 'not-a-binary.exe'));
  await assert.rejects(client.request('health', {}), /could not start/);
  assert.equal(notices.length, 1);
});
