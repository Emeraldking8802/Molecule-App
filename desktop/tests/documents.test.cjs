const test = require('node:test');
const assert = require('node:assert/strict');
const { mkdtemp, readdir, readFile, writeFile, unlink, rmdir } = require('node:fs/promises');
const { join } = require('node:path');
const { WorkspaceFiles, suggestedFile, writeAtomic } = require('../../dist-electron/documents.js');

async function fixture(t) {
  const root = await mkdtemp(join(__dirname, 'mwb-'));
  const a = join(root, 'Alpha.mwb'), b = join(root, 'Beta.mwb');
  const chooser = { open: async () => b, save: async () => a };
  const files = new WorkspaceFiles(chooser);
  t.after(async () => {
    // This fixture creates files only in its own new, flat test directory.
    for (const name of await readdir(root)) await unlink(join(root, name));
    await rmdir(root);
  });
  return { files, chooser, a, b, root };
}

const project = JSON.stringify({ name: 'H₂O · 104°', version: 1 });
const updated = JSON.stringify({ name: 'CO₂', version: 1 });

test('save as, save, new and cancel keep paths isolated', async t => {
  const { files, chooser, a } = await fixture(t);
  assert.equal(await files.save(project, 'Water', false), a);
  assert.equal(await readFile(a, 'utf8'), project);
  chooser.save = async () => null;
  assert.equal(await files.save(updated, 'Carbon dioxide', true), null);
  assert.equal(await readFile(a, 'utf8'), project);
  assert.equal(await files.save(updated, 'Carbon dioxide', false), a);
  files.resetPath();
  assert.equal(await files.save(project, 'Water', false), null);
  assert.equal(await readFile(a, 'utf8'), updated);
});

test('open commits a path only after validation', async t => {
  const { files, a, b } = await fixture(t);
  await files.save(project, 'Water', false);
  await writeFile(b, updated);
  assert.deepEqual(await files.open(), { path: b, content: updated });
  // Simulate rejected schema by never committing B.
  assert.equal(await files.save(project, 'Water', false), a);
  assert.throws(() => files.commitOpen(), /no validated project/);
  await files.open();
  files.commitOpen();
  assert.equal(await files.save(project, 'Water', false), b);
  assert.equal(await readFile(b, 'utf8'), project);
});

test('bad, canceled and oversized opens preserve the existing project', async t => {
  const { files, chooser, a, b } = await fixture(t);
  await files.save(project, 'water', false);
  for (const [data, error] of [['{', /invalid JSON/], [Buffer.from([0xff]), /UTF-8/],
      [Buffer.alloc(8 * 1024 * 1024 + 1), /8 MiB/]]) {
    await writeFile(b, data);
    await assert.rejects(files.open(), error);
    assert.throws(() => files.commitOpen(), /no validated project/);
  }
  chooser.open = async () => null;
  assert.equal(await files.open(), null);
  assert.equal(await files.save(updated, 'CO2', false), a);
});

test('a failed replace preserves the good file and cleans up only the staging file', async t => {
  const { a, root } = await fixture(t);
  await writeFile(a, project);
  await assert.rejects(writeAtomic(a, updated, async path => {
    assert.equal(await readFile(path, 'utf8'), updated);
    throw new Error('simulated replacement error');
  }), /simulated replacement error/);
  assert.deepEqual(await readdir(root), ['Alpha.mwb']);
  assert.equal(await readFile(a, 'utf8'), project);
});

test('outside edits require a new file choice', async t => {
  const { files, a, b, chooser } = await fixture(t);
  await files.save(project, 'Water', false);
  await writeFile(a, updated);
  await assert.rejects(files.save(project, 'Water', false), /changed on disk/);
  assert.equal(await readFile(a, 'utf8'), updated);
  chooser.save = async () => b;
  assert.equal(await files.save(project, 'New', true), b);
});

test('reentrant file operations cannot redirect the pending save', async t => {
  const { files, a, chooser } = await fixture(t);
  let finish;
  chooser.save = () => new Promise(resolve => { finish = resolve; });
  const first = files.save(project, 'Water', false);
  assert.equal(files.busy, true);
  await assert.rejects(files.open(), /finish/);
  assert.throws(() => files.resetPath(), /finish/);
  finish(a);
  assert.equal(await first, a);
  assert.equal(files.busy, false);
});

test('export accepts a PNG and leaves the current project selected', async t => {
  const { files, chooser, a, root } = await fixture(t);
  await files.save(project, 'Water', false);
  const path = join(root, 'Figure.png');
  const onePixel = 'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mP8/x8AAwMCAO+jRZkAAAAASUVORK5CYII=';
  chooser.save = async () => path;
  await assert.rejects(files.exportPng('xyz', 'bad'), /PNG/);
  await assert.rejects(files.exportPng('YWFh', 'bad'), /incomplete/);
  assert.equal(await files.exportPng(onePixel, 'Water'), path);
  assert.deepEqual(await readFile(path), Buffer.from(onePixel, 'base64'));
  assert.equal(await files.save(updated, 'CO2', false), a);
});

test('file suggestions cannot redirect output or inject a second extension', async t => {
  assert.equal(suggestedFile('../../..\\molecule.mwb', 'png'), 'molecule.png');
  assert.equal(suggestedFile('NUL', 'mwb'), 'Molecule.mwb');
  assert.equal(suggestedFile('H₂O', 'mwb'), 'H₂O.mwb');
  const { files, chooser, root } = await fixture(t);
  chooser.save = async () => join(root, 'unsafe.txt');
  await assert.rejects(files.save(project, 'water', false), /extension/);
  assert.deepEqual(await readdir(root), []);
});
