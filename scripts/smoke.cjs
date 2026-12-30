const path = require('node:path'),
  fs = require('node:fs')
const { spawnSync } = require('node:child_process')
const dir = fs.mkdtempSync(path.join(process.cwd(), 'checks-'))
const dev = process.argv.includes('--dev')
const exe = dev ? require('electron') : path.resolve('release/win-unpacked/Molecule Workbench.exe')
console.log('Report in ' + dir)
for (const pass of [1, 2]) {
  const env = { ...process.env, MW_TEST_DIR: dir, MW_REOPEN_ONLY: pass === 2 ? '1' : '0' }
  if (!dev) {
    env.PATH = path.join(process.env.SystemRoot, 'System32')
    for (const k of ['PYTHONHOME', 'PYTHONPATH', 'CHEMISTRY_PYTHON', 'VIRTUAL_ENV']) delete env[k]
  }
  delete env.ELECTRON_RUN_AS_NODE
  const run = spawnSync(exe, [...(dev ? ['.'] : []), '--workbench-smoke'], {
    env,
    windowsHide: true,
    timeout: 150000,
    encoding: 'utf8',
  })
  const error = path.join(dir, 'error.txt')
  if (run.status !== 0 || fs.existsSync(error)) {
    console.error(run.error, run.stdout, run.stderr)
    if (fs.existsSync(error)) console.error(fs.readFileSync(error, 'utf8'))
    process.exit(1)
  }
  const file = pass === 1 ? 'checks.json' : 'reopened.png'
  if (!fs.existsSync(path.join(dir, file))) throw Error('Missing ' + file)
  if (pass === 1) console.log(fs.readFileSync(path.join(dir, file), 'utf8'))
}
console.log('Both isolated launches passed.')
