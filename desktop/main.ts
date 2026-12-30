import {
  app,
  BrowserWindow,
  dialog,
  ipcMain,
  Menu,
  nativeTheme,
  session,
  type IpcMainEvent,
  type IpcMainInvokeEvent,
} from 'electron'
import { existsSync, mkdirSync, mkdtempSync, realpathSync, writeFileSync } from 'node:fs'
import { isAbsolute, join, parse, resolve, sep } from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'
import { type Reply, validateRequest } from './contracts'
import { WorkspaceFiles, type FileChooser } from './documents'
import { EngineClient, type Launch } from './engine'

const title = 'Molecule Workbench'
const smokeRequested = process.argv.includes('--workbench-smoke')

function configureProfile(): string | undefined {
  if (!smokeRequested) {
    const dir = join(app.getPath('appData'), 'Molecule Workbench 2')
    mkdirSync(dir, { recursive: true })
    app.setPath('userData', dir)
    app.setPath('sessionData', dir)
    return
  }
  const dest = process.env.MW_TEST_DIR
  if (!dest || !isAbsolute(dest)) throw new Error('Smoke mode requires an absolute MW_TEST_DIR.')
  mkdirSync(dest, { recursive: true })
  const output = realpathSync(dest)
  if (output === parse(output).root) throw new Error('Use a dedicated folder for smoke results.')
  const isolated = mkdtempSync(join(output, 'profile-'))
  app.setPath('userData', isolated)
  app.setPath('sessionData', isolated)
  app.setPath('crashDumps', isolated)
  app.setAppLogsPath(isolated)
  return output
}

let smoke: string | undefined
try {
  smoke = configureProfile()
} catch (error) {
  console.error(error)
  if (!smokeRequested) dialog.showErrorBox(title, 'Could not prepare a local application profile.')
  app.exit(1)
}

let win: BrowserWindow | undefined
let dirty = false
let exiting = false
let service: EngineClient
let models: EngineClient
const assets = join(app.getAppPath(), 'dist')
const entry = join(assets, 'index.html')
const entryURL = pathToFileURL(entry).href

function fail(error: unknown) {
  if (exiting) return
  exiting = true
  const message = error instanceof Error ? error.stack || error.message : String(error)
  if (smoke) {
    try {
      writeFileSync(join(smoke, 'error.txt'), message, { flag: 'wx' })
    } catch {
      console.error(message)
    }
  } else {
    dialog.showErrorBox(
      title,
      'Could not load the workspace. Check that all application files were extracted.\n\n' +
        (error instanceof Error ? error.message : 'Unexpected startup failure.'),
    )
  }
  void service?.stop()
  void models?.stop()
  app.exit(1)
}

function chooser(owner: BrowserWindow): FileChooser {
  return {
    async open() {
      if (smoke) return join(smoke, 'Example.mwb')
      const selection = await dialog.showOpenDialog(owner, {
        title: 'Open project',
        properties: ['openFile'],
        filters: [{ name: 'Molecule Workbench project', extensions: ['mwb'] }],
      })
      return selection.canceled ? null : (selection.filePaths[0] ?? null)
    },
    async save(name, kind) {
      if (smoke) return join(smoke, kind === 'mwb' ? 'Example.mwb' : 'Figure.png')
      const project = kind === 'mwb'
      const selection = await dialog.showSaveDialog(owner, {
        title: project ? 'Save project' : 'Export figure',
        defaultPath: name,
        filters: [{ name: project ? 'Molecule Workbench project' : 'PNG image', extensions: [kind] }],
      })
      return selection.canceled ? null : (selection.filePath ?? null)
    },
  }
}

function confirmDiscard(owner: BrowserWindow): boolean {
  if (smoke) return true
  return (
    dialog.showMessageBoxSync(owner, {
      type: 'warning',
      title,
      message: 'Discard unsaved changes?',
      detail: 'Cancel to return to the workspace and save a copy.',
      buttons: ['Cancel', 'Discard changes'],
      cancelId: 0,
      defaultId: 0,
      noLink: true,
    }) === 1
  )
}

function trusted(event: IpcMainInvokeEvent | IpcMainEvent): boolean {
  if (!win || win.isDestroyed() || !event.senderFrame) return false
  return (
    event.sender === win.webContents &&
    event.senderFrame === win.webContents.mainFrame &&
    event.senderFrame.url === entryURL
  )
}

function handle(channel: string, run: (...args: unknown[]) => unknown) {
  ipcMain.handle(channel, async (event, ...args): Promise<Reply<unknown>> => {
    if (!trusted(event)) return { ok: false, message: 'Unrecognized window.' }
    try {
      return { ok: true, value: await run(...args) }
    } catch (error) {
      return {
        ok: false,
        message: error instanceof Error ? error.message : 'This action could not be completed.',
      }
    }
  })
}

function registerBridge(owner: BrowserWindow, files: WorkspaceFiles) {
  handle('engine:call', (name, args) => {
    const { command, payload } = validateRequest(name, args)
    return command === 'geometry'
      ? models.request(command, payload, 150000)
      : service.request(command, payload)
  })
  handle('engine:cancelGeometry', () => models.stop())
  handle('document:open', () => files.open())
  handle('document:commit', () => files.commitOpen())
  handle('document:reset', () => files.resetPath())
  handle('document:save', (content, name, saveAs) => files.save(content, name, saveAs))
  handle('document:png', (data, name) => files.exportPng(data, name))
  handle('document:discard', () => confirmDiscard(owner))
  ipcMain.on('document:dirty', (event, value) => {
    if (!trusted(event) || typeof value !== 'boolean') return
    dirty = value
    owner.setTitle((dirty ? '• ' : '') + title)
  })
}

function configureOffline() {
  const local = session.defaultSession
  local.setPermissionCheckHandler(() => false)
  local.setPermissionRequestHandler((_contents, _permission, answer) => answer(false))
  local.on('will-download', (event) => event.preventDefault())
  local.webRequest.onBeforeRequest((request, finish) => {
    // Only the bundled app may load from disk. In-memory images power figure export.
    let allowed = /^(data|blob):/.test(request.url)
    if (request.url.startsWith('file:')) {
      try {
        const file = resolve(fileURLToPath(request.url))
        allowed = file.startsWith(assets + sep)
      } catch {
        allowed = false
      }
    }
    finish({ cancel: !allowed })
  })
}

function dimension(raw: string | undefined, min: number, max: number, fallback: number) {
  const value = Number(raw)
  return Number.isFinite(value) && value >= min && value <= max ? value : fallback
}

async function start() {
  Menu.setApplicationMenu(null)
  configureOffline()
  const launch: Launch = app.isPackaged
    ? {
        executable: join(process.resourcesPath, 'chemistry-sidecar', 'chemistry-sidecar.exe'),
        args: [],
        cwd: process.resourcesPath,
        packaged: true,
      }
    : {
        executable: process.env.CHEMISTRY_PYTHON || 'python3.11',
        args: ['-B', '-X', 'utf8', '-u', '-m', 'chemistry.protocol'],
        cwd: app.getAppPath(),
        packaged: false,
      }
  const icon = join(app.getAppPath(), 'resources', 'icon.ico')
  const owner = new BrowserWindow({
    title,
    width: smoke ? dimension(process.env.MW_TEST_WIDTH, 800, 4096, 1500) : 1500,
    height: smoke ? dimension(process.env.MW_TEST_HEIGHT, 540, 2160, 940) : 940,
    minWidth: 800,
    minHeight: 540,
    useContentSize: true,
    show: false,
    enableLargerThanScreen: !!smoke,
    frame: !smoke,
    backgroundColor: nativeTheme.shouldUseDarkColors ? '#111b2a' : '#f6f8fb',
    icon: existsSync(icon) ? icon : undefined,
    webPreferences: {
      preload: join(__dirname, 'preload.js'),
      sandbox: true,
      contextIsolation: true,
      nodeIntegration: false,
      webSecurity: true,
      allowRunningInsecureContent: false,
      devTools: !app.isPackaged,
      backgroundThrottling: !smoke,
      spellcheck: false,
    },
  })
  win = owner
  const contents = owner.webContents
  service = new EngineClient(launch, (message) => {
    if (!contents.isDestroyed()) contents.send('engine:offline', message)
  })
  // A slower embedding can be canceled without taking the resolver offline.
  models = new EngineClient(launch, () => {})
  const files = new WorkspaceFiles(chooser(owner))
  registerBridge(owner, files)
  contents.setWindowOpenHandler(() => ({ action: 'deny' }))
  contents.on('will-navigate', (event) => event.preventDefault())
  contents.on('will-attach-webview', (event) => event.preventDefault())
  contents.on('page-title-updated', (event) => event.preventDefault())
  contents.on('render-process-gone', (_event, details) => {
    if (!exiting) fail(new Error('Renderer stopped (' + details.reason + ').'))
  })
  owner.on('close', (event) => {
    if (smoke || exiting) return
    if (files.busy || (dirty && !confirmDiscard(owner))) event.preventDefault()
  })
  owner.on('closed', () => {
    win = undefined
  })
  if (!smoke) owner.once('ready-to-show', () => owner.show())
  await owner.loadFile(entry)
  if (smoke) {
    contents.setZoomFactor(dimension(process.env.MW_TEST_SCALE, 0.5, 2, 1))
    const { runSmoke } = await import('./smoke.js')
    await runSmoke(owner, smoke, () => service.stop(true))
    await Promise.all([service.stop(), models.stop()])
    exiting = true
    app.exit(0)
  }
}

app.on('window-all-closed', () => app.quit())
app.on('will-quit', () => {
  exiting = true
  void service?.stop()
  void models?.stop()
})
app.whenReady().then(start).catch(fail)
