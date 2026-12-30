/** Phase 1 U1–U10, through the real v2 workspace and its DOM.
 * Geometry rendering and image encoding have their own checks. The simulated
 * desktop bridge lets us force completion order without delays or real files.
 */
import { act, cleanup, fireEvent, render, screen, waitFor } from '@testing-library/react'
import { afterEach, beforeEach, expect, test, vi } from 'vitest'
import App from './App'
import type { Bridge, Geometry, Mode, Molecule, Project, Query, Resolution } from './types'

const encode = vi.hoisted(() => vi.fn<(project: Project) => Promise<string>>())
vi.mock('./figure', () => ({ makeFigure: encode }))
vi.mock('./Viewer', () => ({
  elementColor: () => '#456',
  Viewer: ({ geometry }: { geometry: Geometry }) => (
    <output data-testid="model">{geometry.atoms.map((a) => a.element).join('')}</output>
  ),
}))

const water: Molecule = {
  name: 'Water',
  smiles: 'O',
  formula: 'H2O',
  charge: 0,
  mass: 18.015,
  counts: { H: 2, O: 1 },
  groups: [],
  carbonyl: [],
  svg: '<svg/>',
  highlightSvg: '',
  can3d: true,
  warnings: [],
}
const ethanol: Molecule = {
  ...water,
  name: 'Ethanol',
  smiles: 'CCO',
  formula: 'C2H6O',
  mass: 46.069,
  counts: { C: 2, H: 6, O: 1 },
  groups: ['alcohol'],
}
const selected = (mol: Molecule): Resolution => ({
  ...mol,
  selected: mol,
  kind: 'selected',
  candidates: [],
})
function model(elements: string): Geometry {
  return {
    atoms: Array.from(elements, (element, index) => ({ index, element, x: index, y: 0, z: 0 })),
    bonds: [],
    method: 'fixture',
    seed: 1,
    version: '1',
    forceField: 'fixture',
    warnings: [],
  }
}
function deferred<T>() {
  let resolve!: (result: T) => void
  const promise = new Promise<T>((done) => {
    resolve = done
  })
  return {
    promise,
    async finish(result: T) {
      await act(async () => {
        resolve(result)
        await promise
      })
    },
  }
}

function desktop() {
  let offline: (message: string) => void = () => {
    throw Error('No offline listener')
  }
  let file = ''
  const resolve = vi.fn(async (q: Query) => {
    if (q.input === 'water') return selected(water)
    if (q.input === 'ethanol' || (q.input === 'CCO' && q.input_kind === 'smiles'))
      return selected(ethanol)
    throw Error('Unrecognized name')
  })
  const generate = vi.fn(async (smiles: string) => model(smiles === 'O' ? 'OHH' : 'CCOHHHHHH'))
  const bridge = {
    call: vi.fn(async (command: string, payload?: unknown) => {
      switch (command) {
        case 'health':
          return { status: 'ok', rdkit_available: true }
        case 'library':
          return [water, ethanol]
        case 'resolve':
          return resolve(payload as Query)
        case 'geometry':
          return generate((payload as Molecule).smiles)
        case 'restore':
          return (payload as Molecule).smiles === 'CCO' ? ethanol : water
        default:
          throw Error('Unexpected command ' + command)
      }
    }),
    onEngineOffline: (fn: (message: string) => void) => {
      offline = fn
      return () => {}
    },
    onMenu: () => () => {},
    cancelGeometry: vi.fn(async () => {}),
    setDirty: vi.fn(),
    open: vi.fn(async () => ({ path: 'test.mwb', content: file })),
    commitOpen: vi.fn(async () => {}),
    resetPath: vi.fn(async () => {}),
    confirmDiscard: vi.fn(async () => true),
    save: vi.fn(async (content: string): Promise<string | null> => {
      file = content
      return 'test.mwb'
    }),
    exportPng: vi.fn(async () => 'report.png'),
  } satisfies Bridge
  return { bridge, resolve, generate, disconnect: () => offline('Helper closed') }
}

let env: ReturnType<typeof desktop>
beforeEach(() => {
  env = desktop()
  vi.stubGlobal('workbench', env.bridge)
  encode.mockReset().mockResolvedValue('encoded-figure')
})
afterEach(() => {
  cleanup()
  vi.unstubAllGlobals()
  localStorage.clear()
})

const button = (name: string) => screen.getByRole('button', { name })
const click = (name: string) => fireEvent.click(button(name))
const field = () => screen.getByLabelText('Molecular input')
const edit = (value: string) => fireEvent.change(field(), { target: { value } })
const mode = (value: Mode) =>
  fireEvent.change(screen.getByLabelText('Input type'), { target: { value } })
const ctrl = (key: string) => fireEvent.keyDown(window, { key, ctrlKey: true })

async function launch() {
  render(<App />)
  await screen.findByText('Engine ready')
}
async function openWater() {
  await launch()
  edit('water')
  click('Look up')
  await screen.findByRole('heading', { name: 'Water' })
}
async function saveSmiles() {
  await launch()
  mode('smiles')
  edit('CCO')
  click('Look up')
  await screen.findByRole('heading', { name: 'Ethanol' })
  ctrl('s')
  await screen.findByText('Saved test.mwb')
  expect(env.bridge.save).toHaveBeenCalledOnce()
  cleanup()
}

test('U1 a current selection reaches PNG export with the selected identity and mode', async () => {
  await launch()
  mode('name')
  edit('water')
  click('Look up')
  await screen.findByRole('heading', { name: 'Water' })
  click('Export PNG')
  await screen.findByText('Exported report.png')
  expect(encode).toHaveBeenCalledOnce()
  expect(encode.mock.calls[0][0].panes[0]).toMatchObject({
    mol: water,
    query: { input: 'water', input_kind: 'name' },
  })
  expect(env.bridge.exportPng).toHaveBeenCalledExactlyOnceWith('encoded-figure', 'Water')
})

test.each(['text', 'mode'])(
  'U2 editing %s blocks both button and keyboard export immediately',
  async (which) => {
    await openWater()
    expect(button('Export PNG')).toBeEnabled()
    if (which === 'text') edit('ethanol')
    else mode('formula')
    expect(button('Export PNG')).toBeDisabled()
    expect(button('Save')).toBeDisabled()
    click('Export PNG')
    ctrl('e')
    expect(encode).not.toHaveBeenCalled()
    expect(env.bridge.exportPng).not.toHaveBeenCalled()
  },
)

test('U3 a failed lookup keeps the draft and cannot export the previous molecule', async () => {
  await openWater()
  edit('unlisted')
  click('Look up')
  await screen.findByText('Unrecognized name')
  expect(field()).toHaveValue('unlisted')
  expect(screen.queryByRole('heading', { name: 'Water' })).toBeNull()
  expect(button('Export PNG')).toBeDisabled()
  ctrl('e')
  expect(encode).not.toHaveBeenCalled()
  expect(env.bridge.exportPng).not.toHaveBeenCalled()
})

// V2 renders a cached drawing on theme changes. Two searches now exercise
// the old race between a pending redraw and a new selection.
test('U4 an older 2D reply cannot replace a newer lookup', async () => {
  await launch()
  const early = deferred<Resolution>()
  env.resolve.mockReturnValueOnce(early.promise)
  edit('ethanol')
  click('Look up')
  expect(env.resolve).toHaveBeenCalledWith({ input: 'ethanol', input_kind: 'auto' })
  edit('water')
  click('Look up')
  await screen.findByRole('heading', { name: 'Water' })
  await early.finish(selected(ethanol))
  expect(field()).toHaveValue('water')
  expect(screen.getByRole('img', { name: /^Water/ })).toBeVisible()
  expect(screen.queryByRole('heading', { name: 'Ethanol' })).toBeNull()
})

test('U5 a canceled model arriving after the new one cannot overwrite the new coordinates', async () => {
  await openWater()
  const late = deferred<Geometry>()
  env.generate.mockReturnValueOnce(late.promise)
  click('3D')
  expect(env.generate).toHaveBeenCalledWith('O')
  edit('ethanol')
  expect(env.bridge.cancelGeometry).toHaveBeenCalledOnce()
  click('Look up')
  await screen.findByRole('heading', { name: 'Ethanol' })
  click('3D')
  await waitFor(() => expect(screen.getByTestId('model')).toHaveTextContent('CCOHHHHHH'))
  await late.finish(model('OHH'))
  expect(screen.getByTestId('model')).toHaveTextContent('CCOHHHHHH')
  expect(screen.getByRole('heading', { name: 'Ethanol' })).toBeVisible()
})

// The v1 Resume shortcut is gone. The durable v2 equivalent is a project
// saved through the UI and reopened after unmounting the workspace.
test('U6 reopening CCO resubmits SMILES as SMILES and restores its visible mode', async () => {
  await saveSmiles()
  env.resolve.mockClear()
  await launch()
  ctrl('o')
  await screen.findByText('Project reopened')
  expect(env.resolve).toHaveBeenCalledExactlyOnceWith({ input: 'CCO', input_kind: 'smiles' })
  expect(screen.getByLabelText('Input type')).toHaveValue('smiles')
  expect(field()).toHaveValue('CCO')
  expect(screen.getByRole('heading', { name: 'Ethanol' })).toBeVisible()
})

test('U7 two unedited launches leave the saved project alone', async () => {
  await saveSmiles()
  env.resolve.mockClear()
  await launch()
  cleanup()
  await launch()
  expect(field()).toHaveValue('')
  expect(env.resolve).not.toHaveBeenCalled()
  expect(env.bridge.save).toHaveBeenCalledOnce()
  expect(env.bridge.open).not.toHaveBeenCalled()
  click('Open')
  await screen.findByText('Project reopened')
  expect(field()).toHaveValue('CCO')
})

// While preparing a file, the app locks out edits. A genuine invalidation
// (the helper disconnecting) must still suppress the second, disk-writing step.
test('U8 a delayed figure cannot open a stale save dialog', async () => {
  await openWater()
  const image = deferred<string>()
  encode.mockReturnValueOnce(image.promise)
  click('Export PNG')
  expect(encode).toHaveBeenCalledOnce()
  expect(field().closest('[inert]')).not.toBeNull()
  edit('ethanol')
  expect(field()).toHaveValue('water')
  act(() => env.disconnect())
  await image.finish('stale-figure')
  expect(env.bridge.exportPng).not.toHaveBeenCalled()
  expect(button('Export PNG')).toBeDisabled()
})

test('U9 a fresh successful selection clears a failed request', async () => {
  await launch()
  edit('unlisted')
  click('Look up')
  await screen.findByText('Unrecognized name')
  edit('water')
  click('Look up')
  await screen.findByRole('heading', { name: 'Water' })
  expect(screen.queryByText('Unrecognized name')).toBeNull()
  expect(button('Export PNG')).toBeEnabled()
})

test('U10 absence of the bridge stays offline with no exportable selection', async () => {
  vi.stubGlobal('workbench', undefined)
  render(<App />)
  await screen.findByText('Engine offline')
  expect(screen.getByRole('alert')).toHaveTextContent('desktop connection')
  expect(button('Retry')).toBeEnabled()
  expect(button('Export PNG')).toBeDisabled()
  expect(button('Save')).toBeDisabled()
  expect(field()).toHaveValue('')
  expect(document.querySelector('[data-molecule]')).toBeNull()
  ctrl('e')
  expect(encode).not.toHaveBeenCalled()
})

test('canceling a replacement keeps both panes and the measurement on A', async () => {
  await openWater()
  click('Measure')
  await screen.findByRole('group', { name: 'Pick atoms' })
  click('O1')
  click('H2')
  click('Done')
  click('Compare')
  edit('ethanol')
  click('Look up')
  await screen.findByRole('heading', { name: 'Ethanol' })
  click('Replace B')
  edit('unlisted')
  click('Look up')
  await screen.findByText('Unrecognized name')
  expect(button('Export PNG')).toBeDisabled()
  fireEvent.keyDown(window, { key: 'Escape' })
  expect(screen.getByRole('heading', { name: 'Water' })).toBeVisible()
  expect(screen.getByRole('heading', { name: 'Ethanol' })).toBeVisible()
  expect(screen.getByText('1.000 Å')).toBeVisible()

  click('Replace B')
  mode('smiles')
  edit('CCO')
  click('Look up')
  await screen.findByRole('heading', { name: 'Ethanol' })
  click('Export PNG')
  await screen.findByText('Exported report.png')
  const { panes } = encode.mock.calls[0][0]
  expect(panes).toHaveLength(2)
  expect(panes[0]).toMatchObject({ mol: water, picks: [0, 1] })
  expect(panes[1]).toMatchObject({ mol: ethanol, query: { input: 'CCO', input_kind: 'smiles' } })
})

test('failed geometry on B keeps the 2D comparison and attaches the warning only to B', async () => {
  await openWater()
  click('Compare')
  edit('ethanol')
  click('Look up')
  await screen.findByRole('heading', { name: 'Ethanol' })
  env.generate.mockResolvedValueOnce(model('OHH')).mockRejectedValueOnce(Error('Model unavailable'))
  click('3D')
  await waitFor(() => expect(screen.getByRole('alert')).toHaveTextContent('Model unavailable'))
  expect(screen.getByRole('img', { name: /^Water/ })).toBeVisible()
  expect(screen.getByRole('img', { name: /^Ethanol/ })).toBeVisible()
  expect(button('2D')).toHaveAttribute('aria-pressed', 'true')
  click('Export PNG')
  await screen.findByText('Exported report.png')
  const { panes } = encode.mock.calls[0][0]
  expect(panes[0].warning).toBeUndefined()
  expect(panes[1].warning).toContain('Model unavailable')
})

test.each(['cancel', 'write error'])(
  'save %s keeps the selection dirty and retryable',
  async (outcome) => {
    await openWater()
    if (outcome === 'cancel') env.bridge.save.mockResolvedValueOnce(null)
    else env.bridge.save.mockRejectedValueOnce(Error('Could not write project'))
    click('Save')
    await waitFor(() => expect(button('Save')).toBeEnabled())
    expect(env.bridge.setDirty).toHaveBeenLastCalledWith(true)
    expect(screen.getByRole('heading', { name: 'Water' })).toBeVisible()
    if (outcome === 'write error')
      expect(screen.getByRole('alert')).toHaveTextContent('Could not write project')
    ctrl('s')
    await screen.findByText('Saved test.mwb')
    expect(env.bridge.setDirty).toHaveBeenLastCalledWith(false)
    expect(env.bridge.save).toHaveBeenCalledTimes(2)
  },
)

test('declining discard blocks New and Open before either can replace the current project', async () => {
  await openWater()
  env.bridge.confirmDiscard.mockResolvedValue(false)
  await act(async () => {
    ctrl('n')
  })
  await act(async () => {
    ctrl('o')
  })
  expect(env.bridge.confirmDiscard).toHaveBeenCalledTimes(2)
  expect(env.bridge.resetPath).not.toHaveBeenCalled()
  expect(env.bridge.open).not.toHaveBeenCalled()
  expect(screen.getByRole('heading', { name: 'Water' })).toBeVisible()
})

test('a newer file format cannot replace the current document or take its save path', async () => {
  await openWater()
  env.bridge.open.mockResolvedValueOnce({
    path: 'newer.mwb',
    content: JSON.stringify({ format: 'Molecule Workbench', version: 77 }),
  })
  click('Open')
  expect(await screen.findByRole('alert')).toHaveTextContent(/unsupported/)
  expect(env.bridge.commitOpen).not.toHaveBeenCalled()
  expect(env.bridge.setDirty).toHaveBeenLastCalledWith(true)
  expect(screen.getByRole('heading', { name: 'Water' })).toBeVisible()
  expect(button('Export PNG')).toBeEnabled()
})
