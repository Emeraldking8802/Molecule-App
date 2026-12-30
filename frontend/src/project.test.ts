import { expect, it, vi } from 'vitest'
import { blank, canExport, chemical, pane, reading, reopen, serialize } from './project'
import type { Molecule, Project } from './types'

const molecule: Molecule = {
  name: 'Water',
  formula: 'H2O',
  smiles: 'O',
  groups: [],
  charge: 0,
  counts: { H: 2, O: 1 },
  mass: 18.015,
  can3d: true,
  carbonyl: [],
  warnings: [],
  svg: '<svg/>',
  highlightSvg: '<svg/>',
}
function project(): Project {
  const p = pane(molecule, { input: 'water', input_kind: 'name' })
  p.geometry = {
    version: '2026.03.4',
    method: 'ETKDGv3',
    forceField: 'MMFF94',
    seed: 42,
    warnings: ['Generated coordinates describe one possible model.'],
    atoms: ['O', 'H', 'H'].map((element, index) => ({
      index,
      element,
      x: index === 1 ? 1 : 0,
      y: index === 2 ? 1 : 0,
      z: 0,
    })),
    bonds: [
      { order: 1, begin: 0, end: 1 },
      { order: 1, begin: 0, end: 2 },
    ],
  }
  p.picks = [1, 0, 2]
  p.tool = 'angle'
  p.camera = [0, 0, 1, 0, 1.15]
  return { ...blank(), panes: [p], dim: 3 }
}

const bridge = async (cmd: string) => {
  if (cmd === 'resolve') return { selected: molecule }
  if (cmd === 'restore') return molecule
  throw Error('Unexpected command ' + cmd)
}

it('restores exact IDs, camera and measurements without regenerating geometry or reading file markup', async () => {
  const source = project()
  const request = vi.fn(bridge)
  const data = JSON.parse(serialize(source))
  expect(JSON.stringify(data)).not.toContain('<svg')
  data.panes[0].svg = 'not a trusted depiction'
  const loaded = await reopen(JSON.stringify(data), request)
  expect(request.mock.calls.map((c) => c[0])).toEqual(['resolve', 'restore'])
  expect(loaded).toEqual(source)
  expect(reading(loaded.panes[0])).toEqual('90.0°')
  loaded.panes[0].tool = 'distance'
  loaded.panes[0].picks.pop()
  expect(reading((await reopen(serialize(loaded), bridge)).panes[0])).toEqual('1.000 Å')
})

it.each([
  ['camera', [1, 1, 1, 1, 1]],
  ['camera', [0, 0, 0, 1, 30]],
  ['picks', [1, 1, 0]],
  ['picks', [1, 2, 6]],
  ['units', 'nm'],
  ['tool', 'torsion'],
  ['name', 'Methane'],
  ['query', { input: 'water', input_kind: 'url' }],
  ['formula', 'HO'],
  ['charge', 1],
  ['geometry', null],
] as [string, unknown][])('rejects incompatible %s', async (key, value) => {
  const data = JSON.parse(serialize(project()))
  data.panes[0][key] = value
  await expect(reopen(JSON.stringify(data), bridge)).rejects.toThrow()
})

it('rejects duplicate pane IDs before installing either pane', async () => {
  const data = JSON.parse(serialize(project()))
  data.panes.push(data.panes[0])
  await expect(reopen(JSON.stringify(data), bridge)).rejects.toThrow()
})

it('requires both valid panes and a committed draft before allowing an export', () => {
  const p = project()
  expect(canExport(blank(), false)).toBe(false)
  expect(canExport(p, true)).toBe(false)
  expect(canExport(p, false)).toBe(true)
  p.panes.push(pane(molecule, { input: 'water', input_kind: 'name' }))
  expect(canExport(p, false)).toBe(false)
  p.dim = 2
  expect(canExport(p, false)).toBe(true)
  p.panes[1].mol = { ...molecule, smiles: '' }
  expect(canExport(p, false)).toBe(false)
})
it('formats counts separately from charge', () => {
  expect(chemical('CO3', -2)).toBe('CO₃²⁻')
  expect(chemical('NH4', 1)).toBe('NH₄⁺')
})
