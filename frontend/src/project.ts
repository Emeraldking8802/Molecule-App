import type { Bridge, Camera, Geometry, Molecule, Pane, Project, Query, Resolution } from './types'
import { measure } from './measurement'

export const blank = (): Project => ({ panes: [], active: 0, dim: 2, style: 'ball', highlight: false })
export function pane(mol: Molecule, query: Query): Pane {
  return {
    mol,
    query,
    id: crypto.randomUUID(),
    geometry: null,
    camera: null,
    tool: 'distance',
    picks: [],
  }
}

export function canExport(project: Project, pending: boolean) {
  return (
    !pending &&
    project.panes.length > 0 &&
    project.panes.every(
      (p) => Boolean(p.id && p.mol.smiles && p.mol.svg) && (project.dim === 2 || Boolean(p.geometry)),
    )
  )
}

export function chemical(formula: string, charge = 0) {
  return (
    formula.replace(/\d/g, (d) => '₀₁₂₃₄₅₆₇₈₉'[+d]) +
    (Math.abs(charge) > 1 ? String(Math.abs(charge)).replace(/\d/g, (d) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[+d]) : '') +
    (charge > 0 ? '⁺' : charge < 0 ? '⁻' : '')
  )
}

export function reading(p: Pane) {
  if (!p.geometry) return ''
  const value = measure(p.geometry, p.tool, p.picks)
  return value == null ? '' : p.tool === 'distance' ? value.toFixed(3) + ' Å' : value.toFixed(1) + '°'
}

export const describe = (mol: Molecule) => mol.groups.map((s) => s.replaceAll('_', ' ')).join(' · ')
export const nice = (name: string) => name.charAt(0).toUpperCase() + name.slice(1)
export const atomNames = (p: Pane) =>
  p.picks.map((i) => p.geometry!.atoms[i].element + (i + 1)).join(' → ')
export const atomSymbols = (p: Pane) =>
  (p.tool === 'angle' ? '∠' : '') + p.picks.map((i) => p.geometry!.atoms[i].element).join('–')
export const diagramURL = (mol: Molecule, highlight: boolean) =>
  'data:image/svg+xml;charset=utf-8,' + encodeURIComponent((highlight && mol.highlightSvg) || mol.svg)

// Keep projections and HTML out of project files. Rebuild depictions from validated graphs.
export function serialize(p: Project) {
  if (!canExport(p, false)) throw Error('Choose a structure before saving.')
  return JSON.stringify(
    {
      format: 'Molecule Workbench',
      version: 1,
      active: p.active,
      dim: p.dim,
      style: p.style,
      highlight: p.highlight,
      panes: p.panes.map(({ id, query, mol, camera, geometry, tool, picks, warning }) => ({
        id,
        query,
        name: mol.name,
        smiles: mol.smiles,
        formula: mol.formula,
        charge: mol.charge,
        warnings: mol.warnings,
        camera,
        geometry,
        tool,
        picks,
        units: 'angstrom',
        warning,
      })),
    },
    null,
    2,
  )
}

function valid(
  test: unknown,
  message = 'The file contains invalid or incomplete project data.',
): asserts test {
  if (!test) throw Error(message)
}
function record(value: unknown): asserts value is Record<string, unknown> {
  valid(value != null && typeof value === 'object' && !Array.isArray(value))
}
function label(value: unknown, limit = 2048): asserts value is string {
  valid(typeof value === 'string' && value.length > 0 && value.length <= limit)
}
function cameraOK(c: unknown): c is Camera | null {
  return (
    c === null ||
    (Array.isArray(c) &&
      c.length === 5 &&
      c.every(Number.isFinite) &&
      Math.abs(Math.hypot(...c.slice(0, 4)) - 1) < 1e-5 &&
      c[4] >= 0.35 &&
      c[4] <= 4)
  )
}

async function restorePane(raw: unknown, call: Bridge['call']): Promise<Pane> {
  record(raw)
  const { id, query, name, smiles, geometry, picks, tool, camera, warning, warnings } = raw
  label(id, 128)
  label(name)
  label(smiles, 8192)
  record(query)
  label(query.input)
  valid(
    raw.units === 'angstrom' &&
      ['name', 'auto', 'formula', 'smiles'].includes(String(query.input_kind)) &&
      typeof query.input_kind === 'string',
  )
  valid(Array.isArray(warnings) && warnings.length <= 50)
  warnings.forEach((w) => label(w))
  valid(tool === 'distance' || tool === 'angle')
  valid(cameraOK(camera))
  if (warning !== undefined) label(warning)
  if (geometry !== null) {
    record(geometry)
    valid(Array.isArray(geometry.atoms) && geometry.atoms.length > 0 && geometry.atoms.length <= 2000)
    valid(Array.isArray(geometry.bonds) && geometry.bonds.length <= 5000)
    valid(Array.isArray(geometry.warnings) && geometry.warnings.length <= 50)
    geometry.warnings.forEach((w) => label(w))
    for (const k of ['method', 'forceField', 'version']) label(geometry[k], 100)
    valid(Number.isSafeInteger(geometry.seed))
  }
  const g = geometry as Geometry | null
  valid(
    Array.isArray(picks) &&
      picks.length <= (tool === 'distance' ? 2 : 3) &&
      new Set(picks).size === picks.length,
  )
  valid(picks.every((i) => Number.isInteger(i) && i >= 0 && g?.atoms[i]?.index === i))
  valid(g || camera === null)
  const origin: Query = { input: query.input, input_kind: query.input_kind as Query['input_kind'] }
  const options = (await call('resolve', origin)) as Resolution
  const source = options.selected ? [options.selected] : options.candidates
  valid(
    source.some((m) => m.smiles === smiles && m.name === name),
    'The saved structure does not match its original input.',
  )
  const mol = (await call('restore', { name, smiles, geometry })) as Molecule
  valid(
    mol.smiles === smiles && mol.formula === raw.formula && mol.charge === raw.charge,
    'The structure and its saved chemical identity disagree.',
  )
  return {
    id,
    query: origin,
    mol: { ...mol, warnings: [...new Set([...mol.warnings, ...(warnings as string[])])] },
    tool,
    picks,
    camera,
    geometry: g,
    warning,
  }
}

export async function reopen(content: string, call: Bridge['call']): Promise<Project> {
  let raw: unknown
  try {
    raw = JSON.parse(content)
  } catch {
    throw Error('This file is not a readable .mwb project.')
  }
  record(raw)
  valid(raw.format === 'Molecule Workbench', 'Choose a Molecule Workbench project (.mwb).')
  valid(raw.version === 1, 'This version of the project format is unsupported.')
  const { panes, active, dim, style, highlight } = raw
  valid(Array.isArray(panes) && panes.length > 0 && panes.length <= 2)
  valid(typeof active === 'number' && Number.isInteger(active) && active >= 0 && active < panes.length)
  valid(
    (dim === 2 || dim === 3) &&
      (style === 'ball' || style === 'space') &&
      typeof highlight === 'boolean',
  )
  const ready = await Promise.all(panes.map((item) => restorePane(item, call)))
  valid(new Set(ready.map((p) => p.id)).size === ready.length)
  valid(dim === 2 || ready.every((p) => p.geometry))
  return { active, dim, style, highlight, panes: ready }
}
