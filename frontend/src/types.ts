export type Mode = 'auto' | 'name' | 'formula' | 'smiles'
export type Camera = number[]
export type Tool = 'distance' | 'angle'
export type Command = 'open' | 'save' | 'saveAs' | 'new' | 'export' | 'find'
export type Atom = { index: number; element: string; x: number; y: number; z: number }
export type Geometry = {
  atoms: Atom[]
  bonds: { begin: number; end: number; order: number }[]
  method: string
  forceField: string
  seed: number
  version: string
  warnings: string[]
}
export type Composition = {
  formula: string
  charge: number
  mass: number
  counts: Record<string, number>
}
export type Molecule = Composition & {
  name: string
  smiles: string
  groups: string[]
  carbonyl: number[]
  svg: string
  highlightSvg: string
  can3d: boolean
  reason?: string
  warnings: string[]
}
export type Entry = { name: string; formula: string; charge: number; smiles: string }
export type Resolution = Composition & {
  kind: 'ambiguous' | 'composition' | 'selected'
  candidates: Molecule[]
  selected?: Molecule
}
export type Query = { input: string; input_kind: Mode }
export type Pane = {
  id: string
  query: Query
  mol: Molecule
  geometry: Geometry | null
  camera: Camera | null
  tool: Tool
  picks: number[]
  warning?: string
}
export type Project = {
  panes: Pane[]
  active: number
  dim: 2 | 3
  highlight: boolean
  style: 'ball' | 'space'
}
export interface Bridge {
  onEngineOffline(fn: (message: string) => void): () => void
  cancelGeometry(): Promise<void>
  call(command: string, payload?: unknown): Promise<unknown>
  open(): Promise<null | { path: string; content: string }>
  save(content: string, suggestedName: string, saveAs: boolean): Promise<null | string>
  commitOpen(): Promise<void>
  resetPath(): Promise<void>
  exportPng(base64: string, suggestedName: string): Promise<null | string>
  confirmDiscard(): Promise<boolean>
  setDirty(dirty: boolean): void
  onMenu(fn: (cmd: Command) => void): () => void
}
declare global {
  interface Window {
    workbench: Bridge
  }
}
