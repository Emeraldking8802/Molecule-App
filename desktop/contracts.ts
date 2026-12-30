/** Only these operations can cross the sandbox. The renderer never supplies a path. */
export type Command = 'health' | 'library' | 'resolve' | 'geometry' | 'restore'
export type MenuCommand = 'open' | 'save' | 'saveAs' | 'new' | 'export' | 'find'
export type Reply<T> = { ok: true; value: T } | { ok: false; message: string }

export interface WorkbenchBridge {
  call(command: Command, payload?: unknown): Promise<unknown>
  open(): Promise<{ path: string; content: string } | null>
  commitOpen(): Promise<void>
  resetPath(): Promise<void>
  save(content: string, suggestedName: string, saveAs: boolean): Promise<string | null>
  exportPng(base64: string, suggestedName: string): Promise<string | null>
  confirmDiscard(): Promise<boolean>
  setDirty(dirty: boolean): void
  onMenu(callback: (command: MenuCommand) => void): () => void
  onEngineOffline(callback: (message: string) => void): () => void
  cancelGeometry(): Promise<void>
}

export function record(value: unknown): value is Record<string, unknown> {
  return typeof value === 'object' && value !== null && !Array.isArray(value)
}

function plainText(value: unknown, field: string, limit: number): string {
  if (typeof value !== 'string' || value.length > limit || /[\x00-\x1f]/.test(value)) {
    throw new TypeError('Invalid ' + field + '. Use a single line up to ' + limit + ' characters.')
  }
  return value
}

export function validateRequest(
  command: unknown,
  raw: unknown = {},
): {
  command: Command
  payload: Record<string, unknown>
} {
  if (!record(raw)) throw new TypeError('Expected a chemistry request.')
  switch (command) {
    case 'health':
    case 'library':
      return { command, payload: {} }
    case 'resolve': {
      const input = plainText(raw.input, 'molecular input', 2048)
      const mode = raw.input_kind ?? 'auto'
      if (typeof mode !== 'string' || !['auto', 'formula', 'name', 'smiles'].includes(mode)) {
        throw new TypeError('Choose Auto, Formula, Name or SMILES.')
      }
      return { command, payload: { input, input_kind: mode } }
    }
    case 'geometry': {
      const smiles = plainText(raw.smiles, 'structure', 4096)
      const seed = raw.seed ?? 12648430
      if (typeof seed !== 'number' || !Number.isInteger(seed) || seed < 0 || seed > 2147483647) {
        throw new TypeError('Invalid model seed.')
      }
      return { command, payload: { smiles, seed } }
    }
    case 'restore': {
      const smiles = plainText(raw.smiles, 'saved structure', 4096)
      const name = plainText(raw.name, 'saved name', 4096)
      // The chemistry engine validates identities, atom IDs, bonds and coordinates.
      const geometry = raw.geometry ?? null
      if (
        geometry !== null &&
        (!record(geometry) || !Array.isArray(geometry.atoms) || !Array.isArray(geometry.bonds))
      ) {
        throw new TypeError('Invalid saved geometry.')
      }
      return { command, payload: { smiles, name, geometry } }
    }
    default:
      throw new TypeError('Unsupported chemistry operation.')
  }
}
