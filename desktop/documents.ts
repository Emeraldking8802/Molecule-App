import { randomUUID } from 'node:crypto'
import { open, lstat, rename, unlink } from 'node:fs/promises'
import { dirname, extname, join } from 'node:path'
import { record } from './contracts'

const MAX_PROJECT_BYTES = 8 * 1024 * 1024
const MAX_PNG_BYTES = 32 * 1024 * 1024
const SIGNATURE = Buffer.from([137, 80, 78, 71, 13, 10, 26, 10])
type Kind = 'mwb' | 'png'
type Target = { path: string; stamp: string }

export interface FileChooser {
  open(): Promise<string | null>
  save(name: string, kind: Kind): Promise<string | null>
}

function validateExtension(path: string, kind: Kind) {
  if (extname(path).toLowerCase() !== '.' + kind) {
    throw new Error('Choose a file with the .' + kind + ' extension.')
  }
}

export function suggestedFile(name: unknown, kind: Kind): string {
  if (typeof name !== 'string') throw new TypeError('Provide a project name.')
  let base = name
    .slice(0, 96)
    .replace(/\.(mwb|png)$/i, '')
    .replace(/[\x00-\x1F\\/:*?"<>|]+/g, '-')
    .trim()
    .replace(/^[ .-]+|[ .-]+$/g, '')
  if (!base || /^(con|prn|aux|nul|com\d|lpt\d)(\..*)?$/i.test(base)) base = 'Molecule'
  return base + '.' + kind
}

function validateJSON(text: unknown): asserts text is string {
  if (typeof text !== 'string' || Buffer.byteLength(text) > MAX_PROJECT_BYTES) {
    throw new Error('Choose a Molecule Workbench project up to 8 MiB.')
  }
  try {
    if (!record(JSON.parse(text))) throw new Error()
  } catch {
    throw new Error(
      'This project is incomplete or contains invalid JSON. Your current work is unchanged.',
    )
  }
}

function png(data: unknown) {
  if (
    typeof data !== 'string' ||
    data.length > Math.ceil(MAX_PNG_BYTES / 3) * 4 ||
    data.length % 4 !== 0 ||
    !/^[a-zA-Z0-9+/]+={0,2}$/.test(data)
  ) {
    throw new Error('Expected a PNG image up to 32 MiB.')
  }
  const bytes = Buffer.from(data, 'base64')
  if (
    bytes.length < 45 ||
    bytes.length > MAX_PNG_BYTES ||
    !bytes.subarray(0, 8).equals(SIGNATURE) ||
    bytes.toString('ascii', 12, 16) !== 'IHDR' ||
    bytes.subarray(-8, -4).toString('ascii') !== 'IEND'
  ) {
    throw new Error('The PNG export is incomplete. Try exporting again.')
  }
  return bytes
}

async function inspect(path: string): Promise<Target | null> {
  try {
    const details = await lstat(path, { bigint: true })
    if (!details.isFile()) throw new Error('Select a regular local file.')
    return { path, stamp: [details.ino, details.size, details.mtimeNs].join('-') }
  } catch (error) {
    if ((error as NodeJS.ErrnoException).code === 'ENOENT') return null
    throw error
  }
}

/** Flush the sibling first. A failed write or replacement never truncates the last good save. */
export async function writeAtomic(path: string, data: string | Buffer, replace = rename) {
  const scratch = join(dirname(path), '.mwb-' + randomUUID() + '.tmp')
  const handle = await open(scratch, 'wx', 0o600)
  try {
    try {
      await handle.writeFile(data)
      await handle.sync()
    } finally {
      await handle.close()
    }
    await replace(scratch, path)
  } catch (error) {
    await unlink(scratch).catch(() => undefined)
    throw error
  }
}

function explainIO(error: unknown): never {
  switch ((error as NodeJS.ErrnoException).code) {
    case 'ENOENT':
      throw new Error('The file or folder is missing. Choose another location.')
    case 'EROFS':
    case 'EBUSY':
    case 'EPERM':
    case 'EACCES':
      throw new Error('This file is locked or read-only. Close other copies or choose another location.')
    case 'ENOSPC':
      throw new Error('There is not enough free space for this file.')
    default:
      throw error
  }
}

export class WorkspaceFiles {
  private current: Target | null = null
  private pending: Target | null = null
  private working = false

  constructor(private readonly dialogs: FileChooser) {}

  get busy() {
    return this.working
  }

  private async exclusive<T>(fn: () => Promise<T>) {
    if (this.working) throw new Error('Please finish the current file operation.')
    this.working = true
    try {
      return await fn()
    } catch (error) {
      explainIO(error)
    } finally {
      this.working = false
    }
  }

  open() {
    return this.exclusive(async () => {
      this.pending = null
      const path = await this.dialogs.open()
      if (path === null) return null
      validateExtension(path, 'mwb')
      const target = await inspect(path)
      if (!target) throw new Error('The project no longer exists.')
      const handle = await open(path, 'r')
      try {
        const info = await handle.stat()
        if (info.size > MAX_PROJECT_BYTES) throw new Error('Choose a project up to 8 MiB.')
        let content: string
        const data = await handle.readFile()
        try {
          content = new TextDecoder('utf-8', { fatal: true }).decode(data)
        } catch {
          throw new Error('The project is not valid UTF-8 text.')
        }
        validateJSON(content)
        // The UI still needs to validate schema, identities and all stored coordinates.
        this.pending = target
        return { path, content }
      } finally {
        await handle.close()
      }
    })
  }

  commitOpen() {
    if (this.working || !this.pending) throw new Error('There is no validated project to open.')
    this.current = this.pending
    this.pending = null
  }

  resetPath() {
    if (this.working) throw new Error('Please finish the current file operation.')
    this.pending = null
    this.current = null
  }

  save(content: unknown, name: unknown, saveAs: unknown) {
    return this.exclusive(async () => {
      this.pending = null
      validateJSON(content)
      if (typeof saveAs !== 'boolean') throw new TypeError('Invalid save option.')
      const previous = saveAs ? null : this.current
      const path = previous?.path ?? (await this.dialogs.save(suggestedFile(name, 'mwb'), 'mwb'))
      if (path === null) return null
      validateExtension(path, 'mwb')
      const existing = await inspect(path)
      if (previous && previous.stamp !== existing?.stamp) {
        throw new Error('The saved file changed on disk. Use Save As to keep both versions.')
      }
      await writeAtomic(path, content)
      this.current = await inspect(path)
      return path
    })
  }

  exportPng(data: unknown, name: unknown) {
    return this.exclusive(async () => {
      const image = png(data)
      const path = await this.dialogs.save(suggestedFile(name, 'png'), 'png')
      if (path === null) return null
      validateExtension(path, 'png')
      await inspect(path)
      await writeAtomic(path, image)
      return path
    })
  }
}
