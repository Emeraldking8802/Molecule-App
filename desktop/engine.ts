import { spawn, type ChildProcessWithoutNullStreams } from 'node:child_process'
import { randomUUID } from 'node:crypto'
import { record, type Command } from './contracts'

export interface Launch {
  executable: string
  args: string[]
  cwd: string
  packaged: boolean
}

interface Pending {
  resolve(value: unknown): void
  reject(error: Error): void
  timer: NodeJS.Timeout
}

interface Connection {
  child: ChildProcessWithoutNullStreams
  pending: Map<string, Pending>
  stopped: Promise<void>
}

const MAX_REQUEST = 8 * 1024 * 1024
const MAX_REPLY = 24 * 1024 * 1024
const unexpectedExit = 'The chemistry engine stopped. Retry to start a fresh engine.'

/**
 * One request table per child process. Old exit/error handlers cannot reject
 * the replacement child's work, even if the replacement starts immediately.
 */
export class EngineClient {
  private current?: Connection

  constructor(
    private readonly launch: Launch,
    private readonly offline: (message: string) => void,
  ) {}

  private start(): Connection {
    const env: NodeJS.ProcessEnv = {
      ...process.env,
      PYTHONUTF8: '1',
      PYTHONIOENCODING: 'utf-8',
      PYTHONDONTWRITEBYTECODE: '1',
    }
    for (const name of ['PYTHONHOME', 'PYTHONPATH', 'PYTHONSTARTUP', 'PYTHONINSPECT']) delete env[name]
    const child = spawn(this.launch.executable, this.launch.args, {
      cwd: this.launch.cwd,
      windowsHide: true,
      shell: false,
      stdio: 'pipe',
      env,
    })
    const connection: Connection = {
      child,
      pending: new Map(),
      stopped: new Promise((resolve) => child.once('close', () => resolve())),
    }
    this.current = connection
    child.once('error', () =>
      this.breakConnection(
        connection,
        this.launch.packaged
          ? 'The bundled chemistry engine could not start. Check the extracted application files and retry.'
          : 'The Python chemistry engine could not start. Check the development environment and retry.',
      ),
    )
    child.once('close', () => this.breakConnection(connection, unexpectedExit))
    child.stdin.on('error', () => this.breakConnection(connection, unexpectedExit))
    child.stdout.on('error', () => this.breakConnection(connection, unexpectedExit))
    child.stderr.on('error', () => this.breakConnection(connection, unexpectedExit))
    // Diagnostics must never be interpreted as protocol messages or retain project data.
    child.stderr.resume()

    const decoder = new TextDecoder('utf-8', { fatal: true })
    let buffer = ''
    child.stdout.on('data', (chunk: Buffer) => {
      if (connection !== this.current) return
      try {
        buffer += decoder.decode(chunk, { stream: true })
        let end: number
        while ((end = buffer.indexOf('\n')) !== -1) {
          if (end > MAX_REPLY) throw new Error()
          const line = buffer.slice(0, end).trim()
          buffer = buffer.slice(end + 1)
          if (line) this.receive(connection, JSON.parse(line))
        }
        if (buffer.length > MAX_REPLY) throw new Error()
      } catch {
        this.breakConnection(
          connection,
          'The chemistry engine sent an invalid reply. Retry to restart it.',
        )
      }
    })
    return connection
  }

  private receive(connection: Connection, message: unknown) {
    if (
      !record(message) ||
      message.v !== 1 ||
      typeof message.id !== 'string' ||
      typeof message.ok !== 'boolean' ||
      (message.ok ? !('data' in message) : !record(message.error))
    ) {
      throw new Error('Malformed reply')
    }
    const pending = connection.pending.get(message.id)
    if (!pending) return // Duplicate or already settled response.
    connection.pending.delete(message.id)
    clearTimeout(pending.timer)
    if (message.ok) {
      pending.resolve(message.data)
    } else {
      const reason =
        record(message.error) && typeof message.error.message === 'string'
          ? message.error.message
          : 'The chemistry engine could not process this input.'
      pending.reject(new Error(reason.slice(0, 2000)))
    }
  }

  private breakConnection(connection: Connection, message: string, notify = true): void {
    if (connection !== this.current) return
    this.current = undefined
    for (const pending of connection.pending.values()) {
      clearTimeout(pending.timer)
      pending.reject(new Error(message))
    }
    connection.pending.clear()
    const { child } = connection
    if (!child.killed && child.exitCode === null && child.signalCode === null) child.kill()
    if (notify) this.offline(message)
  }

  async request(
    command: Command,
    payload: Record<string, unknown>,
    timeoutMs = 45000,
  ): Promise<unknown> {
    const id = randomUUID()
    const line = JSON.stringify({ v: 1, id, command, payload }) + '\n'
    if (Buffer.byteLength(line) > MAX_REQUEST)
      throw new Error('This request exceeds the local size limit.')
    const connection = this.current ?? this.start()
    if (connection.pending.size >= 24)
      throw new Error('Too many requests. Please wait for the current one.')
    return new Promise((resolve, reject) => {
      const timer = setTimeout(
        () =>
          this.breakConnection(
            connection,
            'The chemistry engine took too long. Retry or choose a smaller structure.',
          ),
        timeoutMs,
      )
      connection.pending.set(id, { resolve, reject, timer })
      connection.child.stdin.write(line, 'utf8', (error) => {
        if (error) this.breakConnection(connection, unexpectedExit)
      })
    })
  }

  async stop(report = false): Promise<void> {
    const connection = this.current
    if (!connection) return
    this.breakConnection(connection, report ? unexpectedExit : 'Request canceled.', report)
    await connection.stopped
  }
}
