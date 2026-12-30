import { useEffect, useRef, useState } from 'react'
import type { Command, Entry, Geometry, Molecule, Pane, Project, Query, Resolution } from './types'
import { blank, canExport, pane, reopen, serialize } from './project'
import { makeFigure } from './figure'

type Draft = { query: Query; second: boolean; result?: Resolution; error?: string }
type Operation = 'search' | 'model' | 'file' | null
const emptyQuery = (): Query => ({ input: '', input_kind: 'auto' })
const errorText = (e: unknown) => (e instanceof Error ? e.message : 'The request failed. Try again.')
const filename = (path: string) => path.split(/[\\/]/).at(-1) || 'Untitled'
const seed = 12648430

export function useWorkspace() {
  const api = window.workbench
  const [project, setProject] = useState<Project>(blank)
  const [draft, setDraft] = useState<Draft | null>(null)
  const [engine, setEngine] = useState<'connecting' | 'ready' | 'offline'>('connecting')
  const [engineIssue, setEngineIssue] = useState('')
  const [library, setLibrary] = useState<Entry[]>([])
  const [operation, setOperation] = useState<Operation>(null)
  const [notice, setNotice] = useState('')
  const [issue, setIssue] = useState('')
  const [measuring, setMeasuring] = useState(false)
  const [dirty, setDirty] = useState(false)
  const [file, setFile] = useState('Untitled')
  const request = useRef(0),
    connection = useRef(0),
    busyFile = useRef(false)
  const input = useRef<HTMLInputElement>(null)
  const ready = engine === 'ready'
  const selected = project.panes[project.active]
  const query = draft?.query ?? selected?.query ?? emptyQuery()
  const blocked = !!draft || operation !== null
  const exportable = canExport(project, blocked || !ready)
  const savable = canExport(project, blocked)
  const activeId = selected?.id

  function offline(message: string) {
    connection.current++
    request.current++
    setEngine('offline')
    setEngineIssue(message || 'The local chemistry process stopped.')
    setOperation(null)
  }
  async function connect() {
    const version = ++connection.current
    setEngine('connecting')
    setEngineIssue('')
    if (!api) {
      offline('The desktop connection is unavailable. Open the Windows app.')
      return
    }
    try {
      const h = (await api.call('health')) as { status: string; rdkit_available: boolean }
      if (h.status !== 'ok' || !h.rdkit_available) throw Error('RDKit did not start.')
      const rows = (await api.call('library')) as Entry[]
      if (version !== connection.current) return
      setLibrary(rows.slice().sort((a, b) => a.name.localeCompare(b.name)))
      setEngine('ready')
    } catch (e) {
      if (version === connection.current) offline(errorText(e))
    }
  }
  useEffect(() => {
    const off = api?.onEngineOffline(offline)
    void connect()
    return () => {
      connection.current++
      request.current++
      off?.()
    }
  }, [api])
  useEffect(() => {
    api?.setDirty(dirty)
    document.title = (dirty ? '• ' : '') + file + ' — Molecule Workbench'
  }, [file, dirty, api])
  useEffect(() => {
    if (!notice) return
    const id = setTimeout(() => setNotice(''), 4100)
    return () => clearTimeout(id)
  }, [notice])
  function resetMessages() {
    setIssue('')
    setNotice('')
  }
  function invalidate() {
    request.current++
    if (operation === 'model') void api.cancelGeometry().catch(() => {})
    setOperation(null)
  }
  function cancel() {
    if (busyFile.current) return
    invalidate()
    resetMessages()
    if (operation === 'model') return
    setDraft(null)
    setMeasuring(false)
  }
  function update(change: Partial<Project>) {
    if (busyFile.current) return
    setProject((old) => ({ ...old, ...change }))
    setDirty(true)
  }
  function updatePane(id: string, change: Partial<Pane>) {
    if (busyFile.current) return
    setProject((old) => ({
      ...old,
      panes: old.panes.map((p) => (p.id === id ? { ...p, ...change } : p)),
    }))
    setDirty(true)
  }
  function edit(next: Query, second = draft?.second ?? false) {
    if (busyFile.current) return
    invalidate()
    resetMessages()
    setMeasuring(false)
    setDraft({ query: next, second })
  }
  function compare() {
    edit(emptyQuery(), true)
    input.current?.focus()
  }
  function accept(q: Query, mols: Molecule[], second: boolean) {
    invalidate()
    const panes = mols.map((m) => pane(m, q))
    if (second) panes.unshift(project.panes[0])
    setDraft(null)
    setMeasuring(false)
    update({ ...blank(), panes, active: second ? 1 : 0 })
  }
  async function lookup(q: Query = query, second = draft?.second ?? false) {
    if (!ready || busyFile.current) return
    edit(q, second)
    const token = ++request.current
    setOperation('search')
    try {
      const result = (await api.call('resolve', q)) as Resolution
      if (token !== request.current) return
      if (result.kind === 'selected' && result.selected) accept(q, [result.selected], second)
      else setDraft({ query: q, second, result })
    } catch (e) {
      if (token === request.current) setDraft({ query: q, second, error: errorText(e) })
    } finally {
      if (token === request.current) setOperation(null)
    }
  }
  function choose(mols: Molecule[]) {
    if (!draft?.result || !mols.length || mols.length > (draft.second ? 1 : 2)) return
    accept(draft.query, mols, draft.second)
  }

  async function generate(index?: number, regenerate = false) {
    if (!ready || blocked || busyFile.current) return
    resetMessages()
    const token = ++request.current
    const targets = index === undefined ? project.panes : [project.panes[index]]
    const missing = targets.filter((p) => !p.geometry || regenerate)
    if (missing.some((p) => !p.mol.can3d)) {
      setIssue(missing.find((p) => !p.mol.can3d)?.mol.reason || '3D is unavailable for this selection.')
      return
    }
    let current = missing[0]
    try {
      setOperation('model')
      const built = new Map<string, Geometry>()
      for (const p of missing) {
        current = p
        const nextSeed = regenerate && p.geometry ? (p.geometry.seed + 1) % 2147483647 : seed
        const model = (await api.call('geometry', { smiles: p.mol.smiles, seed: nextSeed })) as Geometry
        if (token !== request.current) return
        built.set(p.id, model)
      }
      setProject((old) => ({
        ...old,
        dim: index === undefined || old.panes.length === 1 ? 3 : old.dim,
        active: index ?? old.active,
        panes: old.panes.map((p) =>
          built.has(p.id)
            ? { ...p, geometry: built.get(p.id)!, camera: null, picks: [], warning: undefined }
            : p,
        ),
      }))
      setMeasuring(index !== undefined)
      setDirty(true)
    } catch (e) {
      if (token !== request.current) return
      setIssue(errorText(e))
      setMeasuring(false)
      if (current) updatePane(current.id, { warning: current.mol.name + ' · ' + errorText(e) })
      update({ dim: 2 })
    } finally {
      if (token === request.current) setOperation(null)
    }
  }

  function pick(i: number) {
    if (!selected?.geometry || !measuring) return
    const picks = selected.picks,
      limit = selected.tool === 'angle' ? 3 : 2
    const next =
      picks.length === limit ? [i] : picks.includes(i) ? picks.filter((x) => x !== i) : [...picks, i]
    updatePane(activeId, { picks: next })
  }

  async function files(cmd: Command) {
    if (busyFile.current) return
    if (cmd === 'find') {
      input.current?.select()
      return
    }
    if ((cmd === 'export' && !exportable) || ((cmd === 'save' || cmd === 'saveAs') && !savable)) {
      setIssue(
        draft
          ? 'Choose a structure or cancel the draft first.'
          : 'There is no current selection to save or export.',
      )
      return
    }
    if (cmd === 'open' && !ready) return
    invalidate()
    const token = request.current
    busyFile.current = true
    setOperation('file')
    resetMessages()
    const suggested = project.panes.map((p) => p.mol.name).join(' and ')
    try {
      if (cmd === 'new' || cmd === 'open') {
        if (dirty && !(await api.confirmDiscard())) return
        if (cmd === 'new') {
          await api.resetPath()
          setProject(blank())
          setFile('Untitled')
        } else {
          const chosen = await api.open()
          if (!chosen) return
          const loaded = await reopen(chosen.content, api.call)
          if (token !== request.current) return
          await api.commitOpen()
          setProject(loaded)
          setFile(filename(chosen.path))
          setNotice('Project reopened')
        }
        setMeasuring(false)
        setDraft(null)
        setDirty(false)
      } else if (cmd === 'export') {
        const image = await makeFigure(project)
        if (token !== request.current) return
        const path = await api.exportPng(image, suggested)
        if (path) setNotice('Exported ' + filename(path))
      } else {
        const path = await api.save(serialize(project), suggested, cmd === 'saveAs')
        if (path) {
          setDirty(false)
          setFile(filename(path))
          setNotice('Saved ' + filename(path))
        }
      }
    } catch (e) {
      setIssue(errorText(e))
    } finally {
      busyFile.current = false
      setOperation(null)
    }
  }

  useEffect(() => {
    const off = api?.onMenu((c) => void files(c))
    function keyboard(e: KeyboardEvent) {
      if (e.defaultPrevented || document.querySelector('dialog[open]')) return
      if (e.key === 'Escape') {
        cancel()
        return
      }
      if (!(e.ctrlKey || e.metaKey) || e.altKey) return
      const commands: Record<string, Command> = {
        s: e.shiftKey ? 'saveAs' : 'save',
        o: 'open',
        n: 'new',
        e: 'export',
        l: 'find',
      }
      const cmd = commands[e.key.toLowerCase()]
      if (cmd) {
        e.preventDefault()
        void files(cmd)
      }
    }
    window.addEventListener('keydown', keyboard)
    return () => {
      off?.()
      window.removeEventListener('keydown', keyboard)
    }
  })
  return {
    project,
    selected,
    activeId,
    draft,
    query,
    engine,
    ready,
    engineIssue,
    library,
    operation,
    measuring,
    dirty,
    file,
    input,
    issue,
    notice,
    exportable,
    savable,
    connect,
    lookup,
    edit,
    cancel,
    compare,
    choose,
    generate,
    pick,
    files,
    update,
    updatePane,
    setMeasuring,
    resetMessages,
    setNotice,
  }
}
export type Workspace = ReturnType<typeof useWorkspace>
