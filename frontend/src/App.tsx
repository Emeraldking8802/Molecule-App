import { useEffect, useRef, useState } from 'react'
import {
  AlertCircle,
  ArrowRight,
  ArrowUpRight,
  BookOpen,
  Box,
  Check,
  ChevronDown,
  ChevronLeft,
  CircleHelp,
  Download,
  FilePlus2,
  FolderOpen,
  Loader2,
  Moon,
  Network,
  Save,
  Search,
  Sun,
  X,
  RotateCcw,
  MousePointer2,
} from 'lucide-react'
import { useWorkspace, type Workspace } from './useWorkspace'
import { chemical, describe, diagramURL, nice } from './project'
import type { Mode, Molecule } from './types'
import { Studio } from './Studio'
import { Viewer } from './Viewer'
import acetone from './acetone.json'

function Logo() {
  return (
    <svg className="logo" width="34" height="34" viewBox="0 0 40 40" aria-hidden>
      <rect width="40" height="40" rx="12" fill="#235ede" />
      <path d="M10 24 19 10 30 16 26 30 10 24 30 16" fill="none" stroke="#b5daff" strokeWidth="2" />
      <g fill="white">
        <circle cx="10" cy="24" r="4.4" />
        <circle cx="30" cy="16" r="3.7" />
        <circle cx="19" cy="10" r="3.2" />
        <circle cx="26" cy="30" r="3.2" />
      </g>
    </svg>
  )
}

function Header({ w, dark, toggle }: { w: Workspace; dark: boolean; toggle: () => void }) {
  const [options, setOptions] = useState(false)
  const menu = useRef<HTMLDivElement>(null)
  useEffect(() => {
    function close(e: Event) {
      if (!menu.current?.contains(e.target as Node)) setOptions(false)
    }
    function esc(e: KeyboardEvent) {
      if (e.key === 'Escape') setOptions(false)
    }
    window.addEventListener('pointerdown', close)
    window.addEventListener('keydown', esc)
    return () => {
      window.removeEventListener('pointerdown', close)
      window.removeEventListener('keydown', esc)
    }
  }, [])
  return (
    <header>
      <div className="brand">
        <Logo />
        <h1>Molecule Workbench</h1>
        <span className="version">2.0</span>
      </div>
      <div className="project-name" title={w.file}>
        {w.dirty ? '● ' : ''}
        {w.file}
      </div>
      <nav aria-label="Project">
        <button
          title="New project (Ctrl+N)"
          className="icon quiet"
          aria-label="New project"
          data-do="new"
          onClick={() => w.files('new')}
        >
          <FilePlus2 />
        </button>
        <button
          title="Open project (Ctrl+O)"
          className="quiet"
          data-do="open"
          disabled={!w.ready}
          onClick={() => w.files('open')}
        >
          <FolderOpen />
          Open
        </button>
        <div className="save-group" ref={menu}>
          <button
            title="Save project (Ctrl+S)"
            className="quiet"
            data-do="save"
            disabled={!w.savable}
            onClick={() => w.files('save')}
          >
            <Save />
            Save
          </button>
          <button
            className="quiet caret"
            aria-label="More save options"
            aria-expanded={options}
            disabled={!w.savable}
            onClick={() => setOptions(!options)}
          >
            <ChevronDown />
          </button>
          {options && w.savable && (
            <div className="dropdown">
              <button
                onClick={() => {
                  setOptions(false)
                  w.files('saveAs')
                }}
              >
                Save as… <kbd>Ctrl Shift S</kbd>
              </button>
            </div>
          )}
        </div>
        <button
          data-do="export"
          title="Export labeled image (Ctrl+E)"
          disabled={!w.exportable}
          onClick={() => w.files('export')}
        >
          <Download />
          Export PNG
        </button>
        <span className="divider" />
        <button
          className="icon quiet"
          title="Change theme"
          aria-label="Change theme"
          data-do="theme"
          onClick={toggle}
        >
          {dark ? <Sun /> : <Moon />}
        </button>
      </nav>
    </header>
  )
}

function Library({ w, close }: { w: Workspace; close: () => void }) {
  const ref = useRef<HTMLDialogElement>(null)
  const [term, setTerm] = useState('')
  useEffect(() => {
    ref.current?.showModal()
    ref.current?.querySelector('input')?.focus()
  }, [])
  const filter = term.trim().toLowerCase()
  const entries = w.library.filter((e) =>
    [e.name, e.formula, chemical(e.formula, e.charge), e.smiles].some((v) =>
      v.toLowerCase().includes(filter),
    ),
  )
  return (
    <dialog
      ref={ref}
      onCancel={close}
      aria-label="Local library"
      onClick={(e) => {
        if (e.target === ref.current) close()
      }}
    >
      <section className="library">
        <div className="row between">
          <h2>Local library</h2>
          <button className="quiet icon" aria-label="Close library" onClick={close}>
            <X />
          </button>
        </div>
        <div className="search-library">
          <Search />
          <input
            aria-label="Filter library"
            onKeyDown={(event) => {
              if (event.key === 'Enter' && entries.length === 1) {
                event.preventDefault()
                close()
                w.lookup({ input: entries[0].name, input_kind: 'name' })
              }
            }}
            placeholder="Filter by name, formula or SMILES"
            value={term}
            onChange={(e) => setTerm(e.target.value)}
          />
        </div>
        <div className="tag">{entries.length} structures</div>
        <div className="entries">
          {entries.map((e) => (
            <button
              key={e.smiles}
              onClick={() => {
                close()
                w.lookup({ input: e.name, input_kind: 'name' })
              }}
            >
              <span>{e.name}</span>
              <strong>{chemical(e.formula, e.charge)}</strong>
              <ArrowUpRight />
            </button>
          ))}
          {!entries.length && <p>No local entries match. Try a shorter name.</p>}
        </div>
      </section>
    </dialog>
  )
}

function SearchBar({ w }: { w: Workspace }) {
  const [show, setShow] = useState(false)
  const q = w.query
  return (
    <>
      <form
        className="search"
        onSubmit={(e) => {
          e.preventDefault()
          w.lookup()
        }}
      >
        <div className="query">
          <select
            aria-label="Input type"
            value={q.input_kind}
            onChange={(e) => w.edit({ ...q, input_kind: e.target.value as Mode })}
          >
            <option value="auto">Auto</option>
            <option value="name">Name</option>
            <option value="formula">Formula</option>
            <option value="smiles">SMILES</option>
          </select>
          <Search />
          <input
            aria-label="Molecular input"
            autoFocus
            ref={w.input}
            maxLength={512}
            spellCheck={false}
            autoComplete="off"
            value={q.input}
            placeholder={
              w.draft?.second ? 'Find a second molecule' : 'Enter a compound name, formula or SMILES'
            }
            onChange={(e) => w.edit({ ...q, input: e.target.value })}
          />
          {w.draft ? (
            <button
              type="button"
              className="icon quiet"
              data-do="cancel"
              title="Cancel lookup (Escape)"
              aria-label="Cancel lookup"
              onClick={w.cancel}
            >
              <X />
            </button>
          ) : (
            <kbd>Ctrl L</kbd>
          )}
        </div>
        <button
          disabled={!w.ready || !q.input.trim()}
          className="primary"
          type="submit"
          data-do="lookup"
        >
          Look up <ArrowRight />
        </button>
        <button type="button" data-do="library" disabled={!w.ready} onClick={() => setShow(true)}>
          <BookOpen /> Library
        </button>
      </form>
      {show && <Library w={w} close={() => setShow(false)} />}
    </>
  )
}

function Start({ w }: { w: Workspace }) {
  const [camera, setCamera] = useState<number[] | null>(null)
  const example = (input: string) => () => w.lookup({ input, input_kind: 'auto' })
  return (
    <div className="start">
      <section className="feature">
        <div className="pitch">
          <div className="eyebrow">
            <Network /> Featured comparison
          </div>
          <h2>
            Same formula.
            <br />
            Different bonds.
          </h2>
          <p>See how acetone and propanal arrange the same atoms in two different ways.</p>
          <button className="launch" data-do="example" disabled={!w.ready} onClick={example('C3H6O')}>
            Explore C₃H₆O <ArrowRight />
          </button>
        </div>
        <div className="hero-model">
          <Viewer
            geometry={acetone}
            camera={camera}
            onCamera={setCamera}
            picks={[]}
            highlight={[]}
            style="ball"
            dark={true}
          />
          <span className="caption">
            <MousePointer2 /> Drag to rotate acetone
          </span>
        </div>
      </section>
      <section className="examples">
        <h3>More ways to start</h3>
        <div className="choices">
          <button data-do="water" disabled={!w.ready} onClick={example('water')}>
            <span className="symbol">
              <Box />
            </span>
            <span>
              <b>Inspect water</b>
              <small>Measure the H–O–H angle</small>
            </span>
            <ArrowUpRight />
          </button>
          <button data-do="ambiguous" disabled={!w.ready} onClick={example('CO')}>
            <span className="symbol violet">
              <CircleHelp />
            </span>
            <span>
              <b>Interpret CO</b>
              <small>Compare formula and SMILES</small>
            </span>
            <ArrowUpRight />
          </button>
          <button disabled={!w.ready} onClick={() => w.files('open')}>
            <span className="symbol teal">
              <FolderOpen />
            </span>
            <span>
              <b>Open a project</b>
              <small>Continue from a .mwb file</small>
            </span>
            <ArrowUpRight />
          </button>
        </div>
      </section>
    </div>
  )
}

function Candidate({ mol, choose }: { mol: Molecule; choose: () => void }) {
  return (
    <article className="candidate">
      <div className="row between">
        <h3>{mol.name}</h3>
        <span className="sub">{nice(describe(mol))}</span>
      </div>
      <div className="preview">
        <img alt={mol.name + ' structure'} src={diagramURL(mol, false)} />
      </div>
      <div className="row between">
        <code>{mol.smiles}</code>
        <button data-do="inspect" onClick={choose}>
          Inspect <ArrowRight />
        </button>
      </div>
    </article>
  )
}

function Results({ w }: { w: Workspace }) {
  const { query: q, second, result: r, error } = w.draft!
  const search = (input_kind: Mode) => () => w.lookup({ ...q, input_kind })
  function cancel() {
    w.cancel()
    w.input.current?.focus()
  }
  const pair = r?.candidates.length === 2 && !second
  return (
    <div className="resolve">
      {second && (
        <div className="pinned">
          <span className="letter">A</span>
          {w.project.panes[0].mol.name} <span>Choose a structure for B</span>
        </div>
      )}
      {w.operation === 'search' ? (
        <div className="center">
          <Loader2 className="spin" /> Checking the local library…
        </div>
      ) : error ? (
        <section className="message">
          <AlertCircle />
          <h2>Check your input</h2>
          <p role="alert">{error}</p>
          <button onClick={() => w.input.current?.select()}>Edit input</button>
        </section>
      ) : !r ? (
        <section className="message">
          <Search />
          <h2>{second ? 'Add a second molecule' : 'Find a structure'}</h2>
          <p>
            Enter a name, such as water, or a formula, such as C₃H₆O. For a specific bonding pattern,
            choose SMILES.
          </p>
        </section>
      ) : r.kind === 'ambiguous' ? (
        <section className="message">
          <CircleHelp />
          <h2>How should we read “{q.input}”?</h2>
          <p>This input works as a formula and as a SMILES string. They give different results.</p>
          <div className="row">
            <button data-do="as-formula" onClick={search('formula')}>
              Formula · count atoms
            </button>
            <button data-do="as-smiles" onClick={search('smiles')}>
              SMILES · read bonds
            </button>
          </div>
        </section>
      ) : (
        <section className="matches">
          <div className="row between">
            <div>
              <div className="tag">Composition</div>
              <h2>
                {chemical(r.formula, r.charge)} <span>{r.mass.toFixed(2)} g/mol</span>
              </h2>
              <p>
                {Object.entries(r.counts)
                  .map(([e, n]) => n + ' × ' + e)
                  .join('   ·   ')}
                {'  ·  '}Net charge {r.charge}
              </p>
            </div>
            {pair && (
              <button className="primary" data-do="both" onClick={() => w.choose(r.candidates)}>
                Compare both <ArrowRight />
              </button>
            )}
          </div>
          <div className="match-label">
            <h3>
              {r.candidates.length === 1 ? '1 local match' : r.candidates.length + ' local matches'}
            </h3>
            <p>
              {r.candidates.length
                ? 'A formula gives atom counts. Choose a structure to see its bonds. Other isomers may exist.'
                : 'This formula is valid. No matching structure is available locally. Try a name or an explicit SMILES string.'}
            </p>
          </div>
          <div className="match-grid">
            {r.candidates.map((m) => (
              <Candidate key={m.smiles} mol={m} choose={() => w.choose([m])} />
            ))}
          </div>
        </section>
      )}
      <button className="back quiet" onClick={cancel}>
        <ChevronLeft />
        {w.selected ? 'Return to workspace' : 'Start over'}
      </button>
    </div>
  )
}

export default function App() {
  const w = useWorkspace()
  const [dark, setDark] = useState(() =>
    localStorage.getItem('mw2-theme')
      ? localStorage.getItem('mw2-theme') === 'dark'
      : !!window.matchMedia?.('(prefers-color-scheme: dark)').matches,
  )
  function toggle() {
    localStorage.setItem('mw2-theme', dark ? 'light' : 'dark')
    setDark(!dark)
  }
  const flash = w.issue || w.notice
  return (
    <div data-theme={dark ? 'dark' : 'light'} className="shell">
      <div className="app" inert={w.operation === 'file'}>
        <Header w={w} dark={dark} toggle={toggle} />
        <SearchBar w={w} />
        {w.engine === 'offline' && (
          <div className="banner danger" role="alert">
            <AlertCircle />
            {w.engineIssue}
            <button data-do="retry" onClick={w.connect}>
              <RotateCcw />
              Retry
            </button>
          </div>
        )}
        {flash && (
          <div role={w.issue ? 'alert' : 'status'} className={'banner ' + (w.issue ? 'danger' : '')}>
            <span>
              {w.issue ? <AlertCircle /> : <Check />}
              {flash}
            </span>
            <button aria-label="Dismiss" className="icon quiet" onClick={w.resetMessages}>
              <X />
            </button>
          </div>
        )}
        <main>
          {w.draft ? <Results w={w} /> : w.selected ? <Studio w={w} dark={dark} /> : <Start w={w} />}
        </main>
        <footer>
          <span className={'status ' + w.engine} data-engine={w.engine}>
            {w.ready
              ? 'Engine ready'
              : w.engine === 'offline'
                ? 'Engine offline'
                : 'Starting local engine…'}
          </span>
          <span className="status-desc">
            {w.measuring
              ? 'Select atoms in order'
              : w.draft?.second
                ? 'Comparing structures'
                : w.project.panes.length === 2
                  ? 'Comparison'
                  : w.selected
                    ? 'Structure'
                    : 'Local workspace'}
          </span>
          <span>{w.library.length ? w.library.length + ' structures  ·  ' : ''}Offline library</span>
        </footer>
      </div>
      {w.operation === 'file' && (
        <div className="veil" role="status">
          <span>
            <Loader2 className="spin" />
            Preparing file…
          </span>
        </div>
      )}
    </div>
  )
}
