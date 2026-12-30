import {
  ArrowLeft,
  ArrowLeftRight,
  Box,
  ChevronRight,
  CircleAlert,
  Highlighter,
  Loader2,
  Network,
  Plus,
  RotateCcw,
  Ruler,
  X,
} from 'lucide-react'
import type { Workspace } from './useWorkspace'
import type { Pane } from './types'
import { Viewer, elementColor } from './Viewer'
import { atomNames, atomSymbols, chemical, describe, diagramURL, nice, reading } from './project'

function Toggle({ w }: { w: Workspace }) {
  const { project: p, update } = w
  const can3d = p.panes.every((x) => x.mol.can3d)
  if (w.measuring)
    return (
      <button data-do="done" onClick={() => w.setMeasuring(false)}>
        <ArrowLeft />
        Back to {p.panes.length === 2 ? 'comparison' : 'structure'}
      </button>
    )
  if (w.operation === 'model')
    return (
      <div className="row">
        <Loader2 className="spin" />
        Generating model
        <button data-do="stop" onClick={w.cancel}>
          Cancel
        </button>
      </div>
    )
  return (
    <div className="row">
      {p.panes.length === 1 ? (
        <button data-do="compare" disabled={!w.ready} onClick={w.compare}>
          <Plus />
          Compare
        </button>
      ) : null}
      <div className="segments">
        <button
          data-do="2d"
          aria-pressed={p.dim === 2}
          onClick={() => p.dim !== 2 && update({ dim: 2 })}
        >
          <Network />
          2D
        </button>
        <button
          data-do="3d"
          aria-pressed={p.dim === 3}
          disabled={!can3d || !w.ready}
          onClick={() => p.dim !== 3 && w.generate()}
        >
          <Box />
          3D
        </button>
      </div>
    </div>
  )
}

function Display({ w, index, dark }: { w: Workspace; index: number; dark: boolean }) {
  const { project: p, measuring } = w
  const cell = p.panes[index],
    m = cell.mol
  const view3d = measuring || p.dim === 3,
    value = reading(cell)
  const groups = describe(m)
  return (
    <section className={'pane pane' + index} data-molecule={m.name}>
      <div className="pane-heading">
        <div className="row">
          {p.panes.length === 2 && <span className="letter">{index ? 'B' : 'A'}</span>}
          <div>
            <h3>{m.name}</h3>
            <span className="sub">{groups ? nice(groups) : chemical(m.formula, m.charge)}</span>
          </div>
        </div>
        {view3d && (
          <button
            aria-label={'Reset view for ' + m.name}
            title="Reset view"
            className="icon"
            onClick={() => w.updatePane(cell.id, { camera: null })}
          >
            <RotateCcw />
          </button>
        )}
      </div>
      <div className="diagram">
        {view3d && cell.geometry ? (
          <Viewer
            geometry={cell.geometry}
            highlight={p.highlight ? m.carbonyl : []}
            camera={cell.camera}
            picks={cell.picks}
            style={p.style}
            dark={dark}
            onPick={measuring ? w.pick : undefined}
            onCamera={(camera) => w.updatePane(cell.id, { camera })}
          />
        ) : (
          <img
            className="structure"
            src={diagramURL(m, p.highlight)}
            alt={m.name + ' · ' + chemical(m.formula, m.charge) + ' · ' + groups + ' · ' + m.smiles}
          />
        )}
      </div>
      {value && !measuring && (
        <div className="measure-note" title={atomNames(cell)}>
          {atomSymbols(cell)} <b>{value}</b>
        </div>
      )}
      <div className="pane-foot">
        <code title={'SMILES ' + m.smiles}>{m.smiles}</code>
        {!measuring && (
          <button
            data-do={'measure' + index}
            disabled={!w.ready || !m.can3d || !!w.operation}
            onClick={() => w.generate(index)}
          >
            <Ruler />
            Measure
          </button>
        )}
        {measuring && <small>Drag to rotate · Scroll to zoom</small>}
      </div>
    </section>
  )
}

function Measurement({ w }: { w: Workspace }) {
  const { selected: s } = w
  const geom = s.geometry!
  const angle = s.tool === 'angle'
  const set = (changes: Partial<Pane>) => w.updatePane(s.id, changes)
  const value = reading(s)
  return (
    <>
      <div className="tag">Model measurement</div>
      <div className="segments wide">
        <button
          data-do="distance"
          aria-pressed={!angle}
          onClick={() => set({ tool: 'distance', picks: [] })}
        >
          Distance
        </button>
        <button
          data-do="angle"
          disabled={geom.atoms.length < 3}
          aria-pressed={angle}
          onClick={() => set({ tool: 'angle', picks: [] })}
        >
          Angle
        </button>
      </div>
      <div aria-live="polite">
        <div className="value" data-reading={value}>
          {value || '—'}
          {value && <span>{atomSymbols(s)}</span>}
        </div>
        <p>{s.picks.length ? 'Pick order · ' + atomNames(s) : 'Choose atoms in the model or below.'}</p>
      </div>
      <p>
        {angle
          ? 'Select three atoms. The second is the vertex.'
          : 'Select two atoms for a distance in Å.'}
      </p>
      <div className="atoms" role="group" aria-label="Pick atoms">
        {geom.atoms.map(({ element, index }) => (
          <button
            key={index}
            data-atom={index}
            aria-pressed={s.picks.includes(index)}
            onClick={() => w.pick(index)}
          >
            {element}
            {index + 1}
          </button>
        ))}
      </div>
      <div className="row">
        <button
          className="fill"
          data-do="clear"
          disabled={!s.picks.length}
          onClick={() => set({ picks: [] })}
        >
          Clear
        </button>
        <button className="primary fill" data-do="finish" onClick={() => w.setMeasuring(false)}>
          Done
        </button>
      </div>
      <details>
        <summary>Model details</summary>
        <p>
          RDKit {geom.version} · {geom.method} · {geom.forceField} · Seed {geom.seed}
        </p>
        <p>Regenerating clears this model’s measurement and camera.</p>
        <button
          data-do="regenerate"
          disabled={!w.ready || !!w.operation}
          onClick={() => w.generate(w.project.active, true)}
        >
          <RotateCcw />
          Regenerate
        </button>
      </details>
    </>
  )
}

function Comparison({ w }: { w: Workspace }) {
  const [a, b] = w.project.panes.map((p) => p.mol)
  const example = [a.name, b.name].sort().join('|') === 'Acetone|Propanal'
  return (
    <>
      <div className="tag">Comparison</div>
      <h3>
        {example
          ? 'Structural isomers'
          : a.formula === b.formula && a.charge === b.charge
            ? 'Same composition'
            : 'Side by side'}
      </h3>
      {example && (
        <p>Both have 3 carbon, 6 hydrogen and 1 oxygen atom. The C=O bond is in a different position.</p>
      )}
      {[a, b].map((m, i) => (
        <div key={i} className="explanation">
          <strong>
            {i ? 'B' : 'A'} · {example ? nice(m.groups[0]) : m.name}
          </strong>
          <p>
            {example
              ? m.name === 'Acetone'
                ? 'The middle carbon has the C=O bond and two carbon neighbors.'
                : 'An end carbon has the C=O bond, one carbon neighbor and one hydrogen.'
              : chemical(m.formula, m.charge) + ' · ' + m.mass.toFixed(2) + ' g/mol'}
          </p>
          {!example && m.groups.length > 0 && <p>{nice(describe(m))}</p>}
        </div>
      ))}
    </>
  )
}

function Details({ w }: { w: Workspace }) {
  const p = w.selected,
    m = p.mol
  return (
    <>
      <div className="tag">Structure details</div>
      <div className="stats">
        <div>
          <span>Formula</span>
          <b>{chemical(m.formula, m.charge)}</b>
        </div>
        <div>
          <span>Molar mass</span>
          <b>{m.mass.toFixed(2)} g/mol</b>
        </div>
        <div>
          <span>Net charge</span>
          <b>
            {m.charge > 0 ? '+' : ''}
            {m.charge}
          </b>
        </div>
      </div>
      <div className="explanation">
        <strong>Composition</strong>
        <p>
          {Object.entries(m.counts)
            .map(([k, n]) => n + ' × ' + k)
            .join('  ·  ')}
        </p>
      </div>
      <div className="explanation">
        <strong>Identity</strong>
        <p>
          {p.query.input_kind === 'smiles' || /^smiles:/i.test(p.query.input)
            ? 'Explicit SMILES'
            : 'Local library'}{' '}
          · {nice(p.query.input_kind)} input
        </p>
        <p className="break">{p.query.input}</p>
      </div>
    </>
  )
}

function Sidebar({ w }: { w: Workspace }) {
  const p = w.project,
    both = p.panes.length === 2,
    model = w.measuring || p.dim === 3
  const shown = w.measuring ? [w.selected] : p.panes
  const warnings = new Set(
    shown
      .flatMap((cell) => [
        cell.mol.reason,
        ...cell.mol.warnings,
        cell.warning,
        ...(model ? cell.geometry?.warnings || [] : []),
      ])
      .filter(Boolean),
  )
  return (
    <aside className="inspector">
      {w.measuring ? <Measurement w={w} /> : both ? <Comparison w={w} /> : <Details w={w} />}
      {!w.measuring && p.panes.some((c) => c.mol.carbonyl.length > 0) && (
        <button
          aria-pressed={p.highlight}
          data-do="highlight"
          onClick={() => w.update({ highlight: !p.highlight })}
        >
          <Highlighter />
          {p.highlight ? 'Clear C=O highlight' : 'Highlight C=O'}
        </button>
      )}
      {model && (
        <div className="segments wide">
          <button
            aria-pressed={p.style === 'ball'}
            data-do="ball"
            onClick={() => w.update({ style: 'ball' })}
          >
            Ball &amp; stick
          </button>
          <button
            aria-pressed={p.style === 'space'}
            data-do="space"
            onClick={() => w.update({ style: 'space' })}
          >
            Space fill
          </button>
        </div>
      )}
      {[...warnings].map((v) => (
        <p className="caveat" key={v}>
          <CircleAlert />
          {v}
        </p>
      ))}
      {!w.measuring && both && (
        <div className="side-end">
          <button data-do="replace" disabled={!w.ready} onClick={w.compare}>
            <ArrowLeftRight />
            Replace B<ChevronRight />
          </button>
          <button
            data-do="closepair"
            className="quiet"
            disabled={!!w.operation}
            onClick={() => w.update({ panes: [p.panes[0]], active: 0 })}
          >
            <X />
            Close comparison
          </button>
        </div>
      )}
    </aside>
  )
}

export function Studio({ w, dark }: { w: Workspace; dark: boolean }) {
  const p = w.project,
    both = p.panes.length === 2 && !w.measuring
  const displayed = both ? p.panes : [w.selected]
  const elements = [...new Set(displayed.flatMap((x) => Object.keys(x.mol.counts)))]
  const model = w.measuring || p.dim === 3
  const methods = [...new Set(displayed.map((x) => x.geometry?.forceField))].join(' / ')
  const m = displayed[0].mol
  const same = displayed.every((x) => x.mol.formula === m.formula && x.mol.charge === m.charge)
  return (
    <section className="studio">
      <div className="ribbon">
        <div className="identity">
          {same ? (
            <>
              <strong>{chemical(m.formula, m.charge)}</strong>
              <span>{m.mass.toFixed(2)} g/mol</span>
              <span>{both ? 'Shared formula' : w.measuring ? 'Generated model' : m.name}</span>
            </>
          ) : (
            <>
              <strong>Comparison</strong>
              <span>{displayed.map((x) => chemical(x.mol.formula, x.mol.charge)).join('  /  ')}</span>
            </>
          )}
        </div>
        <Toggle w={w} />
      </div>
      <div className="workspace">
        <div className="board">
          <div className={'figures' + (both ? ' split' : '')}>
            {displayed.map((c, i) => (
              <Display key={c.id} w={w} dark={dark} index={both ? i : p.active} />
            ))}
          </div>
          <div className="legend">
            <div className="row">
              {elements.map((e) => (
                <span key={e}>
                  <i style={{ background: elementColor(e) }} />
                  {{
                    C: 'Carbon',
                    H: 'Hydrogen',
                    O: 'Oxygen',
                    N: 'Nitrogen',
                    S: 'Sulfur',
                    Cl: 'Chlorine',
                    Na: 'Sodium',
                  }[e] || e}
                </span>
              ))}
            </div>
            <span>
              {model ? 'Generated 3D · ' + methods + ' · Drag to rotate' : '2D connectivity · RDKit'}
            </span>
          </div>
        </div>
        <Sidebar w={w} />
      </div>
    </section>
  )
}
