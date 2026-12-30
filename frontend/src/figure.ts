import { renderGeometry } from './Viewer'
import type { Pane, Project } from './types'
import { chemical, describe, diagramURL, reading, atomNames, nice } from './project'

function canvas(width: number, height: number) {
  const c = document.createElement('canvas')
  c.width = width
  c.height = height
  return c
}

async function imageOf(cell: Pane, project: Project) {
  if (project.dim === 3 && cell.geometry) {
    const layer = canvas(1060, 690)
    renderGeometry(layer, {
      geometry: cell.geometry,
      camera: cell.camera,
      picks: cell.picks,
      highlight: project.highlight ? cell.mol.carbonyl : [],
      style: project.style,
      dark: false,
    })
    return layer
  }
  const img = new Image()
  img.src = diagramURL(cell.mol, project.highlight)
  await img.decode()
  return img
}

// Lay the report out independently of the window, theme and screen scale.
export async function makeFigure(project: Project) {
  const columns = project.panes.length
  const width = columns * 1150 + 80
  const images = await Promise.all(project.panes.map((p) => imageOf(p, project)))
  const paper = canvas(width, 1600)
  const context = paper.getContext('2d')
  if (!context) throw Error('This device could not prepare the PNG.')
  const ctx = context
  function font(size: number, weight = 400) {
    ctx.font = weight + ' ' + size + 'px "Segoe UI", sans-serif'
  }
  function wrap(s: string, size: number) {
    font(size)
    const lines: string[] = []
    let row = ''
    for (const token of s.match(/\S+\s*/g) ?? []) {
      if (ctx.measureText(row + token).width > 1030 && row) {
        lines.push(row)
        row = ''
      }
      for (const c of token) {
        if (ctx.measureText(row + c).width > 1030) {
          lines.push(row)
          row = ''
        }
        row += c
      }
    }
    if (row) lines.push(row)
    return lines
  }
  const metadata = project.panes.map((p) => {
    const m = p.mol,
      g = p.geometry,
      model = project.dim === 3
    const lines = [
      'Input · ' + nice(p.query.input_kind) + ' / ' + p.query.input,
      'SMILES · ' + m.smiles,
      ...(!model ? ['2D structure · RDKit'] : []),
      ...((model || reading(p)) && g
        ? [
            'Generated 3D · ' +
              g.method +
              ' / ' +
              g.forceField +
              ' · RDKit ' +
              g.version +
              ' · Seed ' +
              g.seed,
          ]
        : []),
      ...(project.highlight && m.carbonyl.length ? ['Highlighted group · C=O'] : []),
      ...(p.warning ? [p.warning] : []),
      ...(m.reason ? [m.reason] : []),
      ...m.warnings,
      ...((model || reading(p)) && g ? g.warnings : []),
    ]
    return lines.flatMap((line) => wrap(line, 25))
  })
  const height = 1180 + Math.max(...metadata.map((x) => x.length)) * 38
  if (height > 5000) throw Error('This figure has too many notes for a single PNG.')
  paper.height = height
  ctx.fillStyle = '#ffffff'
  ctx.fillRect(0, 0, width, height)
  function text(t: string, x: number, y: number, size: number, color = '#142d49', weight = 400) {
    font(size, weight)
    ctx.fillStyle = color
    ctx.fillText(t, x, y, 1060)
  }
  ctx.fillStyle = '#142d49'
  ctx.fillRect(0, 0, width, 127)
  text('Molecule Workbench', 74, 80, 42, '#ffffff', 650)
  text(columns === 2 ? 'STRUCTURE COMPARISON' : 'STRUCTURE REPORT', width - 465, 77, 27, '#afd4ff', 600)
  if (columns === 2) {
    ctx.fillStyle = '#d5dfeb'
    ctx.fillRect(width / 2, 172, 2, height - 228)
  }
  project.panes.forEach((p, i) => {
    const x = 80 + i * 1150,
      m = p.mol,
      im = images[i]
    text((columns > 1 ? (i ? 'B    ' : 'A    ') : '') + m.name, x, 224, 52, '#164997', 650)
    text(
      chemical(m.formula, m.charge) +
        '    ·    ' +
        m.mass.toFixed(2) +
        ' g/mol    ·    Charge ' +
        m.charge,
      x,
      278,
      32,
    )
    if (m.groups.length) text(nice(describe(m)), x, 323, 27, '#435c76')
    const scale = Math.min(1050 / im.width, 640 / im.height)
    ctx.drawImage(
      im,
      x + (1050 - im.width * scale) / 2,
      664 - (im.height * scale) / 2,
      im.width * scale,
      im.height * scale,
    )
    const measurement = reading(p)
    if (measurement)
      text('Generated model   /   ' + atomNames(p) + '     ' + measurement, x, 1040, 32, '#154eb2', 600)
    ctx.fillStyle = '#d5dfeb'
    ctx.fillRect(x, 1080, 1050, 2)
    metadata[i].forEach((row, j) => text(row, x, 1138 + 38 * j, 25, '#405672'))
  })
  const encoded = paper.toDataURL('image/png').split(',')[1]
  if (!encoded) throw Error('The PNG could not be prepared. Your project is unchanged.')
  return encoded
}
