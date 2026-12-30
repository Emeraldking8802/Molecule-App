import type { Atom, Camera, Geometry } from './types'

export type Point = { x: number; y: number; z: number }
export type Sphere = Atom & { radius: number }
export type Frame = { atoms: Sphere[]; byId: Map<number, Sphere>; scale: number }
export type View = {
  geometry: Geometry
  camera: Camera | null
  picks: number[]
  highlight: number[]
  style: 'ball' | 'space'
  dark: boolean
}

// Illustrative radii (Å) only. Measurements always use the actual model coordinates.
const radii: Record<string, number> = {
  H: 1.2,
  He: 1.4,
  B: 1.92,
  C: 1.7,
  N: 1.55,
  O: 1.52,
  F: 1.47,
  Si: 2.1,
  P: 1.8,
  S: 1.8,
  Cl: 1.75,
  Br: 1.85,
  I: 1.98,
}
function radius(atom: Atom, style: View['style']) {
  const r = radii[atom.element] ?? 1.8
  return style === 'space' ? r : atom.element === 'H' ? 0.235 : 0.22 * r
}

function diff(a: Point, b: Point) {
  return { x: a.x - b.x, y: a.y - b.y, z: a.z - b.z }
}
function dot(a: Point, b: Point) {
  return a.x * b.x + a.y * b.y + a.z * b.z
}
function cross(a: Point, b: Point) {
  return { x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x }
}
function unit(p: Point) {
  const length = Math.hypot(p.x, p.y, p.z) || 1
  return { x: p.x / length, y: p.y / length, z: p.z / length }
}

function preferredUp(geometry: Geometry, byId: Map<number, Atom>) {
  for (const bond of geometry.bonds) {
    if (bond.order !== 2) continue
    const a = byId.get(bond.begin)!,
      b = byId.get(bond.end)!
    if (a.element === 'O' && b.element === 'C') return diff(a, b)
    if (a.element === 'C' && b.element === 'O') return diff(b, a)
  }
  const heavy = geometry.atoms.filter((a) => a.element !== 'H')
  if (heavy.length === 1 && geometry.atoms.length === 3) {
    const [h1, h2] = geometry.atoms.filter((a) => a.element === 'H')
    const a = diff(heavy[0], h1),
      b = diff(heavy[0], h2)
    return { x: a.x + b.x, y: a.y + b.y, z: a.z + b.z }
  }
}

const homeViews = new WeakMap<Geometry, Atom[]>()

/** Pick a deterministic, legible opening view. Only rigid rotations are allowed. */
function homeView(geometry: Geometry) {
  const cached = homeViews.get(geometry)
  if (cached) return cached
  const atoms = geometry.atoms,
    byId = new Map(atoms.map((a) => [a.index, a]))
  const up = preferredUp(geometry, byId)
  const bonds = geometry.bonds.map((b) => {
    const delta = diff(byId.get(b.begin)!, byId.get(b.end)!)
    return { direction: unit(delta), weight: b.order }
  })
  let best = -Infinity,
    chosen = atoms
  // A Fibonacci sphere samples sight lines without favouring any axes.
  const samples = atoms.length > 60 ? 36 : 144
  for (let i = 0; i < samples; i++) {
    const z = 1 - (2 * i + 1) / samples,
      r = Math.sqrt(1 - z * z)
    const phi = i * Math.PI * (3 - Math.sqrt(5))
    const n = { x: r * Math.cos(phi), y: r * Math.sin(phi), z }
    const upright = up && Math.abs(dot(unit(up), n)) < 0.95 && dot(up, up) > 1e-8
    const right = unit(cross(upright ? up : { x: 0, y: 1, z: 0 }, n))
    const north = cross(n, right)
    const projected = atoms.map((a) => ({ ...a, x: dot(a, right), y: dot(a, north), z: dot(a, n) }))
    // Favour unoccluded atoms and readable multiple bonds. In larger molecules,
    // allow the longest axis to run horizontally instead of forcing one bond upright.
    let score = 0
    for (const b of bonds) score -= b.weight * dot(b.direction, n) ** 2
    for (let j = 0; j < projected.length; j++) {
      const a = projected[j]
      for (let k = 0; k < j; k++) {
        const b = projected[k]
        const d2 = (a.x - b.x) ** 2 + (a.y - b.y) ** 2
        if (d2 > 1.2) continue
        const gap = radius(a, 'ball') + radius(b, 'ball') + 0.18
        score -= 24 * Math.max(0, gap - Math.sqrt(d2)) ** 2
      }
    }
    if (upright && atoms.length < 18) score += 4
    if (!upright || atoms.length >= 18) {
      const cx = projected.reduce((s, a) => s + a.x, 0) / atoms.length
      const cy = projected.reduce((s, a) => s + a.y, 0) / atoms.length
      let xy = 0,
        delta = 0
      for (const p of projected) {
        xy += (p.x - cx) * (p.y - cy)
        delta += (p.x - cx) ** 2 - (p.y - cy) ** 2
      }
      const angle = Math.atan2(2 * xy, delta) / 2,
        c = Math.cos(angle),
        s = Math.sin(angle)
      for (const p of projected) [p.x, p.y] = [p.x * c + p.y * s, p.y * c - p.x * s]
    }
    const width = Math.max(...projected.map((p) => p.x)) - Math.min(...projected.map((p) => p.x))
    const height = Math.max(...projected.map((p) => p.y)) - Math.min(...projected.map((p) => p.y))
    score += 0.48 * width + 0.3 * height - Math.max(0, height - width)
    if (score > best) {
      best = score
      chosen = projected
    }
  }
  homeViews.set(geometry, chosen)
  return chosen
}

export const HOME: Camera = [0, 0, 0, 1, 1]

/** Pre-multiply the stored quaternion by the rotation in the screen plane. */
export function turn(camera: Camera, dx: number, dy: number): Camera {
  const [x, y, z, w, zoom] = camera,
    angle = Math.hypot(dx, dy)
  if (!angle) return camera
  const k = Math.sin(angle / 2) / angle,
    a = dy * k,
    b = dx * k,
    c = Math.cos(angle / 2)
  const q = [c * x + a * w + b * z, c * y + b * w - a * z, c * z + a * y - b * x, c * w - a * x - b * y]
  const length = Math.hypot(...q)
  return [...q.map((v) => v / length), zoom]
}

export function zoomBy(camera: Camera, factor: number): Camera {
  return [...camera.slice(0, 4), Math.min(4, Math.max(0.35, camera[4] * factor))]
}

function bounds(atoms: Sphere[]) {
  const left = Math.min(...atoms.map((a) => a.x - a.radius))
  const right = Math.max(...atoms.map((a) => a.x + a.radius))
  const bottom = Math.min(...atoms.map((a) => a.y - a.radius))
  const top = Math.max(...atoms.map((a) => a.y + a.radius))
  return { x: (left + right) / 2, y: (bottom + top) / 2, w: right - left, h: top - bottom }
}

export function project(view: View, width: number, height: number): Frame {
  const original = homeView(view.geometry).map((a) => ({ ...a, radius: radius(a, view.style) }))
  const [x, y, z, w, zoom] = view.camera ?? HOME
  const q = { x, y, z }
  const rotated = original.map((a) => {
    const first = cross(q, a),
      second = cross(q, first)
    return {
      ...a,
      x: a.x + 2 * (w * first.x + second.x),
      y: a.y + 2 * (w * first.y + second.y),
      z: a.z + 2 * (w * first.z + second.z),
    }
  })
  const start = bounds(original),
    box = bounds(rotated)
  // Do not magnify when rotating toward an edge-on view.
  const scale =
    zoom *
    Math.min(
      (0.84 * width) / start.w,
      (0.84 * height) / start.h,
      (0.9 * width) / box.w,
      (0.9 * height) / box.h,
    )
  const atoms = rotated.map((a) => ({
    ...a,
    x: width / 2 + scale * (a.x - box.x),
    y: height / 2 - scale * (a.y - box.y),
    z: scale * a.z,
    radius: scale * a.radius,
  }))
  return { atoms, byId: new Map(atoms.map((a) => [a.index, a])), scale }
}

/** Pick the nearest visible sphere surface, rather than the nearest projected center. */
export function pickAt(atoms: Sphere[], x: number, y: number): number | null {
  let winner: number | null = null,
    closest = -Infinity
  for (const a of atoms) {
    const d2 = (x - a.x) ** 2 + (y - a.y) ** 2
    if (d2 > a.radius ** 2) continue
    const depth = a.z + Math.sqrt(a.radius ** 2 - d2)
    if (depth > closest) {
      closest = depth
      winner = a.index
    }
  }
  return winner
}
