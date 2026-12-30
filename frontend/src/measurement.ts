import type { Geometry, Tool } from './types'

/** Atom IDs, never screen positions. The middle pick is the vertex of the angle. */
export function measure(geometry: Geometry, tool: Tool, picks: number[]): number | null {
  if (picks.length !== (tool === 'angle' ? 3 : 2) || new Set(picks).size !== picks.length) return null
  const atoms = new Map(geometry.atoms.map((atom) => [atom.index, atom]))
  const a = atoms.get(picks[0]),
    b = atoms.get(picks[1])
  if (!a || !b) return null
  const x = a.x - b.x,
    y = a.y - b.y,
    z = a.z - b.z
  const length = Math.hypot(x, y, z)
  if (!Number.isFinite(length) || length < 1e-10) return null
  if (tool === 'distance') return length

  const c = atoms.get(picks[2])
  if (!c) return null
  const u = c.x - b.x,
    v = c.y - b.y,
    w = c.z - b.z
  if (Math.hypot(u, v, w) < 1e-10) return null
  // atan2(|a × c|, a · c) retains precision near both 0 and 180 degrees.
  const cross = Math.hypot(y * w - z * v, z * u - x * w, x * v - y * u)
  const dot = x * u + y * v + z * w
  if (!Number.isFinite(cross) || !Number.isFinite(dot)) return null
  return (Math.atan2(cross, dot) * 180) / Math.PI
}
