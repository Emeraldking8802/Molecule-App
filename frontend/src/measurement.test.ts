import { describe, expect, it } from 'vitest'
import { measure } from './measurement'
import type { Geometry, Tool } from './types'
import { HOME, pickAt, project, turn, zoomBy } from './viewer-projection'
import type { View } from './viewer-projection'

const fixture: Geometry = {
  atoms: [
    { index: 8, element: 'C', x: 0, y: 0, z: 1 },
    { index: 3, element: 'O', x: 0, y: 0, z: 0 },
    { index: 5, element: 'C', x: 1, y: 0, z: 0 },
    { index: 9, element: 'H', x: -1, y: 0, z: 0 },
  ],
  bonds: [],
  method: 'fixture',
  forceField: 'fixture',
  seed: 0,
  version: '1',
  warnings: [],
}

describe('measurement in model coordinates', () => {
  it('ignores array order and projects no Z coordinates away', () => {
    expect(measure(fixture, 'distance', [3, 8])?.toFixed(3)).toBe('1.000')
    expect(measure(fixture, 'distance', [5, 8])).toBe(Math.SQRT2)
  })
  it('uses the second selected atom as the vertex', () => {
    expect(measure(fixture, 'angle', [5, 3, 8])?.toFixed(1)).toBe('90.0')
    expect(measure(fixture, 'angle', [3, 5, 8])).toBeCloseTo(45)
    expect(measure(fixture, 'angle', [5, 3, 9])).toBeCloseTo(180)
  })
  it('survives rigid rotation, translation and a JSON round trip', () => {
    const copy: Geometry = JSON.parse(JSON.stringify(fixture))
    copy.atoms = copy.atoms.reverse().map((a) => ({ ...a, x: a.z + 12, y: a.x - 5, z: a.y + 7 }))
    expect(measure(copy, 'angle', [5, 3, 8])).toBe(90)
    expect(measure(copy, 'distance', [3, 8])).toBe(1)
  })
  it.each<[Tool, number[]]>([
    ['angle', []],
    ['angle', [3, 8]],
    ['angle', [8, 3, 8]],
    ['distance', [3, 8, 5]],
    ['distance', [5, 5]],
    ['distance', [0, 3]],
  ])('does not fabricate %s for incompatible picks %j', (tool, picks) => {
    expect(measure(fixture, tool, picks)).toBeNull()
  })
  it('rejects missing and degenerate coordinates', () => {
    for (const z of [NaN, Infinity, 0]) {
      const data = { ...fixture, atoms: fixture.atoms.map((a) => (a.index === 8 ? { ...a, z } : a)) }
      expect(measure(data, 'angle', [5, 3, 8])).toBeNull()
      expect(measure(data, 'distance', [3, 8])).toBeNull()
    }
  })
})

describe('camera, selection and measurement', () => {
  const view: View = {
    geometry: fixture,
    dark: false,
    picks: [5, 3, 8],
    highlight: [],
    camera: null,
    style: 'ball',
  }

  it('fits every sphere into tall, square and wide panels by default', () => {
    for (const [width, height] of [
      [200, 460],
      [400, 400],
      [900, 325],
    ]) {
      for (const style of ['space', 'ball'] as const) {
        const frame = project({ ...view, style }, width, height)
        for (const a of frame.atoms) {
          expect(a.x - a.radius).toBeGreaterThanOrEqual(0)
          expect(a.y - a.radius).toBeGreaterThanOrEqual(0)
          expect(a.x + a.radius).toBeLessThanOrEqual(width)
          expect(a.y + a.radius).toBeLessThanOrEqual(height)
        }
      }
    }
  })
  it('can rotate and restore the same view without changing the saved coordinates', () => {
    const original = JSON.stringify(view)
    let camera = HOME
    for (let i = 0; i < 500; ++i) camera = turn(camera, 0.037, -0.18)
    expect(Math.hypot(...camera.slice(0, 4))).toBeCloseTo(1, 12)
    const rotated = { ...view, camera },
      loaded = JSON.parse(JSON.stringify(rotated))
    expect(project(rotated, 500, 400)).toEqual(project(loaded, 500, 400))
    expect(project(rotated, 500, 400)).not.toEqual(project(view, 500, 400))
    expect(measure(loaded.geometry, 'angle', loaded.picks)).toBe(90)
    expect(measure(loaded.geometry, 'distance', [3, 8])).toBe(1)
    expect(JSON.stringify(view)).toEqual(original)
    expect(zoomBy(HOME, 0.01)[4]).toBe(0.35)
    expect(zoomBy(HOME, 50)[4]).toBe(4)
  })
  it('picks the front-most visible surface rather than the closest center', () => {
    const small = { index: 20, element: 'H', x: 7, y: 2, z: 1, radius: 1 }
    const large = { index: 21, element: 'C', x: 6, y: 2, z: 0, radius: 4 }
    expect(pickAt([small, large], 7, 2)).toBe(21)
    expect(pickAt([large, small], 7, 2)).toBe(21)
    expect(pickAt([large, small], 20, 3)).toBeNull()
  })
})
