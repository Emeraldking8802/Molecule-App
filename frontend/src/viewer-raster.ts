import type { Frame, Sphere, View } from './viewer-projection'

const colors: Record<string, string> = {
  H: '#f4f8ff',
  He: '#b6e9fd',
  Li: '#b791ee',
  B: '#ed9d88',
  C: '#495d76',
  N: '#3267db',
  O: '#e63e41',
  F: '#6bd284',
  Na: '#9675dc',
  Mg: '#86cb2a',
  Al: '#99a4b0',
  Si: '#ba9475',
  P: '#fa862e',
  S: '#f7c534',
  Cl: '#36b755',
  K: '#ad78cb',
  Ca: '#71ca46',
  Fe: '#d07040',
  Cu: '#c77d4a',
  Zn: '#8a8fa6',
  Br: '#ad3e27',
  I: '#8c46b8',
  Ag: '#bdc2cc',
  Au: '#e8bc37',
}
export const elementColor = (symbol: string) => colors[symbol] ?? '#5d9aab'

// A small orthographic software rasterizer keeps the exact same view on machines
// without WebGL and in PNG exports. Z increases toward the camera.
type Surface = {
  ctx: CanvasRenderingContext2D
  image: ImageData
  z: Float32Array
}
const surfaces = new WeakMap<HTMLCanvasElement, Surface>()

function surface(canvas: HTMLCanvasElement) {
  const { width, height } = canvas
  const old = surfaces.get(canvas)
  if (old && old.image.width === width && old.image.height === height) {
    old.z.fill(-Infinity)
    old.image.data.fill(0)
    return old
  }
  const layer = document.createElement('canvas')
  layer.width = width
  layer.height = height
  const ctx = layer.getContext('2d')!
  const value = {
    ctx,
    image: ctx.createImageData(width, height),
    z: new Float32Array(width * height).fill(-Infinity),
  }
  surfaces.set(canvas, value)
  return value
}

// Diffuse key, reflected fill and a soft specular highlight, all in view space.
function light(
  buffer: Surface,
  i: number,
  color: number,
  x: number,
  y: number,
  z: number,
  contact: number,
) {
  const key = Math.max(0, -0.46 * x - 0.61 * y + 0.645 * z)
  const half = Math.max(0, -0.254 * x - 0.336 * y + 0.907 * z)
  const s4 = half * half * half * half,
    s12 = s4 * s4 * s4
  const specular = 0.32 * s12 + 0.42 * s12 * s12 * s12
  const rim = (1 - z) ** 3
  const diffuse = (0.56 + 0.43 * key + 0.14 * z) * (1 - specular) * contact
  const white = 255 * specular * contact
  const offset = i * 4,
    pixels = buffer.image.data
  pixels[offset] = (color >> 16) * diffuse + white + 18 * rim
  pixels[offset + 1] = ((color >> 8) & 255) * diffuse + white + 26 * rim
  pixels[offset + 2] = (color & 255) * diffuse + white + 32 * rim
  pixels[offset + 3] = 255
}

function sphere(buffer: Surface, a: Sphere) {
  const { width, height } = buffer.image
  const r = a.radius
  const color = Number.parseInt(elementColor(a.element).slice(1), 16)
  const top = Math.max(0, Math.floor(a.y - r)),
    bottom = Math.min(height, Math.ceil(a.y + r))
  for (let y = top; y < bottom; ++y) {
    const dy = y + 0.5 - a.y,
      span2 = r * r - dy * dy
    if (span2 <= 0) continue
    const span = Math.sqrt(span2)
    const left = Math.max(0, Math.floor(a.x - span)),
      right = Math.min(width, Math.ceil(a.x + span))
    for (let x = left; x < right; ++x) {
      const dx = x + 0.5 - a.x,
        dz2 = span2 - dx * dx
      if (dz2 < 0) continue
      const dz = Math.sqrt(dz2),
        i = y * width + x
      if (buffer.z[i] >= a.z + dz) continue
      buffer.z[i] = a.z + dz
      light(buffer, i, color, dx / r, dy / r, dz / r, 1)
    }
  }
}

function cylinder(buffer: Surface, a: Sphere, b: Sphere, offset: number, r: number, dashed: boolean) {
  const { width, height } = buffer.image
  const dx = b.x - a.x,
    dy = b.y - a.y,
    dz = b.z - a.z
  const projected = Math.hypot(dx, dy),
    length = Math.hypot(projected, dz)
  if (projected < 0.5) return
  const ux = dx / projected,
    uy = dy / projected,
    c = projected / length,
    s = dz / length
  const x0 = a.x - uy * offset,
    y0 = a.y + ux * offset
  const left = Math.max(0, Math.floor(Math.min(x0, x0 + dx) - r))
  const right = Math.min(width, Math.ceil(Math.max(x0, x0 + dx) + r))
  const top = Math.max(0, Math.floor(Math.min(y0, y0 + dy) - r))
  const bottom = Math.min(height, Math.ceil(Math.max(y0, y0 + dy) + r))
  for (let y = top; y < bottom; ++y) {
    for (let x = left; x < right; ++x) {
      const px = x + 0.5 - x0,
        py = y + 0.5 - y0
      // u is distance along the projected axis, v across it. Solve for the
      // nearest cylinder surface, then clip at the two endpoints in 3D.
      const u = px * ux + py * uy,
        v = py * ux - px * uy
      if (Math.abs(v) > r) continue
      const w = Math.sqrt(r * r - v * v)
      const t = (u + s * w) / c
      if (t < 0 || t > length || (dashed && ((t / length) * 6) % 1 > 0.64)) continue
      const depth = a.z + (s * u + w) / c,
        i = y * width + x
      if (buffer.z[i] >= depth) continue
      buffer.z[i] = depth
      const edge = Math.min(t - a.radius, length - t - b.radius)
      const contact = 0.78 + 0.22 * Math.max(0, Math.min(1, edge / (2 * r)))
      light(
        buffer,
        i,
        0x98adc5,
        (-w * s * ux - v * uy) / r,
        (-w * s * uy + v * ux) / r,
        (w * c) / r,
        contact,
      )
    }
  }
}

export function raster(canvas: HTMLCanvasElement, frame: Frame, view: View) {
  const buffer = surface(canvas)
  for (const a of frame.atoms) sphere(buffer, a)
  if (view.style === 'ball') {
    const s = frame.scale
    for (const bond of view.geometry.bonds) {
      const a = frame.byId.get(bond.begin)!,
        b = frame.byId.get(bond.end)!
      if (bond.order <= 1) {
        cylinder(buffer, a, b, 0, s * 0.099, false)
      } else if (bond.order <= 2) {
        cylinder(buffer, a, b, -s * 0.1, s * 0.062, false)
        cylinder(buffer, a, b, s * 0.1, s * 0.062, bond.order === 1.5)
      } else {
        for (const side of [-1, 0, 1]) cylinder(buffer, a, b, side * s * 0.15, s * 0.045, false)
      }
    }
  }
  buffer.ctx.putImageData(buffer.image, 0, 0)
  return buffer.ctx.canvas
}
