import { useLayoutEffect, useRef } from 'react'
import type { Camera } from './types'
import { HOME, pickAt, project, turn, zoomBy } from './viewer-projection'
import type { Frame, View } from './viewer-projection'
import { raster } from './viewer-raster'
export { elementColor } from './viewer-raster'

type ViewerProps = View & {
  onCamera: (camera: Camera) => void
  onPick?: (index: number) => void
}

function annotations(
  ctx: CanvasRenderingContext2D,
  view: View,
  frame: Frame,
  unit: number,
  hover: number | null,
) {
  const blue = view.dark ? '#82c0ff' : '#0866c1'
  const contrast = view.dark ? '#102239' : '#ffffff'
  const path = (x: number, y: number, r: number) => {
    ctx.beginPath()
    ctx.arc(x, y, r, 0, Math.PI * 2)
  }
  const stroke = (color: string, width: number) => {
    ctx.strokeStyle = color
    ctx.lineWidth = width * unit
    ctx.stroke()
  }
  for (const atom of frame.atoms) {
    const marked = view.highlight.includes(atom.index)
    const picked = view.picks.includes(atom.index)
    if (!marked && !picked && hover !== atom.index) continue
    path(atom.x, atom.y, atom.radius + 3.5 * unit)
    stroke(contrast, 5)
    stroke(marked && !picked ? (view.dark ? '#46dfcf' : '#00857a') : blue, 2.8)
  }
  const selected = view.picks.map((id) => frame.byId.get(id)!)
  if (selected.length >= 2) {
    ctx.lineJoin = 'round'
    ctx.beginPath()
    selected.forEach((a) => ctx.lineTo(a.x, a.y))
    stroke(contrast, 3.5)
    ctx.setLineDash([5 * unit, 3 * unit])
    stroke(blue, 2.5)
    ctx.setLineDash([])
    // Mark the projected vertex. The numeric angle always uses model coordinates.
    if (selected.length === 3) {
      const [a, b, c] = selected
      const start = Math.atan2(a.y - b.y, a.x - b.x)
      const end = Math.atan2(c.y - b.y, c.x - b.x)
      const extent = Math.atan2(Math.sin(end - start), Math.cos(end - start))
      const radius = Math.min(
        b.radius + 15 * unit,
        0.66 * Math.min(Math.hypot(a.y - b.y, a.x - b.x), Math.hypot(c.y - b.y, c.x - b.x)),
      )
      if (radius > b.radius + 3 * unit && Math.abs(extent) > 0.12) {
        ctx.beginPath()
        ctx.arc(b.x, b.y, radius, start, start + extent, extent < 0)
        stroke(contrast, 4.5)
        stroke(blue, 2.4)
      }
    }
  }
  ctx.textAlign = 'center'
  ctx.textBaseline = 'middle'
  ctx.font = 'bold ' + 12 * unit + 'px "Segoe UI", sans-serif'
  selected.forEach((atom, i) => {
    path(atom.x, atom.y, 10 * unit)
    ctx.fillStyle = blue
    ctx.fill()
    stroke(contrast, 1.5)
    ctx.fillStyle = contrast
    ctx.fillText(String(i + 1), atom.x, atom.y)
  })
  const atom = hover === null ? undefined : frame.byId.get(hover)
  if (atom) {
    const text = atom.element + (atom.index + 1)
    const half = ctx.measureText(text).width / 2 + 9 * unit
    const x = Math.max(half, Math.min(ctx.canvas.width - half, atom.x))
    const above = atom.y - atom.radius - 22 * unit
    const y = above < 14 * unit ? atom.y + atom.radius + 22 * unit : above
    ctx.beginPath()
    ctx.roundRect(x - half, y - 12 * unit, half * 2, 24 * unit, 6 * unit)
    ctx.fillStyle = '#142c47'
    ctx.fill()
    stroke('#ffffff', 1)
    ctx.fillStyle = '#ffffff'
    ctx.fillText(text, x, y)
  }
}

function paint(canvas: HTMLCanvasElement, view: View, unit: number, hover: number | null) {
  const { width, height } = canvas
  const ctx = canvas.getContext('2d')
  if (!ctx || !width || !height) return
  ctx.clearRect(0, 0, width, height)
  if (!view.geometry.atoms.length) return
  const frame = project(view, width, height)
  ctx.save()
  ctx.shadowColor = view.dark ? 'rgba(0,4,12,.38)' : 'rgba(10,37,72,.18)'
  ctx.shadowBlur = unit * 8
  ctx.shadowOffsetY = unit * 4
  ctx.drawImage(raster(canvas, frame, view), 0, 0)
  ctx.restore()
  ctx.save()
  annotations(ctx, view, frame, unit, hover)
  ctx.restore()
}

/** PNG export draws the exact same camera, atom IDs and measurements on a transparent layer. */
export function renderGeometry(canvas: HTMLCanvasElement, view: View): void {
  const { width, height } = canvas
  const unit = Math.max(1, Math.min(width, height) / 390)
  // The desktop viewport is supersampled by CSS. Use the same two samples per
  // axis for the report, where there is no CSS downsampling step.
  if (width * height > 1_000_000) return paint(canvas, view, unit, null)
  const output = canvas.getContext('2d')
  if (!width || !height || !output) return
  const layer = document.createElement('canvas')
  layer.width = width * 2
  layer.height = height * 2
  paint(layer, view, unit * 2, null)
  output.save()
  output.imageSmoothingEnabled = true
  output.imageSmoothingQuality = 'high'
  output.clearRect(0, 0, width, height)
  output.drawImage(layer, 0, 0, width, height)
  output.restore()
  layer.width = layer.height = 0
}

export function Viewer(props: ViewerProps) {
  const ref = useRef<HTMLCanvasElement>(null)
  const latest = useRef(props)
  const repaint = useRef<() => void>(() => {})
  useLayoutEffect(() => {
    latest.current = props
    repaint.current()
  })
  useLayoutEffect(() => {
    const canvas = ref.current!
    let hover: number | null = null
    let frame = 0
    let drag: {
      id: number
      x: number
      y: number
      start: Camera
      camera: Camera
      moved: boolean
    } | null = null
    const draw = () => {
      const width = canvas.clientWidth,
        height = canvas.clientHeight
      if (!width || !height) return
      // Supersample the resting frame. Limit the pixel budget when rotating large models.
      const ratio = Math.min(drag?.moved ? 1.1 : 2, Math.sqrt(2800000 / (width * height)))
      const w = Math.round(width * ratio),
        h = Math.round(height * ratio)
      if (canvas.width !== w || canvas.height !== h) {
        canvas.width = w
        canvas.height = h
      }
      const view = latest.current
      paint(canvas, drag ? { ...view, camera: drag.camera } : view, ratio, view.onPick ? hover : null)
    }
    const schedule = () => {
      if (!frame)
        frame = requestAnimationFrame(() => {
          frame = 0
          draw()
        })
    }
    const hit = (e: PointerEvent) => {
      const rect = canvas.getBoundingClientRect()
      const view = project(latest.current, rect.width, rect.height)
      return pickAt(view.atoms, e.clientX - rect.left, e.clientY - rect.top)
    }
    const over = (id: number | null) => {
      if (hover === id) return
      hover = id
      canvas.style.cursor = id === null ? 'grab' : 'crosshair'
      schedule()
    }
    const down = (e: PointerEvent) => {
      if (!e.isPrimary || e.button !== 0 || drag) return
      canvas.setPointerCapture(e.pointerId)
      const start = latest.current.camera ?? HOME
      drag = { id: e.pointerId, x: e.clientX, y: e.clientY, start, camera: start, moved: false }
      over(null)
      canvas.style.cursor = 'grabbing'
    }
    const move = (e: PointerEvent) => {
      if (!drag) {
        if (latest.current.onPick) over(hit(e))
        return
      }
      if (drag.id !== e.pointerId) return
      const dx = e.clientX - drag.x,
        dy = e.clientY - drag.y
      if (!drag.moved && Math.hypot(dx, dy) < 4) return
      drag.moved = true
      const factor = Math.PI / Math.max(140, Math.min(canvas.clientWidth, canvas.clientHeight))
      drag.camera = turn(drag.start, dx * factor, dy * factor)
      schedule()
    }
    const finish = (e: PointerEvent) => {
      if (drag?.id !== e.pointerId) return
      const { camera, moved } = drag
      drag = null
      canvas.style.cursor = 'grab'
      if (e.type === 'pointerup') {
        if (moved) latest.current.onCamera(camera)
        else if (latest.current.onPick) {
          const index = hit(e)
          if (index !== null) latest.current.onPick(index)
        }
      }
      schedule()
    }
    const wheel = (e: WheelEvent) => {
      if (drag || e.ctrlKey) return
      e.preventDefault()
      const pixels = e.deltaY * (e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 100 : 1)
      over(null)
      latest.current.onCamera(zoomBy(latest.current.camera ?? HOME, Math.exp(-pixels * 0.0014)))
    }
    const key = (e: KeyboardEvent) => {
      if (e.altKey || e.ctrlKey || e.metaKey || drag) return
      const c = latest.current.camera ?? HOME,
        step = e.shiftKey ? 0.04 : Math.PI / 12
      let next: Camera
      switch (e.key) {
        case 'ArrowLeft':
          next = turn(c, -step, 0)
          break
        case 'ArrowRight':
          next = turn(c, step, 0)
          break
        case 'ArrowUp':
          next = turn(c, 0, -step)
          break
        case 'ArrowDown':
          next = turn(c, 0, step)
          break
        case '+':
        case '=':
          next = zoomBy(c, 1.15)
          break
        case '-':
          next = zoomBy(c, 1 / 1.15)
          break
        case 'Home':
          next = HOME.slice()
          break
        default:
          return
      }
      e.preventDefault()
      over(null)
      latest.current.onCamera(next)
    }
    const leave = () => over(null)
    const resize = typeof ResizeObserver === 'function' ? new ResizeObserver(schedule) : null
    resize?.observe(canvas)
    const events = {
      pointerdown: down,
      pointermove: move,
      pointerleave: leave,
      pointerup: finish,
      pointercancel: finish,
      lostpointercapture: finish,
      wheel,
      keydown: key,
    }
    const listeners = Object.entries(events) as [string, EventListener][]
    for (const [name, listener] of listeners) canvas.addEventListener(name, listener, { passive: false })
    repaint.current = draw
    draw()
    return () => {
      cancelAnimationFrame(frame)
      resize?.disconnect()
      for (const [name, listener] of listeners) canvas.removeEventListener(name, listener)
      repaint.current = () => {}
    }
  }, [props.geometry])

  return (
    <canvas
      ref={ref}
      tabIndex={0}
      data-testid="model-canvas"
      style={{
        display: 'block',
        width: '100%',
        height: '100%',
        minWidth: 0,
        minHeight: 0,
        touchAction: 'none',
        cursor: 'grab',
      }}
      aria-label="Generated 3D model. Arrow keys rotate. Plus and minus zoom. Home resets the view."
    />
  )
}
