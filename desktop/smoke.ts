/** Fixed offline acceptance run. Only reachable with explicit smoke-mode launch flags. */
import type { BrowserWindow } from 'electron'
import { existsSync, readFileSync, writeFileSync } from 'node:fs'
import { join } from 'node:path'
import { setTimeout as delay } from 'node:timers/promises'

export async function runSmoke(win: BrowserWindow, dir: string, stopEngine: () => Promise<void>) {
  const web = win.webContents
  const checks: string[] = []
  const note = (s: string) => {
    checks.push(s)
    console.log(s)
  }
  const path = (name: string) => join(dir, name)
  const evalUI = (expression: string) => web.executeJavaScript(expression, true)
  const by = (action: string) => 'document.querySelector(\'[data-do="' + action + '"]\')'
  async function until(predicate: string, timeout = 22000) {
    const end = Date.now() + timeout
    do {
      if (await evalUI('Boolean(' + predicate + ')')) return
      await delay(70)
    } while (Date.now() < end)
    throw Error(
      'Timed out waiting for ' +
        predicate +
        '   ' +
        (await evalUI('document.body.innerText')).slice(0, 1600),
    )
  }
  const visible = (s: string) => 'document.body.innerText.includes(' + JSON.stringify(s) + ')'
  const includes = (s: string) => until(visible(s))
  const idle = () => until('!document.querySelector(".veil")')
  async function click(action: string) {
    const item = by(action)
    await until(item + ' && !' + item + '.disabled')
    await evalUI(item + '.click()')
    await delay(60)
  }
  async function capture(name: string) {
    await until('Array.from(document.images).every(im=>im.complete&&im.naturalWidth>0)')
    await evalUI('if (!document.querySelector("dialog[open]")) document.activeElement?.blur()')
    await web.capturePage()
    await evalUI(
      'new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve(true))))',
    )
    await delay(320)
    await web.capturePage()
    await delay(90)
    const clip = await web.capturePage()
    if (clip.isEmpty()) throw Error('Empty app capture')
    writeFileSync(path(name + '.png'), clip.toPNG(), { flag: 'wx' })
    const layout = await evalUI(
      '({width:innerWidth,height:innerHeight,overflow:[...document.querySelectorAll("main,.pane,.inspector,header,.search")].filter(x=>x.scrollWidth>x.clientWidth+2).map(x=>x.className)})',
    )
    note(name + ' ' + JSON.stringify(layout))
    if (layout.overflow.length) throw Error('Unexpected horizontal overflow at ' + name)
  }
  async function input(text: string, mode = 'auto') {
    await evalUI(
      '(()=>{const field=document.querySelector(".query input"); const type=document.querySelector(".query select");type.value=' +
        JSON.stringify(mode) +
        ';type.dispatchEvent(new Event("change",{bubbles:true}));})()',
    )
    await delay(40)
    await evalUI(
      '(()=>{const f=document.querySelector(".query input");Object.getOwnPropertyDescriptor(HTMLInputElement.prototype,"value").set.call(f,' +
        JSON.stringify(text) +
        ');f.dispatchEvent(new Event("input",{bubbles:true}));})()',
    )
    await click('lookup')
  }
  const engine = () => until('document.querySelector(\'[data-engine="ready"]\')', 45000)
  const diagrams = (n: number) => until('document.querySelectorAll(".pane").length===' + n)
  async function save() {
    await click('save')
    await includes('Saved Example.mwb')
    await idle()
    return JSON.parse(readFileSync(path('Example.mwb'), 'utf8'))
  }
  async function reopen() {
    await click('open')
    await includes('Project reopened')
    await idle()
  }
  async function figure() {
    await click('export')
    await includes('Exported Figure.png')
    await idle()
    const bytes = readFileSync(path('Figure.png'))
    if (bytes.readUInt32BE(16) < 1200 || bytes.length < 15000) throw Error('PNG has insufficient data')
  }
  const done = () =>
    writeFileSync(path(second ? 'reopen-checks.json' : 'checks.json'), JSON.stringify(checks, null, 2), {
      flag: 'wx',
    })
  const second = process.env.MW_REOPEN_ONLY === '1'
  if (second) {
    await engine()
    if (!existsSync(path('Example.mwb'))) throw Error('No previous example')
    await reopen()
    await diagrams(2)
    await includes('°')
    await capture('reopened')
    return done()
  }
  if (existsSync(path('Example.mwb')) || existsSync(path('Figure.png')))
    throw Error('Choose an empty test directory')
  await engine()
  if (await evalUI('document.querySelector(".shell").dataset.theme==="dark"')) await click('theme')
  await capture('01-start')
  await click('water')
  await diagrams(1)
  await includes('Water')
  await capture('02-water')
  await evalUI('window.dispatchEvent(new KeyboardEvent("keydown",{bubbles:true,key:"l",ctrlKey:true}))')
  await until('document.activeElement===document.querySelector(".query input")')
  await save()
  await click('new')
  await reopen()
  await diagrams(1)
  await includes('Water')
  await figure()
  note('Water selected, saved, reopened and exported.')
  await input('notamolecule', 'name')
  await includes('Check your input')
  await until(by('export') + '.disabled && ' + by('save') + '.disabled')
  await click('cancel')
  await includes('Water')
  await stopEngine()
  await includes('Engine offline')
  await click('retry')
  await engine()
  await input('CO₂')
  await includes('1 local match')
  await click('inspect')
  await includes('Carbon dioxide')
  await input('CO')
  await includes('How should we read')
  await capture('03-ambiguous')
  await click('as-smiles')
  await includes('Methanol')
  await input('sodium chloride', 'name')
  await includes('Sodium chloride')
  await until(by('3d') + '.disabled')
  note(
    'Rejected draft, blocked stale export, forced helper stop and recovery, CO₂, ambiguity and separate ions.',
  )
  await input('C3H6O')
  await includes('2 local matches')
  await capture('04-matches')
  const visibility = await evalUI(`(() => {
    const panel = document.querySelector('.resolve').getBoundingClientRect()
    const buttons = [...document.querySelectorAll('[data-do=inspect],[data-do=both]')]
    return buttons.length === 3 && buttons.every(button => {
      const r = button.getBoundingClientRect()
      return r.width > 0 && r.height > 0 && r.bottom <= panel.bottom && r.top >= panel.top
    })
  })()`)
  if (!visibility && (await evalUI('innerWidth >= 780 && innerHeight >= 535')))
    throw Error('Candidate buttons extend past the panel')
  await click('both')
  await diagrams(2)
  await capture('05-compare')
  await click('highlight')
  await capture('06-highlight')
  await click('3d')
  await until('document.querySelectorAll(".diagram canvas").length===2')
  await capture('07-models')
  await click('measure0')
  await click('angle')
  const atom = async (i: number) => {
    await evalUI('document.querySelector(\'[data-atom="' + i + '"]\').click()')
    await delay(65)
  }
  await atom(3)
  await atom(1)
  await atom(0)
  await includes('°')
  await capture('08-angle')
  const reading = await evalUI('document.querySelector("[data-reading]").dataset.reading')
  if (!/^[1][012][0-9]\.[0-9]°$/.test(reading)) throw Error('Unexpected acetone angle ' + reading)
  await evalUI(
    'document.querySelector(".diagram canvas").dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowRight",bubbles:true}))',
  )
  await delay(90)
  await until(visible(reading))
  await evalUI(
    'document.querySelector(".diagram canvas").dispatchEvent(new KeyboardEvent("keydown",{key:"Home",bubbles:true}))',
  )
  note('Ctrl+L, arrow-key rotation and Home reset with invariant reading.')
  if (process.env.MW_CAPTURE_TURN === '1') {
    for (let i = 0; i < 28; i++) {
      await evalUI(
        'document.querySelector(".diagram canvas").dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowRight",shiftKey:true,bubbles:true}))',
      )
      await web.capturePage()
      await delay(100)
      const image = await web.capturePage()
      writeFileSync(path('turn-' + String(i).padStart(2, '0') + '.png'), image.toPNG(), { flag: 'wx' })
    }
    await evalUI(
      'document.querySelector(".diagram canvas").dispatchEvent(new KeyboardEvent("keydown",{key:"Home",bubbles:true}))',
    )
  }
  await until(visible(reading))
  await click('finish')
  await click('theme')
  await capture('09-dark')
  await click('theme')
  const original = await save()
  await click('new')
  await reopen()
  await diagrams(2)
  await includes(reading)
  await figure()
  const restored = await save()
  if (JSON.stringify(original) !== JSON.stringify(restored)) throw Error('Project changed on round trip')
  note('Both identities, cameras, coordinates, atom IDs, highlight and angle persisted. ' + reading)
  await click('replace')
  await includes('Choose a structure for B')
  await click('cancel')
  await diagrams(2)
  await capture('10-finished')
  await click('library')
  await includes('Local library')
  await capture('11-library')
  await until('document.activeElement.matches("dialog input")')
  await evalUI(`(() => {
    const f = document.activeElement
    Object.getOwnPropertyDescriptor(HTMLInputElement.prototype,'value').set.call(f,'caffeine')
    f.dispatchEvent(new Event('input',{bubbles:true}))
  })()`)
  await until('document.querySelectorAll(".entries button").length === 1')
  await evalUI(
    'document.activeElement.dispatchEvent(new KeyboardEvent("keydown",{key:"Enter",bubbles:true}))',
  )
  await diagrams(1)
  await includes('Caffeine')
  note('Filtered library via keyboard and opened the only match without submitting the previous query.')
  done()
}
