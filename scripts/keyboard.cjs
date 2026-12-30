/** Run the built renderer with real Electron keyboard events and disposable dialog targets. */
const { app, dialog } = require('electron')
const path = require('node:path')
const fs = require('node:fs')
const { setTimeout: sleep } = require('node:timers/promises')
const root = path.resolve(__dirname, '..')
const temp = fs.mkdtempSync(path.join(root, 'checks-keyboard-'))
const project = path.join(temp, 'Keyboard.mwb')
const figure = path.join(temp, 'Keyboard.png')
app.setAppPath(root)
app.setPath('appData', temp)
app.setPath('userData', temp)
app.setPath('sessionData', temp)
app.setAppLogsPath(temp)
const fail = (error) => {
  console.error(error)
  app.exit(1)
}
dialog.showErrorBox = (_title, text) => fail(Error(text))
dialog.showSaveDialog = async (_, options) => ({
  canceled: false,
  filePath: options.filters[0].extensions[0] === 'mwb' ? project : figure,
})
dialog.showOpenDialog = async () => ({ canceled: false, filePaths: [project] })
dialog.showMessageBoxSync = () => {
  throw Error('Unexpected discard prompt')
}
app.once('browser-window-created', (_, win) => {
  win.show = () => {}
  win.webContents.setBackgroundThrottling(false)
  win.webContents.once('did-finish-load', () => exercise(win.webContents).catch(fail))
})
async function exercise(web) {
  const read = (expression) => web.executeJavaScript(expression)
  async function until(condition) {
    for (let n = 0; n < 400; n++) {
      if (await read('Boolean(' + condition + ')')) return
      await sleep(60)
    }
    throw Error(
      'Timed out waiting for ' + condition + ' ' + (await read('document.body.innerText')).slice(0, 380),
    )
  }
  const match = (selector) => 'document.activeElement.matches(' + JSON.stringify(selector) + ')'
  const exists = (selector) => 'document.querySelector(' + JSON.stringify(selector) + ')'
  async function key(keyCode, modifiers = []) {
    web.sendInputEvent({ type: 'keyDown', keyCode, modifiers })
    if (keyCode === 'Enter') web.sendInputEvent({ type: 'char', keyCode: '\r' })
    web.sendInputEvent({ type: 'keyUp', keyCode, modifiers })
    await sleep(25)
  }
  async function tabTo(selector, reverse = false) {
    await until(exists(selector))
    let count = 0
    while (!(await read(match(selector)))) {
      if (count++ > 52)
        throw Error(
          'Unreachable by Tab ' +
            selector +
            ' ' +
            (await read('document.activeElement.outerHTML')).slice(0, 100),
        )
      await key('Tab', reverse ? ['shift'] : [])
    }
  }
  async function press(selector, reverse = false) {
    await tabTo(selector, reverse)
    await key('Enter')
    console.log('Keyboard activated ' + selector)
  }
  await until(exists('[data-engine="ready"]'))
  web.focus()
  await key('L', ['control'])
  await until(match('.query input'))
  await web.insertText('C3H6O')
  await key('Enter')
  await press('[data-do=both]')
  await press('[data-do=highlight]')
  await press('[data-do="3d"]', true)
  await until('document.querySelectorAll(".diagram canvas").length===2')
  await press('[data-do=measure0]')
  await press('[data-do=angle]')
  await press('[data-atom="3"]')
  await press('[data-atom="1"]', true)
  await press('[data-atom="0"]', true)
  await until('document.body.innerText.includes("121.6°")')
  await tabTo('canvas', true)
  await key('Right')
  await key('Home')
  await press('[data-do=finish]')
  await key('S', ['control'])
  await until('document.body.innerText.includes("Saved Keyboard.mwb")')
  await key('N', ['control'])
  await until(exists('[data-do=example]'))
  await key('O', ['control'])
  await until('document.body.innerText.includes("121.6°")')
  await key('E', ['control'])
  await until('document.body.innerText.includes("Exported Keyboard.png")')
  if (!fs.existsSync(project) || !fs.existsSync(figure)) throw Error('Missing keyboard output')
  console.log('Keyboard-only comparison, measurement, rotation, save, new, open and PNG passed.')
  app.quit()
}
require(path.join(root, 'dist-electron', 'main.js'))
