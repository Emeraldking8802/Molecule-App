import { contextBridge, ipcRenderer, type IpcRendererEvent } from 'electron'
import type { Reply, WorkbenchBridge } from './contracts'

// Sandboxed Electron preloads cannot import other local runtime modules.
async function invoke<T>(channel: string, ...args: unknown[]): Promise<T> {
  const response: Reply<T> = await ipcRenderer.invoke(channel, ...args)
  if (!response.ok) throw new Error(response.message)
  return response.value
}

function listen<T>(channel: string, callback: (data: T) => void): () => void {
  const listener = (_: IpcRendererEvent, data: T) => callback(data)
  ipcRenderer.on(channel, listener)
  return () => {
    ipcRenderer.removeListener(channel, listener)
  }
}

const bridge: WorkbenchBridge = {
  call: (command, payload) => invoke('engine:call', command, payload),
  cancelGeometry: () => invoke('engine:cancelGeometry'),
  onEngineOffline: (callback) => listen('engine:offline', callback),
  open: () => invoke('document:open'),
  commitOpen: () => invoke('document:commit'),
  resetPath: () => invoke('document:reset'),
  save: (content, name, saveAs) => invoke('document:save', content, name, saveAs),
  exportPng: (data, name) => invoke('document:png', data, name),
  confirmDiscard: () => invoke('document:discard'),
  setDirty: (dirty) => {
    ipcRenderer.send('document:dirty', dirty)
  },
  onMenu: (callback) => listen('desktop:menu', callback),
}

contextBridge.exposeInMainWorld('workbench', Object.freeze(bridge))
