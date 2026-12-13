/* Boots Pyodide and exposes the pvbess engine as window.PVBESS_API.
   Used only by the static (GitHub Pages) build; the local tool talks to the
   Python server over HTTP instead. */

const PYODIDE_VERSION = "__PYODIDE_VERSION__";
const PYODIDE_URL = `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`;
const WHEEL_FILE = "__WHEEL__"; // injected at build time

let bridgeReady = null;

function loadBridge() {
  if (bridgeReady) return bridgeReady;
  bridgeReady = (async () => {
    const pyodide = await loadPyodide({ indexURL: PYODIDE_URL });
    await pyodide.loadPackage(["numpy", "micropip"]);
    const micropip = pyodide.pyimport("micropip");
    await micropip.install(new URL(WHEEL_FILE, window.location.href).href, {
      deps: false,
    });
    pyodide.runPython("from pvbess import bridge");
    return pyodide;
  })();
  return bridgeReady;
}

async function callBridge(fn, payload) {
  const pyodide = await loadBridge();
  pyodide.globals.set("__payload_json", JSON.stringify(payload));
  const result = pyodide.runPython(
    `getattr(bridge, ${JSON.stringify(fn)})(__payload_json)`
  );
  return JSON.parse(result);
}

window.PVBESS_API = {
  run: (payload) => callBridge("run", payload),
  size: (payload) => callBridge("size", payload),
  optimizeArbitrage: (payload) => callBridge("optimize_arbitrage", payload),
  pvProfile: () =>
    Promise.reject(new Error("PVGIS is not available in the browser build")),
  parseXlsx: (payload) => callBridge("parse_xlsx", payload),
  capabilities: { pvgis: false, coarseGrid: true },
};

// Warm up in the background so the first click is fast.
loadBridge().catch((error) => console.error("Pyodide failed to load", error));
