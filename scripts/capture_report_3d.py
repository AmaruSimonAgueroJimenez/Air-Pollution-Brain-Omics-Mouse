#!/usr/bin/env python3
"""Capture static screenshots of the interactive 3D viewers for the written results report.

The viewers in docs/assets/viewer*/ are served from a local http.server and driven with
headless Google Chrome through the DevTools protocol (websocket-client); WebGL is rendered
with SwiftShader so that no GPU is required. Every capture sets the viewer state through its
own form controls (gene, contrast, focus, tracts, Allen streamlines) and records that state,
the viewer page and the PNG SHA-256 in figures/captures_3d.json.

Usage:
  .venv-analysis/bin/python scripts/capture_report_3d.py [--only NAME] [--out DIR] [--hide-zero]

--hide-zero ticks the viewers' "hide measured zero-count cells" control before each capture
(display only: the analysis is unchanged) and records, per capture, how many registered cells
were hidden. The findings slides use this mode with
--out results/findings_slides/captures_3d_hidezero.
"""
from pathlib import Path
import argparse
import base64
import hashlib
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.request

import websocket  # websocket-client

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
OUT = ROOT / "reports/informe_resultados_2026-12/figures"
CHROME = os.environ.get("CHROME", "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
W, H, DPR = 1680, 1250, 2

# Each capture: page, form state, the element(s) to crop and the nature of what is shown.
CAPTURES = [
    dict(name="3d_01_hipotalamo_Tll1_tractos", page="assets/viewer/index-es.html",
         gene="Tll1", state={"focus": "hypothalamus", "tracts": "region", "streamlines": "none"},
         crop="plots", nature="medido (referencia) + simulado (escenario) + anatómico (tractos CCF)"),
    dict(name="3d_02_hipotalamo_Tll1_cerebro_completo", page="assets/viewer/index-es.html",
         gene="Tll1", state={"focus": "brain", "tracts": "region", "streamlines": "region"},
         crop="plots", nature="medido + simulado + tractos CCF + trayectorias Allen (ratones no expuestos)"),
    dict(name="3d_03_corteza_Fosb_tractos", page="assets/viewer-cortex/index-es.html",
         gene="Fosb", state={"focus": "hypothalamus", "tracts": "region", "streamlines": "none"},
         crop="plots", nature="medido + simulado + tractos CCF"),
    dict(name="3d_04_corteza_Fosb_conectividad_cerebro", page="assets/viewer-cortex/index-es.html",
         gene="Fosb", state={"focus": "brain", "tracts": "region", "streamlines": "region"},
         crop="plots", nature="medido + simulado + tractos CCF + conectividad Allen"),
    dict(name="3d_05_hipocampo_O3_M3E4_Epha6_fimbria", page="assets/viewer-hippocampus/index-es.html",
         gene="Epha6", contrast="M3_E4", state={"focus": "hypothalamus", "tracts": "region", "streamlines": "none"},
         crop="plots", nature="medido + simulado + tractos CCF (fimbria/fórnix)"),
    dict(name="3d_06_bulbo_10mgkg_Gfap_LOT", page="assets/viewer-olfactory/index-es.html",
         gene="Gfap", contrast="10", state={"focus": "hypothalamus", "tracts": "region", "streamlines": "none"},
         crop="plots", nature="medido + simulado + tractos CCF (tracto olfatorio lateral)"),
    dict(name="3d_07_red_ACA_up", page="assets/viewer-network/index-es.html",
         netset="ACA_PM|up", width=1150, state={"topn": "10", "hemisphere": "both", "tracts": "used"},
         crop="scene", nature="inferido (conectividad Allen × expresión basal del atlas)"),
    dict(name="3d_08_red_HIP_M3E4_down", page="assets/viewer-network/index-es.html",
         netset="HIP_M3_E4|down", width=1150, state={"topn": "10", "hemisphere": "both", "tracts": "used"},
         crop="scene", nature="inferido (conectividad Allen × expresión basal del atlas)"),
    dict(name="3d_09_bulbo_10mgkg_Gfap_cerebro", page="assets/viewer-olfactory/index-es.html",
         gene="Gfap", contrast="10", state={"focus": "brain", "tracts": "region", "streamlines": "region"},
         crop="plots", nature="medido + simulado + tractos CCF + conectividad Allen (1 experimento MOB)"),
    # Bayesian cell-type layer (scripts/simulate_bayesian_celltype.py); added next to the deterministic
    # captures above, which are unchanged. Capture with --only bayes.
    dict(name="3d_10_corteza_Fosb_bayes_media", page="assets/viewer-cortex/index-es.html",
         gene="Fosb", state={"scenario": "bayes_mean", "focus": "hypothalamus", "tracts": "none", "streamlines": "none"},
         crop="plots", nature="medido (referencia) + simulado bayesiano (media posterior de δ por tipo celular)"),
    dict(name="3d_11_corteza_Fosb_bayes_prob", page="assets/viewer-cortex/index-es.html",
         gene="Fosb", state={"scenario": "bayes_prob", "focus": "hypothalamus", "tracts": "none", "streamlines": "none"},
         crop="plots", nature="medido (referencia) + simulado bayesiano (P(δ > 0) por tipo celular)"),
]


def free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class CDP:
    def __init__(self, ws_url):
        self.ws = websocket.create_connection(ws_url, timeout=120, max_size=None)
        self.i = 0

    def call(self, method, **params):
        self.i += 1
        my = self.i
        self.ws.send(json.dumps({"id": my, "method": method, "params": params}))
        while True:
            msg = json.loads(self.ws.recv())
            if msg.get("id") == my:
                if "error" in msg:
                    raise RuntimeError(f"{method}: {msg['error']}")
                return msg.get("result", {})

    def js(self, expr, timeout=60):
        r = self.call("Runtime.evaluate", expression=expr, awaitPromise=True, returnByValue=True,
                      timeout=timeout * 1000)
        if r.get("exceptionDetails"):
            raise RuntimeError(f"JS error: {r['exceptionDetails']}")
        return r.get("result", {}).get("value")

    def wait(self, expr, timeout=120, poll=0.5):
        t0 = time.time()
        while time.time() - t0 < timeout:
            try:
                if self.js(expr):
                    return True
            except RuntimeError:
                pass
            time.sleep(poll)
        raise TimeoutError(expr)


SET_STATE_JS = r"""
(async (st) => {
  const $ = id => document.getElementById(id);
  for (const [k, v] of Object.entries(st)) {
    const el = $(k); if (!el) continue;
    if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
    el.dispatchEvent(new Event('change', {bubbles: true}));
    await new Promise(r => setTimeout(r, 400));
  }
  return true;
})
"""


def viewer_idle_js():
    return ("(() => { const l = document.getElementById('loading');"
            " const busy = l && !l.hidden && l.offsetParent !== null && /Cargando|Loading|cargando/.test(l.textContent);"
            " const plots = document.querySelectorAll('.js-plotly-plot');"
            " return !busy && plots.length > 0; })()")


def capture_one(cdp, base, c, outdir, hide_zero=False):
    cdp.call("Emulation.setDeviceMetricsOverride", width=c.get("width", W), height=H, deviceScaleFactor=DPR, mobile=False)
    cdp.call("Page.navigate", url=f"{base}/{c['page']}")
    time.sleep(2)
    cdp.wait("document.readyState === 'complete'")
    cdp.wait(viewer_idle_js(), timeout=180)
    time.sleep(2)
    record = {}
    if "contrast" in c:
        opts = cdp.js("[...document.getElementById('contrast').options].map(o => [o.value, o.textContent])")
        pick = next((v for v, t in opts if c["contrast"] in v or c["contrast"] in t), None)
        if pick is None:
            raise RuntimeError(f"contrast {c['contrast']} not in {opts}")
        cdp.js(f"(async () => {{ await ({SET_STATE_JS})({json.dumps({'contrast': pick})}); return true; }})()")
        time.sleep(3)
        cdp.wait(viewer_idle_js(), timeout=180)
        record["contrast"] = dict(value=pick, label=dict(opts)[pick])
    if "netset" in c:
        opts = cdp.js("[...document.getElementById('set').options].map(o => [o.value, o.textContent])")
        pick = c["netset"] if c["netset"] in dict(opts) else None
        if pick is None:
            raise RuntimeError(f"set {c['netset']} not in {opts}")
        cdp.js(f"(async () => {{ await ({SET_STATE_JS})({json.dumps({'set': pick})}); return true; }})()")
        time.sleep(3)
        record["set"] = dict(value=pick, label=dict(opts)[pick])
    if "gene" in c:
        cdp.js(f"(() => {{ const g = document.getElementById('gene'); g.value = {json.dumps(c['gene'])};"
               " document.getElementById('apply').click(); return true; })()")
        time.sleep(3)
        cdp.wait(viewer_idle_js(), timeout=180)
        shown = cdp.js("(document.getElementById('gene-name')||{}).textContent || ''")
        if c["gene"] not in shown:
            raise RuntimeError(f"gene {c['gene']} not applied (gene-name='{shown}')")
        record["gene_panel"] = " ".join(cdp.js(
            "['gene-name','evidence','effect','fdr','multiplier','interval','cells']"
            ".map(id => (document.getElementById(id)||{}).textContent || '').join(' | ')").split())
    state = dict(c["state"])
    if hide_zero:
        state["hide-zero"] = True
    cdp.js(f"(async () => {{ await ({SET_STATE_JS})({json.dumps(state)}); return true; }})()")
    time.sleep(4)
    cdp.wait(viewer_idle_js(), timeout=180)
    time.sleep(3)
    # Crop: union of the main Plotly scenes (reference + scenario) or the network scene.
    sel = "section.plots" if c["crop"] == "scene" else "section.plots, #tract-legend"
    rect = cdp.js(f"""(() => {{
      const els = [...document.querySelectorAll({json.dumps(sel)})].filter(e => e.offsetParent !== null);
      if (!els.length) return null;
      els[0].scrollIntoView({{block: 'start'}});
      const rs = els.map(e => e.getBoundingClientRect());
      const x0 = Math.min(...rs.map(r => r.left)), y0 = Math.min(...rs.map(r => r.top));
      const x1 = Math.max(...rs.map(r => r.right)), y1 = Math.max(...rs.map(r => r.bottom));
      return {{x: x0 + window.scrollX, y: y0 + window.scrollY, width: x1 - x0, height: y1 - y0}};
    }})()""")
    if not rect or rect["width"] < 100:
        raise RuntimeError(f"crop element {sel} not found")
    time.sleep(1.5)
    # Legend of tracts (if present) is recorded as text, not cropped.
    record["tract_legend"] = " ".join((cdp.js("(document.getElementById('tract-legend')||{}).textContent || ''") or "").split())[:600]
    shot = cdp.call("Page.captureScreenshot", format="png", captureBeyondViewport=True,
                    clip=dict(x=rect["x"], y=rect["y"], width=rect["width"], height=rect["height"], scale=1))
    png = base64.b64decode(shot["data"])
    path = outdir / f"{c['name']}.png"
    path.write_bytes(png)
    errors = cdp.js("window.__captureErrors || []")
    # Cells drawn vs registered (atlas viewers only; the network viewer draws no cells).
    cells = cdp.js("""(() => { try {
      const box = document.getElementById('hide-zero');
      if (!box || typeof ATLAS_DATA === 'undefined' || typeof currentCounts === 'undefined' || !currentCounts) return null;
      const total = ATLAS_DATA.cell_count;
      let positive = 0; for (let i = 0; i < total; i++) if (currentCounts[i] > 0) positive++;
      const shown = Number(((document.getElementById('cells') || {}).textContent || '').replace(/[^0-9]/g, ''));
      return {hide_zero: box.checked, registered: total, positive: positive, zero: total - positive,
              shown: shown, hidden: total - shown};
    } catch (e) { return null; } })()""")
    if hide_zero and cells is not None and (not cells["hide_zero"] or cells["hidden"] != cells["zero"]):
        raise RuntimeError(f"hide-zero not applied in {c['name']}: {cells}")
    return dict(name=c["name"], file=str(path.relative_to(ROOT)), page=f"docs/{c['page']}",
                requested=dict((k, c[k]) for k in ("gene", "contrast", "netset") if k in c), state=state,
                cells=cells,
                nature=c["nature"], applied=record, css_px=[round(rect["width"]), round(rect["height"])],
                device_scale_factor=DPR, bytes=len(png), sha256=hashlib.sha256(png).hexdigest(),
                page_errors=errors)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", action="append", help="capture name substring (repeatable)")
    ap.add_argument("--out", default=str(OUT))
    ap.add_argument("--hide-zero", action="store_true",
                    help="hide measured zero-count cells in the atlas viewers (display only)")
    args = ap.parse_args()
    outdir = Path(args.out)
    if not outdir.is_absolute():
        outdir = ROOT / outdir
    outdir.mkdir(parents=True, exist_ok=True)
    port, dport = free_port(), free_port()
    server = subprocess.Popen([sys.executable, "-m", "http.server", str(port), "--bind", "127.0.0.1",
                               "--directory", str(DOCS)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    profile = tempfile.mkdtemp(prefix="report3d-")
    chrome = subprocess.Popen([CHROME, "--headless=new", f"--remote-debugging-port={dport}",
                               f"--user-data-dir={profile}", "--use-angle=swiftshader", "--enable-unsafe-swiftshader",
                               "--ignore-gpu-blocklist", "--enable-webgl", "--hide-scrollbars", "--mute-audio",
                               "--no-first-run", "--no-default-browser-check", f"--window-size={W},{H}", "about:blank"],
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    results = []
    try:
        for _ in range(60):
            try:
                tabs = json.load(urllib.request.urlopen(f"http://127.0.0.1:{dport}/json"))
                page = next(t for t in tabs if t["type"] == "page")
                break
            except Exception:
                time.sleep(0.5)
        cdp = CDP(page["webSocketDebuggerUrl"])
        cdp.call("Page.enable")
        cdp.call("Runtime.enable")
        cdp.call("Emulation.setDeviceMetricsOverride", width=W, height=H, deviceScaleFactor=DPR, mobile=False)
        cdp.call("Page.addScriptToEvaluateOnNewDocument", source=(
            "window.__captureErrors=[];window.addEventListener('error',e=>window.__captureErrors.push(String(e.message)));"
            "window.addEventListener('unhandledrejection',e=>window.__captureErrors.push(String(e.reason)));"))
        base = f"http://127.0.0.1:{port}"
        webgl = None
        for c in CAPTURES:
            if args.only and not any(o in c["name"] for o in args.only):
                continue
            print("capturing", c["name"], flush=True)
            r = capture_one(cdp, base, c, outdir, hide_zero=args.hide_zero)
            if webgl is None:
                webgl = cdp.js("(() => { const g = document.createElement('canvas').getContext('webgl');"
                               " if (!g) return null; const d = g.getExtension('WEBGL_debug_renderer_info');"
                               " return d ? g.getParameter(d.UNMASKED_RENDERER_WEBGL) : g.getParameter(g.RENDERER); })()")
            results.append(r)
            print("  ->", r["file"], r["css_px"], r["applied"].get("gene_panel", "")[:120], flush=True)
        version = cdp.call("Browser.getVersion")
    finally:
        chrome.terminate()
        server.terminate()
        shutil.rmtree(profile, ignore_errors=True)
    man_path = outdir / "captures_3d.json"
    old = json.loads(man_path.read_text()) if man_path.exists() and args.only else {"captures": []}
    keep = [x for x in old.get("captures", []) if x["name"] not in {r["name"] for r in results}]
    manifest = dict(created=time.strftime("%Y-%m-%dT%H:%M:%S%z"), browser=version.get("product"),
                    webgl_renderer=webgl, viewport=[W, H], device_scale_factor=DPR,
                    method="headless Chrome + DevTools protocol; local http.server over docs/",
                    hide_zero_cells=bool(args.hide_zero),
                    captures=sorted(keep + results, key=lambda x: x["name"]))
    man_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print("manifest:", man_path.relative_to(ROOT))


if __name__ == "__main__":
    main()
