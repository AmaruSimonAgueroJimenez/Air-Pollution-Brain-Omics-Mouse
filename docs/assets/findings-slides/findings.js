/* Findings deck runtime: notes drawer, citation tooltips, clickable workflow,
   lazily drawn Plotly charts and lazily loaded 3D viewers. Data: window.FINDINGS_DATA. */
(function () {
  "use strict";
  var D = window.FINDINGS_DATA || {};
  var hasPlotly = typeof window.Plotly !== "undefined";
  // Palette: divergent arms for direction (up red / down blue), validated categorical order for
  // series (blue, orange, aqua; never cycled), recessive grey grid. See findings.css.
  var C = { up: "#dc3c3d", down: "#1757ac", blue: "#257de0", orange: "#f47230", aqua: "#00b894", violet: "#6a4ce2",
            ink: "#191919", muted: "#666666", grey: "#c2c2c2", grid: "#e7e7e7", zero: "#8a8a8a", ns: "#d4d4d4" };
  var FONT = { family: "system-ui, -apple-system, Segoe UI, Helvetica Neue, Arial, sans-serif", size: 17, color: C.ink };
  var CONFIG = { displaylogo: false, responsive: false, modeBarButtonsToRemove: ["lasso2d", "select2d", "autoScale2d"], toImageButtonOptions: { format: "png", scale: 2 } };

  function el(tag, attrs, text) {
    var e = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    if (text != null) e.textContent = text;
    return e;
  }
  function svg(tag, attrs) {
    var e = document.createElementNS("http://www.w3.org/2000/svg", tag);
    Object.keys(attrs || {}).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    return e;
  }
  function current() {
    return window.Reveal && Reveal.getCurrentSlide ? Reveal.getCurrentSlide() : document.querySelector(".reveal .slides > section.present");
  }
  // Keys typed in controls must not move the deck.
  document.addEventListener("keydown", function (ev) {
    var t = ev.target;
    if (t && (t.tagName === "SELECT" || t.tagName === "INPUT")) ev.stopPropagation();
  }, true);

  /* ---------------------------------------------------------------- notes */
  var notesButton = el("button", { type: "button", "class": "defense-notes-toggle", "aria-expanded": "false", "aria-controls": "fx-notes" }, "Notas");
  var panel = el("section", { "class": "defense-notes", id: "fx-notes", role: "dialog", "aria-label": "Notas de la diapositiva actual", tabindex: "-1" });
  panel.hidden = true;
  var closeB = el("button", { type: "button", "class": "defense-notes-close" }, "Cerrar");
  var nh = el("h2"), nb = el("div");
  panel.append(closeB, nh, nb);
  document.body.append(notesButton, panel);
  function fillNotes() {
    var s = current(), h = s && s.querySelector("h1, h2"), n = s && s.querySelector("aside.notes");
    nh.textContent = h ? h.textContent : "Notas";
    nb.innerHTML = n ? n.innerHTML : "";
    if (!n) nb.textContent = "Esta diapositiva no tiene notas adicionales.";
  }
  function closeNotes() { panel.hidden = true; notesButton.setAttribute("aria-expanded", "false"); notesButton.focus(); }
  notesButton.addEventListener("click", function () {
    if (!panel.hidden) { closeNotes(); return; }
    fillNotes(); panel.hidden = false; notesButton.setAttribute("aria-expanded", "true"); panel.focus();
  });
  closeB.addEventListener("click", closeNotes);
  panel.addEventListener("keydown", function (e) { e.stopPropagation(); if (e.key === "Escape") { e.preventDefault(); closeNotes(); } });

  /* ---------------------------------------------------------------- citation tooltips */
  var tip = el("div", { "class": "fx-tooltip", role: "tooltip" }); tip.hidden = true; document.body.appendChild(tip);
  function showTip(a, x, y) {
    tip.textContent = a.getAttribute("data-full");
    tip.hidden = false;
    var w = tip.offsetWidth, h = tip.offsetHeight;
    var left = Math.min(Math.max(8, x - w / 2), window.innerWidth - w - 8);
    var top = y - h - 14; if (top < 8) top = y + 22;
    tip.style.left = left + "px"; tip.style.top = top + "px";
  }
  document.addEventListener("mouseover", function (e) {
    var a = e.target.closest && e.target.closest("a.cite");
    if (a) showTip(a, e.clientX, e.clientY);
  });
  document.addEventListener("mouseout", function (e) { if (e.target.closest && e.target.closest("a.cite")) tip.hidden = true; });
  document.addEventListener("focusin", function (e) {
    var a = e.target.closest && e.target.closest("a.cite");
    if (a) { var r = a.getBoundingClientRect(); showTip(a, r.left + r.width / 2, r.top); }
  });
  document.addEventListener("focusout", function () { tip.hidden = true; });
  document.addEventListener("click", function (e) {
    var a = e.target.closest && e.target.closest("a.cite");
    if (a && a.getAttribute("href") === "#") e.preventDefault();
  });

  /* ---------------------------------------------------------------- workflow */
  var KIND = { fuente: "#257de0", excluido: "#a3a3a3", referencia: "#6a4ce2", proceso: "#f2a600", modelo: "#f47230", integracion: "#00b894", producto: "#0e3d7e" };
  var KIND_ES = { fuente: "Fuente de exposición", excluido: "Descartado / sin datos", referencia: "Referencia no expuesta", proceso: "Procesamiento", modelo: "Modelo estadístico", integracion: "Integración inferida", producto: "Producto" };
  function drawWorkflow() {
    var host = document.getElementById("wf-diagram");
    if (!host || host.dataset.done || !D.workflow) return;
    host.dataset.done = "1";
    var W = 190, H = 48, OY = 26;
    var nodes = D.workflow, byId = {};
    nodes.forEach(function (n) { byId[n.id] = n; });
    var root = svg("svg", { viewBox: "0 0 1236 640", role: "group" });
    ["Fuentes", "Adquisición", "Procesamiento", "Inferencia", "Integración", "Productos"].forEach(function (t, i) {
      var tx = svg("text", { x: 8 + i * 206, y: 14, "class": "wf-lane" }); tx.textContent = t; root.appendChild(tx);
    });
    var lane = svg("text", { x: 8, y: 434 + OY - 8, "class": "wf-lane" }); lane.textContent = "Referencias no expuestas"; root.appendChild(lane);
    var gE = svg("g"), gN = svg("g"); root.append(gE, gN);
    var edges = [];
    nodes.forEach(function (n) {
      n.to.forEach(function (t) {
        var m = byId[t]; if (!m) return;
        var x1 = n.x + W, y1 = n.y + OY + H / 2, x2 = m.x, y2 = m.y + OY + H / 2, dx = Math.max(40, (x2 - x1) / 2);
        var p = svg("path", { d: "M" + x1 + "," + y1 + " C" + (x1 + dx) + "," + y1 + " " + (x2 - dx) + "," + y2 + " " + x2 + "," + y2, "class": "wf-edge", "marker-end": "url(#wf-arrow)" });
        p.dataset.from = n.id; p.dataset.to = t; gE.appendChild(p); edges.push(p);
      });
    });
    var defs = svg("defs"), mk = svg("marker", { id: "wf-arrow", viewBox: "0 0 10 10", refX: "9", refY: "5", markerWidth: "7", markerHeight: "7", orient: "auto-start-reverse" });
    mk.appendChild(svg("path", { d: "M0,0 L10,5 L0,10 z", fill: "#8a8a8a" })); defs.appendChild(mk); root.insertBefore(defs, root.firstChild);
    var gs = {};
    nodes.forEach(function (n) {
      var g = svg("g", { "class": "wf-node", tabindex: "0", role: "button", "aria-label": n.title + ": " + n.sub, transform: "translate(" + n.x + "," + (n.y + OY) + ")" });
      g.appendChild(svg("rect", { width: W, height: H, rx: 7, fill: n.kind === "excluido" ? "#f3f3f3" : "#ffffff", stroke: KIND[n.kind] }));
      g.appendChild(svg("rect", { width: 7, height: H, rx: 3, fill: KIND[n.kind], stroke: "none" }));
      var t1 = svg("text", { x: 15, y: 20, "font-size": n.title.length > 21 ? 12.5 : 14.5, "font-weight": 700, fill: "#191919" }); t1.textContent = n.title;
      var t2 = svg("text", { x: 15, y: 38, "font-size": n.sub.length > 28 ? 10.5 : 12, fill: "#555555" }); t2.textContent = n.sub;
      if (n.kind === "excluido") { t1.setAttribute("text-decoration", "line-through"); t1.setAttribute("fill", "#666666"); }
      g.append(t1, t2);
      g.addEventListener("click", function () { select(n.id); });
      g.addEventListener("keydown", function (e) { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); e.stopPropagation(); select(n.id); } });
      gN.appendChild(g); gs[n.id] = g;
    });
    host.appendChild(root);
    function closure(id, dir) {
      var seen = {}, stack = [id];
      while (stack.length) {
        var k = stack.pop();
        // The shared download node is shown but not traversed (unless it is the start),
        // so a source highlights only its own branch; logical "via" links carry the branch.
        if (k === "dl" && id !== "dl") continue;
        nodes.forEach(function (n) {
          var links = n.to.concat(n.via || []);
          var next = dir > 0 ? (n.id === k ? links : []) : (links.indexOf(k) >= 0 ? [n.id] : []);
          next.forEach(function (x) { if (!seen[x]) { seen[x] = 1; stack.push(x); } });
        });
      }
      return seen;
    }
    var panelEl = document.getElementById("wf-panel");
    function select(id) {
      var n = byId[id], up = closure(id, -1), down = closure(id, 1), on = Object.assign({}, up, down); on[id] = 1;
      root.classList.add("wf-dim");
      Object.keys(gs).forEach(function (k) { gs[k].classList.toggle("hl", !!on[k]); gs[k].classList.toggle("sel", k === id); });
      edges.forEach(function (p) { p.classList.toggle("hl", !!(on[p.dataset.from] && on[p.dataset.to])); });
      var html = '<div class="wf-kind" style="color:' + KIND[n.kind] + '">' + KIND_ES[n.kind] + "</div><h3>" + n.title + '</h3><div class="wf-sub">' + n.sub + "</div><dl>";
      n.rows.forEach(function (r) { html += "<dt>" + r[0] + "</dt><dd>" + r[1] + "</dd>"; });
      var ups = Object.keys(up).map(function (k) { return byId[k].title; }), downs = Object.keys(down).map(function (k) { return byId[k].title; });
      if (ups.length) html += "<dt>Proviene de</dt><dd>" + ups.join(" · ") + "</dd>";
      if (downs.length) html += "<dt>Alimenta a</dt><dd>" + downs.join(" · ") + "</dd>";
      html += '</dl><p style="margin-top:14px"><button type="button" class="wf-reset" style="font-size:15px">Quitar selección</button></p>';
      panelEl.innerHTML = html;
      panelEl.scrollTop = 0;
      panelEl.querySelector(".wf-reset").addEventListener("click", function () {
        root.classList.remove("wf-dim");
        Object.keys(gs).forEach(function (k) { gs[k].classList.remove("hl", "sel"); });
        edges.forEach(function (p) { p.classList.remove("hl"); });
        gs[id].focus();
      });
    }
  }

  /* ---------------------------------------------------------------- charts */
  function base(extra) {
    var l = { font: FONT, paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "#ffffff", margin: { l: 70, r: 24, t: 30, b: 60 }, hoverlabel: { font: { family: FONT.family, size: 14 } }, barcornerradius: 4, bargap: 0.25,
      xaxis: { gridcolor: C.grid, linecolor: C.grey, zerolinecolor: C.zero }, yaxis: { gridcolor: C.grid, linecolor: C.grey, zerolinecolor: C.zero } };
    Object.keys(extra || {}).forEach(function (k) { l[k] = extra[k]; });
    return l;
  }
  function plot(id, traces, layout) {
    var div = document.getElementById(id);
    if (!div || !hasPlotly) { if (div && !hasPlotly) div.textContent = "Plotly no está disponible."; return; }
    var h = parseInt(div.style.height, 10) || 500;
    layout.height = h; layout.width = div.clientWidth || undefined;
    Plotly.newPlot(div, traces, layout, CONFIG);
  }
  var CHARTS = {
    "plot-overview": function () {
      var o = D.overview.slice().reverse(), lab = o.map(function (r) { return r.l; });
      var hov = o.map(function (r) { return r.l + "<br>n: " + r.n + "<br>↑ " + r.up + " · ↓ " + r.down + " · total " + (r.up + r.down); });
      plot("plot-overview", [
        { type: "bar", orientation: "h", y: lab, x: o.map(function (r) { return r.up; }), name: "↑ en expuestos", marker: { color: C.up, line: { color: "#fff", width: 2 } }, hovertext: hov, hoverinfo: "text" },
        { type: "bar", orientation: "h", y: lab, x: o.map(function (r) { return r.down; }), name: "↓ en expuestos", marker: { color: C.down, line: { color: "#fff", width: 2 } }, hovertext: hov, hoverinfo: "text" }
      ], base({ barmode: "stack", margin: { l: 300, r: 30, t: 40, b: 60 }, xaxis: { title: { text: "genes / miRNA con FDR < 0,05" }, gridcolor: C.grid },
        legend: { orientation: "h", x: .5, xanchor: "center", y: 1.08 },
        updatemenus: [{ type: "buttons", direction: "right", x: 1, xanchor: "right", y: -0.12, buttons: [
          { label: "Escala lineal", method: "relayout", args: [{ "xaxis.type": "linear" }] },
          { label: "Escala log", method: "relayout", args: [{ "xaxis.type": "log" }] }] }] }));
    },
    "plot-volcano": function () {
      var sel = document.getElementById("volcano-select"), inp = document.getElementById("volcano-gene"), info = document.getElementById("volcano-info");
      if (!sel.options.length) {
        Object.keys(D.volcano).forEach(function (k) { var o = el("option", { value: k }, D.volcano[k].label); sel.appendChild(o); });
        sel.value = "ACA";
        sel.addEventListener("change", draw);
        inp.addEventListener("input", draw);
      }
      function draw() {
        var v = D.volcano[sel.value], q = (inp.value || "").trim().toLowerCase();
        var ns = { x: [], y: [], t: [] }, s = { x: [], y: [], t: [] }, hit = { x: [], y: [], t: [] };
        for (var i = 0; i < v.g.length; i++) {
          var tgt = v.s[i] ? s : ns, txt = "<b>" + v.g[i] + "</b><br>efecto: " + v.x[i] + "<br>−log10 p: " + v.y[i] + "<br>q (FDR): " + v.q[i];
          tgt.x.push(v.x[i]); tgt.y.push(v.y[i]); tgt.t.push(txt);
          if (q && v.g[i].toLowerCase() === q) { hit.x.push(v.x[i]); hit.y.push(v.y[i]); hit.t.push(v.g[i]); }
        }
        var traces = [
          { type: "scattergl", mode: "markers", x: ns.x, y: ns.y, text: ns.t, hoverinfo: "text", name: "FDR ≥ 0,05", marker: { color: C.ns, size: 5 } },
          { type: "scattergl", mode: "markers", x: s.x, y: s.y, text: s.t, hoverinfo: "text", name: "FDR < 0,05", marker: { color: s.x.map(function (x) { return x > 0 ? C.up : C.down; }), size: 8, opacity: .85 } }
        ];
        if (hit.x.length) traces.push({ type: "scatter", mode: "markers+text", x: hit.x, y: hit.y, text: hit.t, textposition: "top center", textfont: { size: 18, color: C.ink }, hoverinfo: "skip", name: "búsqueda", marker: { color: "rgba(0,0,0,0)", size: 20, line: { color: C.ink, width: 2.5 } } });
        info.textContent = v.n_sig + " significativos de " + v.n_total.toLocaleString("es") + " evaluados · " + v.n_shown.toLocaleString("es") + " puntos mostrados" + (v.n_zero ? " · " + v.n_zero.toLocaleString("es") + " sin conteo medido excluidos del gráfico" : "") + (q ? (hit.x.length ? " · «" + inp.value + "» encontrado" : " · «" + inp.value + "» no está entre los puntos mostrados") : "");
        plot("plot-volcano", traces, base({ xaxis: { title: { text: v.xlab }, zeroline: true, zerolinecolor: C.zero, gridcolor: C.grid }, yaxis: { title: { text: "−log10 p" }, gridcolor: C.grid }, legend: { orientation: "h", x: 1, xanchor: "right", y: 1.06 } }));
      }
      draw();
    },
    "plot-hy": function () {
      var f = D.forest;
      plot("plot-hy", [{ type: "scatter", mode: "markers", y: f.g, x: f.x, error_x: { type: "data", symmetric: false, array: f.hi.map(function (h, i) { return h - f.x[i]; }), arrayminus: f.x.map(function (x, i) { return x - f.lo[i]; }), color: C.muted, thickness: 1.6 },
        marker: { size: 12, color: f.x.map(function (x) { return x > 0 ? C.up : C.down; }) },
        text: f.g.map(function (g, i) { return "<b>" + g + "</b><br>log2FC " + f.x[i] + " [" + f.lo[i] + ", " + f.hi[i] + "]<br>q = " + f.q[i]; }), hoverinfo: "text" }],
        base({ margin: { l: 140, r: 20, t: 20, b: 60 }, xaxis: { title: { text: "log2FC PM vs FA (IC 95 % puntual)" }, zeroline: true, zerolinecolor: C.zero, gridcolor: C.grid }, showlegend: false }));
    },
    "plot-aca": function () {
      var f = D.aca_top;
      plot("plot-aca", [{ type: "scatter", mode: "markers", y: f.g, x: f.x, error_x: { type: "data", symmetric: false, array: f.hi.map(function (h, i) { return h - f.x[i]; }), arrayminus: f.x.map(function (x, i) { return x - f.lo[i]; }), color: C.muted, thickness: 1.6 },
        marker: { size: 11, color: f.x.map(function (x) { return x > 0 ? C.up : C.down; }) },
        text: f.g.map(function (g, i) { return "<b>" + g + "</b><br>log2FC " + f.x[i] + " [" + f.lo[i] + ", " + f.hi[i] + "]<br>q = " + f.q[i]; }), hoverinfo: "text" }],
        base({ margin: { l: 110, r: 20, t: 10, b: 50 }, xaxis: { title: { text: "log2FC PM vs PBS" }, zeroline: true, zerolinecolor: C.zero, gridcolor: C.grid }, showlegend: false }));
    },
    "plot-repro": function () {
      var r = D.repro;
      plot("plot-repro", [
        { type: "bar", x: r.contrasts, y: r.paper, name: "Publicado", marker: { color: C.orange }, text: r.paper, textposition: "outside" },
        { type: "bar", x: r.contrasts, y: r.refit, name: "Reajuste", marker: { color: C.blue }, text: r.refit, textposition: "outside" }
      ], base({ barmode: "group", yaxis: { title: { text: "genes FDR < 0,05 vs PBS" }, gridcolor: C.grid, range: [0, 1450] }, legend: { orientation: "h", x: .5, xanchor: "center", y: 1.1 } }));
    },
    "plot-ozone": function () {
      var o = D.ozone;
      plot("plot-ozone", [
        { type: "bar", x: o.labels, y: o.up, name: "↑ con O₃", marker: { color: C.up, line: { color: "#fff", width: 2 } } },
        { type: "bar", x: o.labels, y: o.down, name: "↓ con O₃", marker: { color: C.down, line: { color: "#fff", width: 2 } } }
      ], base({ barmode: "stack", yaxis: { title: { text: "genes FDR < 0,05" }, gridcolor: C.grid }, legend: { orientation: "h", x: .5, xanchor: "center", y: 1.1 } }));
    },
    "plot-ryr3": function () {
      var r = D.ryr3, order = ["M3_E3", "M3_E4", "M17_E3", "M17_E4"], lab = { M3_E3: "3 m · APOE3", M3_E4: "3 m · APOE4", M17_E3: "17 m · APOE3", M17_E4: "17 m · APOE4" };
      var traces = [], shapes = [];
      ["FA", "O3"].forEach(function (ex, j) {
        var xs = [], ys = [], tx = [];
        r.y.forEach(function (y, i) {
          if (r.exposure[i] !== ex) return;
          var k = order.indexOf(r.age[i] + "_" + r.genotype[i]);
          var jit = ((i * 37) % 7 - 3) * 0.025;
          xs.push(k + (j ? 0.18 : -0.18) + jit); ys.push(y); tx.push(r.sample[i] + " · " + lab[order[k]] + " · " + (ex === "O3" ? "O₃" : "aire filtrado") + "<br>log2(1+conteo) = " + y);
        });
        traces.push({ type: "scatter", mode: "markers", x: xs, y: ys, text: tx, hoverinfo: "text", name: ex === "O3" ? "O₃" : "Aire filtrado", marker: { size: 13, color: ex === "O3" ? C.orange : C.blue, line: { color: "#fff", width: 1 } } });
        order.forEach(function (g, k) {
          var v = r.y.filter(function (y, i) { return r.exposure[i] === ex && r.age[i] + "_" + r.genotype[i] === g; });
          var m = v.reduce(function (a, b) { return a + b; }, 0) / v.length, x0 = k + (j ? 0.18 : -0.18);
          shapes.push({ type: "line", x0: x0 - .13, x1: x0 + .13, y0: m, y1: m, line: { color: ex === "O3" ? C.orange : C.blue, width: 3 } });
        });
      });
      plot("plot-ryr3", traces, base({ shapes: shapes, xaxis: { tickvals: [0, 1, 2, 3], ticktext: order.map(function (g) { return lab[g]; }), range: [-.6, 3.6] }, yaxis: { title: { text: "Ryr3 · log2(1 + conteo normalizado)" }, gridcolor: C.grid }, legend: { orientation: "h", x: .5, xanchor: "center", y: 1.08 } }));
    },
    "plot-mob": function () {
      var m = D.mob, cats = [["ambas", C.blue], ["solo 3 mg/kg", C.aqua], ["solo 10 mg/kg", C.orange]];
      plot("plot-mob", cats.map(function (c) {
        var idx = m.c.map(function (v, i) { return v === c[0] ? i : -1; }).filter(function (i) { return i >= 0; });
        return { type: "scatter", mode: "markers", name: "FDR < 0,05 en " + c[0].replace("solo ", "sólo "), x: idx.map(function (i) { return m.x[i]; }), y: idx.map(function (i) { return m.y[i]; }),
          text: idx.map(function (i) { return "<b>" + m.g[i] + "</b><br>3 mg/kg: " + m.x[i] + "<br>10 mg/kg: " + m.y[i]; }), hoverinfo: "text", marker: { size: c[0] === "ambas" ? 12 : 8, color: c[1], opacity: .8 } };
      }), base({ xaxis: { title: { text: "log2FC 3 mg/kg (lote 1)" }, zeroline: true, zerolinecolor: C.zero, gridcolor: C.grid }, yaxis: { title: { text: "log2FC 10 mg/kg (lote 2)" }, zeroline: true, zerolinecolor: C.zero, gridcolor: C.grid }, legend: { orientation: "h", x: .5, xanchor: "center", y: 1.1 } }));
    },
    "plot-network": function () {
      var n = D.network;
      plot("plot-network", [
        { type: "scatter", mode: "markers", name: "Nula (media ± 1,96 DE)", y: n.label, x: n.mu, error_x: { type: "data", array: n.sd.map(function (s) { return 1.96 * s; }), color: C.grey, thickness: 6, width: 0 }, marker: { color: C.muted, size: 9 }, hoverinfo: "skip" },
        { type: "scatter", mode: "markers", name: "Observado", y: n.label, x: n.obs, marker: { color: C.orange, size: 16, symbol: "diamond", line: { color: "#fff", width: 1 } }, text: n.label.map(function (l, i) { return l + "<br>observado " + n.obs[i] + "<br>p permutación = " + n.p[i]; }), hoverinfo: "text" }
      ], base({ margin: { l: 230, r: 20, t: 30, b: 60 }, xaxis: { title: { text: "vulnerabilidad ponderada (unidades z)" }, zeroline: true, zerolinecolor: C.zero, gridcolor: C.grid }, legend: { orientation: "h", x: .5, xanchor: "center", y: 1.1 } }));
    },
    "plot-bayes": function () {
      var B = D.bayes, sel = document.getElementById("bayes-select");
      if (!sel.options.length) {
        B.order.forEach(function (k) { sel.appendChild(el("option", { value: k }, B.labels[k])); });
        sel.value = "ACA|primary";
        sel.addEventListener("change", draw);
      }
      function draw() {
        var g = B.genes[sel.value], sig = { x: [], y: [], lo: [], hi: [], t: [] }, ns = { x: [], y: [], lo: [], hi: [], t: [] };
        for (var i = 0; i < g.g.length; i++) {
          var tgt = g.q[i] !== null && g.q[i] < 0.05 ? sig : ns;
          tgt.x.push(g.b[i]); tgt.y.push(g.e[i]); tgt.lo.push(g.e[i] - g.lo[i]); tgt.hi.push(g.hi[i] - g.e[i]);
          tgt.t.push("<b>" + g.g[i] + "</b><br>log2FC MLE " + g.b[i] + "<br>E[η] " + g.e[i] + " [" + g.lo[i] + ", " + g.hi[i] + "]<br>q = " + g.q[i]);
        }
        var lim = Math.max.apply(null, g.b.map(Math.abs).concat(g.hi.map(Math.abs), g.lo.map(Math.abs))) * 1.05;
        plot("plot-bayes", [
          { type: "scattergl", mode: "markers", name: "FDR ≥ 0,05", x: ns.x, y: ns.y, text: ns.t, hoverinfo: "text", marker: { color: C.ns, size: 6 } },
          { type: "scatter", mode: "markers", name: "FDR < 0,05", x: sig.x, y: sig.y, text: sig.t, hoverinfo: "text",
            error_y: { type: "data", symmetric: false, array: sig.hi, arrayminus: sig.lo, color: C.grey, thickness: 1.2, width: 0 },
            marker: { size: 10, color: sig.y.map(function (v) { return v > 0 ? C.up : C.down; }), line: { color: "#fff", width: 1 } } },
          { type: "scatter", mode: "lines", name: "determinista (δ = β̂)", x: [-lim, lim], y: [-lim, lim], line: { color: C.muted, dash: "dash", width: 1.5 }, hoverinfo: "skip" }
        ], base({ xaxis: { title: { text: "log2FC MLE (β̂)" }, range: [-lim, lim], gridcolor: C.grid, zerolinecolor: C.zero },
                  yaxis: { title: { text: "media posterior de η" }, range: [-lim, lim], gridcolor: C.grid, zerolinecolor: C.zero },
                  legend: { orientation: "h", x: 0, y: 1.08 } }));
      }
      draw();
    },
    "plot-bayes-cov": function () {
      var B = D.bayes, lab = B.order.map(function (k) { return B.labels[k]; });
      plot("plot-bayes-cov", [
        { type: "bar", orientation: "h", name: "bayesiano · datos según el modelo", y: lab, x: B.cov.well_specified, marker: { color: C.blue }, hovertemplate: "%{y}<br>cobertura %{x:.3f}<extra></extra>" },
        { type: "bar", orientation: "h", name: "bayesiano · efecto en un solo tipo", y: lab, x: B.cov.sparse_type_specific, marker: { color: C.orange }, hovertemplate: "%{y}<br>cobertura %{x:.3f}<extra></extra>" },
        { type: "bar", orientation: "h", name: "determinista β̂ ± 1,96 s · datos según el modelo", y: lab, x: B.cov_det.well_specified, marker: { color: C.grey }, hovertemplate: "%{y}<br>cobertura %{x:.3f}<extra></extra>" }
      ], base({ barmode: "group", margin: { l: 260, r: 24, t: 120, b: 60 }, yaxis: { autorange: "reversed", gridcolor: C.grid },
                xaxis: { title: { text: "cobertura del IC 95 % de δ" }, range: [0, 1.02], gridcolor: C.grid },
                shapes: [{ type: "line", x0: .95, x1: .95, y0: -0.5, y1: lab.length - 0.5, line: { color: C.ink, dash: "dot", width: 1.5 } }],
                legend: { orientation: "h", x: 0, y: 1.25 } }));
    },
    "plot-gse292770": function () {
      var q = D.gse292770;
      plot("plot-gse292770", [{ type: "bar", x: q.sample, y: q.f, marker: { color: q.sample.map(function (s) { return /^PM/.test(s) ? C.orange : C.blue; }) }, text: q.f.map(function (f) { return f.toFixed(2).replace(".", ","); }), textposition: "outside", hovertemplate: "%{x}<br>fracción asignada %{y}<extra></extra>" }],
        base({ margin: { l: 70, r: 10, t: 20, b: 110 }, yaxis: { title: { text: "fracción de lecturas asignadas a genes" }, range: [0, .85], gridcolor: C.grid }, xaxis: { tickangle: -45 }, showlegend: false }));
    }
  };

  /* ---------------------------------------------------------------- viewers */
  function viewerSlide(slide, active) {
    var frame = slide.querySelector(".vw-frame"); if (!frame) return;
    var status = slide.querySelector(".vw-status"), open = slide.querySelector(".vw-open");
    if (!slide.dataset.vwBound) {
      slide.dataset.vwBound = "1";
      slide.querySelectorAll(".vw-tabs [role=tab]").forEach(function (b) {
        b.addEventListener("click", function () {
          slide.querySelectorAll(".vw-tabs [role=tab]").forEach(function (o) { o.setAttribute("aria-selected", o === b ? "true" : "false"); });
          frame.dataset.viewerSrc = b.dataset.viewer; status.hidden = false; status.textContent = "Cargando visor…";
          frame.src = b.dataset.viewer; open.href = b.dataset.viewer;
        });
      });
      frame.addEventListener("load", function () { if (frame.getAttribute("src") && frame.getAttribute("src") !== "about:blank") status.hidden = true; });
      slide.querySelector(".vw-full").addEventListener("click", function () {
        var st = slide.querySelector(".vw-stage");
        if (st.requestFullscreen) st.requestFullscreen(); else if (st.webkitRequestFullscreen) st.webkitRequestFullscreen();
      });
    }
    open.href = frame.dataset.viewerSrc;
    if (active && (!frame.getAttribute("src") || frame.getAttribute("src") === "about:blank")) { status.hidden = false; status.textContent = "Cargando visor…"; frame.src = frame.dataset.viewerSrc; }
    if (!active && frame.getAttribute("src") && frame.getAttribute("src") !== "about:blank") frame.src = "about:blank";
  }

  /* ---------------------------------------------------------------- slide sync */
  function sync() {
    var s = current(); if (!s) return;
    document.body.dataset.defenseDark = s.classList.contains("section-slide") || s.id === "title-slide" ? "true" : "false";
    if (s.id === "workflow") drawWorkflow();
    s.querySelectorAll(".fx-plot").forEach(function (div) {
      if (div.dataset.done || !CHARTS[div.id]) return;
      div.dataset.done = "1";
      try { CHARTS[div.id](); } catch (err) { div.textContent = "Error al dibujar el gráfico: " + err.message; console.error(err); }
    });
    document.querySelectorAll(".reveal .slides > section").forEach(function (sec) { if (sec.querySelector(".vw-frame")) viewerSlide(sec, sec === s); });
    if (!panel.hidden) fillNotes();
    tip.hidden = true;
  }
  function bind() {
    if (window.Reveal && Reveal.on) { Reveal.on("ready", sync); Reveal.on("slidechanged", sync); }
    sync();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", bind, { once: true }); else bind();
}());
