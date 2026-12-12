/* The cutting room. Plain JS, no libraries. Data: window.PLANTS from plants.js. */
(function () {
  "use strict";

  var PLANTS = window.PLANTS;
  var COL = {
    ink: "#f1ebe1", muted: "#b8ab98", soil: "#1e1915", soil2: "#28211b", soil3: "#342b23",
    ww: "#4fb3cf", dr: "#f2ad00", pot: "#c0603d", potDark: "#8f4229", stem: "#8a6a48",
    leaf: "#7fb043", leaf2: "#94c255", leafDark: "#4f7a2a", dead: "#7d756a", lit: "#a9d158"
  };
  var FONT = "'Public Sans', 'Segoe UI', Helvetica, Arial, sans-serif";
  var POPS = {
    BR: "Blue River, AZ", IC: "Indian Creek, UT", JC: "Jack's Canyon, AZ",
    LC: "Little Colorado River, AZ", OC: "Oak Creek, AZ", SF: "San Francisco River, NM"
  };
  var reduceMotion = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  /* ---------- helpers ---------- */
  function hashStr(s) {
    var h = 2166136261;
    for (var i = 0; i < s.length; i++) { h ^= s.charCodeAt(i); h = Math.imul(h, 16777619); }
    return h >>> 0;
  }
  function rng(seed) {
    var a = seed >>> 0;
    return function () {
      a = (a + 0x6d2b79f5) >>> 0;
      var t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function shuffle(arr, r) {
    for (var i = arr.length - 1; i > 0; i--) {
      var j = Math.floor(r() * (i + 1)); var t = arr[i]; arr[i] = arr[j]; arr[j] = t;
    }
    return arr;
  }
  function clamp(x, a, b) { return Math.max(a, Math.min(b, x)); }
  function ease(x) { x = clamp(x, 0, 1); return x < .5 ? 2 * x * x : 1 - Math.pow(-2 * x + 2, 2) / 2; }
  function fmtG(g) { return g < 0.01 ? g.toFixed(3) : g.toFixed(2); }
  function pct(a, b) { return b ? Math.round(100 * a / b) : 0; }
  function mix(c1, c2, k) {
    var a = parseInt(c1.slice(1), 16), b = parseInt(c2.slice(1), 16);
    var r = Math.round(((a >> 16) & 255) * (1 - k) + ((b >> 16) & 255) * k);
    var g = Math.round(((a >> 8) & 255) * (1 - k) + ((b >> 8) & 255) * k);
    var bl = Math.round((a & 255) * (1 - k) + (b & 255) * k);
    return "rgb(" + r + "," + g + "," + bl + ")";
  }
  var NS = "http://www.w3.org/2000/svg";
  function el(name, attrs, parent) {
    var e = document.createElementNS(NS, name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function clear(node) { while (node.firstChild) node.removeChild(node.firstChild); }

  PLANTS.forEach(function (p, i) {
    p.i = i;
    p.seed = hashStr(p.id);
    var r = rng(p.seed);
    p.r1 = r(); p.r2 = r(); p.r3 = r();
    p.weighed = p.stem !== undefined;
    p.leafless = p.alive === 1 && p.weighed && !(p.leaf > 0);
    p.x = null; p.y = null;
  });

  /* =====================================================================
     1. THE BENCH
     ===================================================================== */
  var canvas = document.getElementById("benchCanvas");
  var ctx = canvas.getContext("2d");
  var wrap = document.getElementById("benchWrap");
  var tag = document.getElementById("tag");
  var tallyEl = document.getElementById("tally");

  var state = {
    sort: "ancestry",
    lit: { "Narrowleaf": 1, "Backcross narrowleaf": 1, "F1 hybrid": 1, "Backcross Fremont": 1, "Fremont": 1 },
    t: 0, playing: false, start: 0, pinned: null, hover: null
  };
  var L = {};
  var CW = 14, CH = 62, HEAD = 30, FOOT = 26, GAP = 16, PAD = 10;

  function sorter(mode) {
    var treeF = {};
    PLANTS.forEach(function (p) { treeF[p.tree] = p.f; });
    return function (a, b) {
      if (mode === "fate" && a.alive !== b.alive) return b.alive - a.alive;
      if (mode === "growth") {
        var ga = a.weighed ? a.stem : (a.alive ? -1 : -2);
        var gb = b.weighed ? b.stem : (b.alive ? -1 : -2);
        if (ga !== gb) return gb - ga;
      }
      if (mode === "tree") {
        if (treeF[a.tree] !== treeF[b.tree]) return treeF[a.tree] - treeF[b.tree];
        if (a.tree !== b.tree) return a.tree < b.tree ? -1 : 1;
        return a.alive !== b.alive ? b.alive - a.alive : (a.id < b.id ? -1 : 1);
      }
      if (a.f !== b.f) return a.f - b.f;
      if (a.tree !== b.tree) return a.tree < b.tree ? -1 : 1;
      return a.id < b.id ? -1 : 1;
    };
  }

  function layout() {
    var W = wrap.clientWidth;
    CW = W < 600 ? 11 : 14;
    CH = W < 600 ? 54 : 62;
    var cols = Math.max(10, Math.floor((W - 2 * PAD) / CW));
    var benches = [
      { dry: false, name: "Well-watered bench, every other day", edge: COL.ww },
      { dry: true, name: "Drought bench, every fourth day", edge: COL.dr }
    ];
    var y = 0;
    var cmp = sorter(state.sort);
    benches.forEach(function (b) {
      b.plants = PLANTS.filter(function (p) { return p.dry === b.dry; }).sort(cmp);
      b.rows = Math.ceil(b.plants.length / cols);
      b.cols = Math.ceil(b.plants.length / b.rows);
      b.top = y;
      b.gridTop = y + HEAD;
      b.height = HEAD + b.rows * CH + FOOT;
      b.left = PAD + Math.floor(((W - 2 * PAD) - b.cols * CW) / 2);
      b.plants.forEach(function (p, k) {
        var c = Math.floor(k / b.rows), r = k % b.rows;
        p.col = c;
        p.tx = b.left + c * CW + CW / 2;
        p.ty = b.gridTop + (r + 1) * CH - 4;
        if (p.x === null) { p.x = p.tx; p.y = p.ty; }
      });
      y += b.height + GAP;
    });
    L = { W: W, H: y - GAP, benches: benches };
    var dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(L.H * dpr);
    canvas.style.height = L.H + "px";
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  }

  function drawLeaf(x, y, size, side, f, color, alpha) {
    // narrowleaf leaves are long and thin, Fremont leaves broad: width follows ancestry
    var w = size * (0.28 + 0.62 * f / 100);
    ctx.save();
    ctx.globalAlpha = alpha;
    ctx.translate(x, y);
    ctx.rotate(side * (0.9 + 0.25 * (f / 100)));
    ctx.beginPath();
    ctx.moveTo(0, 0);
    ctx.quadraticCurveTo(w, -size * 0.45, 0, -size);
    ctx.quadraticCurveTo(-w, -size * 0.45, 0, 0);
    ctx.fillStyle = color;
    ctx.fill();
    ctx.restore();
  }

  function drawPlant(p, t, dim) {
    var x = p.x, y = p.y;
    var a = dim ? 0.14 : 1;
    var potW = CW * 0.78, potH = 8;
    ctx.globalAlpha = a;
    // flat shadow, light from the upper left
    ctx.fillStyle = "rgba(0,0,0,.35)";
    ctx.beginPath();
    ctx.ellipse(x + 2.5, y + 0.5, potW / 2 + 1, 1.8, 0, 0, Math.PI * 2);
    ctx.fill();
    ctx.fillStyle = COL.pot;
    ctx.beginPath();
    ctx.moveTo(x - potW / 2, y - potH);
    ctx.lineTo(x + potW / 2, y - potH);
    ctx.lineTo(x + potW / 2 - 1.5, y);
    ctx.lineTo(x - potW / 2 + 1.5, y);
    ctx.closePath();
    ctx.fill();
    ctx.fillStyle = COL.potDark;
    ctx.fillRect(x + 0.5, y - potH, potW / 2 - 1, potH);
    ctx.fillStyle = "#d9825e";
    ctx.fillRect(x - potW / 2 - 0.5, y - potH - 1.5, potW + 1, 2);

    var base = y - potH - 1;
    var stub = 8 + (p.h0 - 10) * 0.55;
    var grow = ease(t / 0.75);
    var die = p.alive ? 0 : ease((t - 0.55) / 0.4);

    var newLen;
    if (p.weighed) newLen = 2 + 24 * clamp((Math.log10(p.stem) + 3) / 3, 0, 1);
    else if (p.alive) newLen = 9;
    else newLen = 3 + 6 * p.r1;
    newLen *= grow;

    var ang = die * (1.15 + 0.35 * p.r2) * (p.r3 < 0.5 ? -1 : 1);
    ctx.save();
    ctx.translate(x, base);
    ctx.rotate(ang);
    ctx.lineCap = "round";
    ctx.strokeStyle = die > 0 ? mix(COL.stem, COL.dead, die) : COL.stem;
    ctx.lineWidth = 2.4;
    ctx.beginPath(); ctx.moveTo(0, 0); ctx.lineTo(0, -stub); ctx.stroke();
    if (newLen > 0.3) {
      ctx.strokeStyle = die > 0 ? mix(COL.leaf, COL.dead, die) : (p.alive && !p.weighed ? "#9fb98a" : COL.leaf);
      ctx.lineWidth = 1.4;
      ctx.beginPath(); ctx.moveTo(0, -stub); ctx.lineTo(0, -stub - newLen); ctx.stroke();
    }
    var nLeaf;
    if (p.alive && p.weighed) nLeaf = p.leaf > 0 ? clamp(Math.ceil(p.leaf * 2.2), 1, 9) : 0;
    else nLeaf = 2;
    var shown = Math.floor(nLeaf * clamp(grow * 1.2, 0, 1) + 0.0001);
    var leafAlpha = (1 - die) * a;
    if (dim) leafAlpha = Math.min(leafAlpha, 0.14);
    for (var k = 0; k < shown; k++) {
      var frac = (k + 1) / (nLeaf + 1);
      var ly = -stub - newLen * frac - (newLen < 4 ? 2 : 0);
      var side = k % 2 === 0 ? 1 : -1;
      var size = (CW < 12 ? 5 : 6.5) * (0.8 + 0.4 * ((k * 37 + p.seed) % 7) / 7);
      var col = p.alive && !p.weighed ? "#a9bf95" : (k % 3 === 0 ? COL.leaf : COL.leaf2);
      if (leafAlpha > 0.02) drawLeaf(0, ly, size, side, p.f, col, leafAlpha);
    }
    ctx.restore();
    ctx.globalAlpha = 1;

    if (p === state.pinned || p === state.hover) {
      ctx.strokeStyle = COL.lit;
      ctx.lineWidth = 2;
      ctx.strokeRect(x - CW / 2 + 1, y - CH + 6, CW - 2, CH - 3);
    }
  }

  function drawBench() {
    ctx.clearRect(0, 0, L.W, L.H);
    var moving = false;
    L.benches.forEach(function (b) {
      ctx.fillStyle = COL.soil2;
      ctx.fillRect(0, b.top, L.W, b.height);
      ctx.fillStyle = b.edge;
      ctx.fillRect(0, b.top, L.W, HEAD - 8);
      ctx.fillStyle = "#14110e";
      ctx.font = "700 13px " + FONT;
      ctx.textBaseline = "middle";
      ctx.textAlign = "left";
      ctx.fillText(b.name, PAD + 4, b.top + (HEAD - 8) / 2 + 1);
      ctx.fillStyle = "rgba(255,255,255,.07)";
      for (var r = 1; r <= b.rows; r++) {
        ctx.fillRect(b.left - 6, b.gridTop + r * CH - 3.5, b.cols * CW + 12, 3);
      }
      drawRuler(b);
    });
    PLANTS.forEach(function (p) {
      var dx = p.tx - p.x, dy = p.ty - p.y;
      if (Math.abs(dx) > 0.3 || Math.abs(dy) > 0.3) {
        var k = reduceMotion ? 1 : 0.16;
        p.x += dx * k; p.y += dy * k; moving = true;
      } else { p.x = p.tx; p.y = p.ty; }
      drawPlant(p, state.t, !state.lit[p.cls]);
    });
    return moving;
  }

  function drawRuler(b) {
    var y = b.gridTop + b.rows * CH + 4;
    ctx.font = "600 12px " + FONT;
    ctx.textBaseline = "top";
    var right = b.left + b.cols * CW;
    var ends = { fate: ["Alive in October", "Dead"], growth: ["Most new stem", "Least, unweighed, dead"] };
    if (state.sort === "ancestry" || state.sort === "tree") {
      var colsF = {};
      b.plants.forEach(function (p) { (colsF[p.col] = colsF[p.col] || []).push(p.f); });
      Object.keys(colsF).forEach(function (c) {
        var arr = colsF[c], m = arr.reduce(function (s, v) { return s + v; }, 0) / arr.length;
        ctx.fillStyle = mix("#4a3f34", "#f1ebe1", m / 100);
        ctx.fillRect(b.left + c * CW, y, CW, 5);
      });
      ends.ancestry = ends.tree = ["Narrowleaf end", "Fremont end"];
      y += 7;
    }
    ctx.fillStyle = COL.muted;
    ctx.textAlign = "left";
    ctx.fillText(ends[state.sort][0], b.left, y + 2);
    ctx.textAlign = "right";
    ctx.fillText(ends[state.sort][1], right, y + 2);
    ctx.textAlign = "left";
  }

  var running = false;
  function frame(now) {
    if (state.playing) {
      state.t = clamp((now - state.start) / 3800, 0, 1);
      if (state.t >= 1) state.playing = false;
    }
    var moving = drawBench();
    if (state.playing || moving) requestAnimationFrame(frame);
    else running = false;
  }
  function kick() { if (!running) { running = true; requestAnimationFrame(frame); } }
  function play() {
    if (reduceMotion) { state.t = 1; kick(); return; }
    state.t = 0; state.playing = true; state.start = performance.now(); kick();
  }

  function tally() {
    tallyEl.innerHTML = L.benches.map(function (b) {
      var lit = b.plants.filter(function (p) { return state.lit[p.cls]; });
      var alive = lit.filter(function (p) { return p.alive; }).length;
      return '<div class="' + (b.dry ? "dr" : "ww") + '">' + (b.dry ? "Drought" : "Well-watered") +
        " bench, plants shown<strong>" + pct(alive, lit.length) + "% alive</strong>" +
        alive + " of " + lit.length + "</div>";
    }).join("");
  }

  function plantAt(mx, my) {
    for (var i = 0; i < PLANTS.length; i++) {
      var p = PLANTS[i];
      if (mx >= p.tx - CW / 2 && mx < p.tx + CW / 2 && my >= p.ty - CH + 4 && my <= p.ty + 3) return p;
    }
    return null;
  }

  function fateLine(p) {
    if (!p.alive) return "Dead by 1 October 2021.";
    if (!p.weighed) return "Alive in October. No harvest weights for this one.";
    if (p.leafless) return "Alive, but no leaves left at harvest. Grew " + fmtG(p.stem) + " g of new stem.";
    return "Alive. Grew " + fmtG(p.stem) + " g of new stem and had " + fmtG(p.leaf) + " g of leaves.";
  }

  function showTag(p) {
    if (!p) { tag.hidden = true; return; }
    var inoc = p.inoc === "none" ? "none added" : p.inoc;
    tag.innerHTML =
      "<b>" + p.id + "</b><br>" +
      Math.round(p.f) + "% Fremont, " + p.cls + "<br>" +
      "Mother tree " + p.tree + ", " + POPS[p.pop] + "<br>" +
      (p.dry ? "Drought" : "Well-watered") + " bench<br>" +
      "Soil: " + (p.tam ? "tamarisk legacy" : "cottonwood soil") + "<br>" +
      "Fungi added: " + inoc + "<br>" +
      "Height in May: " + p.h0 + " cm" +
      '<div class="fate">' + fateLine(p) + "</div>" +
      (p.emf !== undefined ? '<button class="chip go" data-roots="' + p.i + '">Look at its roots</button>' : "");
    tag.hidden = false;
    var tw = 240, th = tag.offsetHeight;
    var left = p.tx + CW / 2 + 6;
    if (left + tw > L.W) left = p.tx - CW / 2 - tw - 6;
    left = Math.max(0, left);
    var top = clamp(p.ty - CH / 2 - th / 2, 0, Math.max(0, L.H - th));
    tag.style.left = left + "px";
    tag.style.top = top + "px";
  }

  function pointer(e) {
    var rect = canvas.getBoundingClientRect();
    return plantAt(e.clientX - rect.left, e.clientY - rect.top);
  }
  canvas.addEventListener("mousemove", function (e) {
    var p = pointer(e);
    if (p !== state.hover) { state.hover = p; if (!state.pinned) showTag(p); kick(); }
  });
  canvas.addEventListener("mouseleave", function () {
    state.hover = null; if (!state.pinned) showTag(null); kick();
  });
  canvas.addEventListener("click", function (e) {
    var p = pointer(e);
    state.pinned = (p && p !== state.pinned) ? p : null;
    showTag(state.pinned || null);
    kick();
  });
  tag.addEventListener("click", function (e) {
    var btn = e.target.closest("[data-roots]");
    if (!btn) return;
    pickRoot(PLANTS[+btn.getAttribute("data-roots")]);
    document.getElementById("roots").scrollIntoView({ behavior: reduceMotion ? "auto" : "smooth" });
  });

  document.querySelectorAll("[data-sort]").forEach(function (btn) {
    btn.addEventListener("click", function () {
      document.querySelectorAll("[data-sort]").forEach(function (b) { b.classList.remove("on"); });
      btn.classList.add("on");
      state.sort = btn.getAttribute("data-sort");
      state.pinned = null; showTag(null);
      layout(); kick();
    });
  });
  document.querySelectorAll("[data-cls]").forEach(function (btn) {
    btn.addEventListener("click", function () {
      var c = btn.getAttribute("data-cls");
      state.lit[c] = state.lit[c] ? 0 : 1;
      btn.classList.toggle("on", !!state.lit[c]);
      tally(); kick();
    });
  });
  document.getElementById("rewind").addEventListener("click", play);
  document.getElementById("kill").addEventListener("click", function () { state.playing = false; state.t = 1; kick(); });

  var resizeTimer;
  window.addEventListener("resize", function () {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(function () {
      if (wrap.clientWidth !== L.W) {
        PLANTS.forEach(function (p) { p.x = null; });
        layout(); state.pinned = null; showTag(null); kick();
      }
    }, 120);
  });

  layout();
  tally();
  drawBench();
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(kick);
  if ("IntersectionObserver" in window) {
    var seen = false;
    var benchObs = new IntersectionObserver(function (entries) {
      if (!seen && entries[0].isIntersecting) { seen = true; benchObs.disconnect(); play(); }
    }, { threshold: 0, rootMargin: "0px 0px -25% 0px" });
    benchObs.observe(canvas);
  } else { play(); }

  /* =====================================================================
     2. THE ODDS
     ===================================================================== */
  // Copied from results/09_allocation_survival_followup/table_predicted_survival.csv
  var PRED = {
    0:   { ww: [94.18677177587882, 89.58157201500758, 96.82843001811044], dr: [82.92718314635941, 73.65514480233031, 89.40533470716863] },
    50:  { ww: [89.67670992073519, 79.40343609383241, 95.13948542214571], dr: [72.25488704118706, 54.74270188931013, 84.86433933905305] },
    100: { ww: [84.05806307235609, 75.37275313667351, 90.08331967459429], dr: [61.251262384320114, 48.73238535746129, 72.44189319402932] }
  };
  var MATCH = {
    0: { cls: "Narrowleaf", label: "narrowleaf cuttings (under 10% Fremont)" },
    50: { cls: "F1 hybrid", label: "F1 hybrid cuttings (40 to 60% Fremont)" },
    100: { cls: "Fremont", label: "Fremont cuttings (over 90% Fremont)" }
  };

  function drawTray(svg, nAlive, seed) {
    clear(svg);
    var cells = [];
    for (var i = 0; i < 100; i++) cells.push(i < nAlive);
    shuffle(cells, rng(seed));
    cells.forEach(function (alive, i) {
      var cx = 15 + (i % 10) * 30, cy = 15 + Math.floor(i / 10) * 30;
      var g = el("g", { transform: "translate(" + cx + "," + cy + ")" }, svg);
      el("ellipse", { cx: 2.5, cy: 12.5, rx: 8.5, ry: 1.8, fill: "rgba(0,0,0,.35)" }, g);
      el("path", { d: "M-8 3 L8 3 L6.5 12 L-6.5 12 Z", fill: COL.pot }, g);
      el("path", { d: "M0 3 L8 3 L6.5 12 L0 12 Z", fill: COL.potDark }, g);
      el("rect", { x: -9, y: 1.5, width: 18, height: 2.5, fill: "#d9825e" }, g);
      if (alive) {
        el("line", { x1: 0, y1: 2, x2: 0, y2: -11, stroke: COL.leaf, "stroke-width": 1.8, "stroke-linecap": "round" }, g);
        el("ellipse", { cx: -4, cy: -7, rx: 4, ry: 2, fill: COL.leaf, transform: "rotate(-30 -4 -7)" }, g);
        el("ellipse", { cx: 4, cy: -10, rx: 4, ry: 2, fill: COL.leaf2, transform: "rotate(30 4 -10)" }, g);
      } else {
        var dir = (i * 7) % 2 ? 1 : -1;
        el("line", { x1: 0, y1: 2, x2: dir * 11, y2: -2, stroke: COL.dead, "stroke-width": 2, "stroke-linecap": "round" }, g);
      }
      if (!reduceMotion) {
        g.style.opacity = 0;
        g.style.transition = "opacity .25s " + (i * 6) + "ms";
        requestAnimationFrame(function () { requestAnimationFrame(function () { g.style.opacity = 1; }); });
      }
    });
  }

  function odds(level) {
    var p = PRED[level];
    var ww = Math.round(p.ww[0]), dr = Math.round(p.dr[0]);
    drawTray(document.getElementById("trayWW"), ww, 11 + level);
    drawTray(document.getElementById("trayDR"), dr, 29 + level);
    document.getElementById("trayWW").setAttribute("aria-label", ww + " of 100 pots alive");
    document.getElementById("trayDR").setAttribute("aria-label", dr + " of 100 pots alive");
    document.getElementById("numWW").innerHTML = "<strong>" + ww + "</strong>of 100 alive (95% CI " +
      Math.round(p.ww[1]) + " to " + Math.round(p.ww[2]) + ")";
    document.getElementById("numDR").innerHTML = "<strong>" + dr + "</strong>of 100 alive (95% CI " +
      Math.round(p.dr[1]) + " to " + Math.round(p.dr[2]) + ")";
    var m = MATCH[level];
    var set = PLANTS.filter(function (q) { return q.cls === m.cls; });
    var sw = set.filter(function (q) { return !q.dry; }), sd = set.filter(function (q) { return q.dry; });
    var aw = sw.filter(function (q) { return q.alive; }).length, ad = sd.filter(function (q) { return q.alive; }).length;
    document.getElementById("oddsReal").textContent =
      "On the real bench, " + m.label + ": " + aw + " of " + sw.length + " alive when well-watered (" +
      pct(aw, sw.length) + "%), " + ad + " of " + sd.length + " alive under drought (" + pct(ad, sd.length) + "%).";
  }
  document.querySelectorAll("[data-odds]").forEach(function (btn) {
    btn.addEventListener("click", function () {
      document.querySelectorAll("[data-odds]").forEach(function (b) { b.classList.remove("on"); });
      btn.classList.add("on");
      odds(+btn.getAttribute("data-odds"));
    });
  });
  odds(0);

  /* =====================================================================
     3. THE ROOTS
     ===================================================================== */
  var TIPS = [
    { name: "Bare tip, no EMF", color: "#e2cfa4" },
    { name: "Dark finger", color: "#2a221d" },
    { name: "Brown bunch", color: "#8a5a2b" },
    { name: "Dark thumb", color: "#4b3a2e" },
    { name: "White tip", color: "#f7f3ea" },
    { name: "Brown tip", color: "#b77b3f" },
    { name: "Dead EMF tip", color: "#6d665c" }
  ];
  var ROOT = { edge: "#6b4f30", body: "#b38d5c", hi: "#e3cc9c" };
  var SHADOW = "rgba(40,24,8,.28)";
  var scored = PLANTS.filter(function (p) { return p.emf !== undefined; });
  var scope = document.getElementById("scope");
  var scatter = document.getElementById("scatter");
  var current = null;

  function apportion(props) {
    // largest remainder, so the 100 drawn tips add up to the scaled counts
    var base = props.map(Math.floor), left = 100 - base.reduce(function (s, v) { return s + v; }, 0);
    var order = props.map(function (v, i) { return [v - Math.floor(v), i]; }).sort(function (a, b) { return b[0] - a[0]; });
    for (var k = 0; k < left; k++) base[order[k % order.length][1]]++;
    return base;
  }

  /* A tip is drawn pointing up from (0,0) in its own frame.
     sh = true draws only its flat shadow shape. */
  function drawTip(g, type, sh, r) {
    var c = TIPS[type].color;
    function f(col) { return sh ? SHADOW : col; }
    function hi(d, w) { if (!sh) el("path", { d: d, fill: "none", stroke: "rgba(255,255,255,.45)", "stroke-width": w || 1, "stroke-linecap": "round" }, g); }
    if (type === 0) {
      // slender tapering tip, root cap and root hairs
      el("path", { d: "M-2 0 C-2 -6 -1.4 -11 0 -15 C1.4 -11 2 -6 2 0 Z", fill: f(c), stroke: sh ? "none" : ROOT.edge, "stroke-width": .6 }, g);
      if (!sh) {
        el("path", { d: "M-1 -11 C-.6 -13 .6 -13 1 -11 L0 -15 Z", fill: "#c9a36c", opacity: .8 }, g);
        for (var h = 0; h < 7; h++) {
          var y = -1.5 - h * 1.4, s = h % 2 ? 1 : -1, len = 3 + r() * 3;
          el("line", { x1: s * 1.8, y1: y, x2: s * (1.8 + len), y2: y - 1 - r() * 2, stroke: "#f2e6c6", "stroke-width": .45, opacity: .75 }, g);
        }
      }
    } else if (type === 1) {
      // long, smooth, near-black cylinder
      el("path", { d: "M-2 0 L-2.8 -4 L-2.8 -18 C-2.8 -21 2.8 -21 2.8 -18 L2.8 -4 L2 0 Z", fill: f(c) }, g);
      hi("M-1.4 -5 L-1.4 -17.5", 1.1);
    } else if (type === 2) {
      // short swollen tips branching from one point
      el("path", { d: "M-1.6 0 L-1.6 -5 L1.6 -5 L1.6 0 Z", fill: f(c) }, g);
      [-48, -18, 12, 42].forEach(function (a, k) {
        var len = 7 + ((k * 3 + 1) % 4);
        var gg = el("g", { transform: "translate(0 -5) rotate(" + a + ")" }, g);
        el("rect", { x: -2.3, y: -len, width: 4.6, height: len + 1, rx: 2.3, fill: f(c) }, gg);
        if (!sh) el("line", { x1: -1, y1: -len + 2, x2: -1, y2: -1.5, stroke: "rgba(255,255,255,.35)", "stroke-width": .9, "stroke-linecap": "round" }, gg);
      });
    } else if (type === 3) {
      // short and fat
      el("path", { d: "M-2 0 C-5 -2 -5.5 -11 -3.5 -13.5 C-1.5 -15.5 1.5 -15.5 3.5 -13.5 C5.5 -11 5 -2 2 0 Z", fill: f(c) }, g);
      hi("M-2.8 -4 C-3.6 -7 -3.4 -10 -2.2 -12", 1.2);
    } else if (type === 4) {
      // swollen tip in a white cottony mantle with hyphae reaching out
      el("path", { d: "M-2 0 C-4 -4 -4.2 -12 0 -16 C4.2 -12 4 -4 2 0 Z", fill: f(c), stroke: sh ? "none" : "#cfc6b4", "stroke-width": .6 }, g);
      if (!sh) {
        for (var k = 0; k < 14; k++) {
          var t = k / 13, yy = -1.5 - t * 13.5, side = k % 2 ? 1 : -1;
          var wx = side * (3.4 - Math.abs(t - .55) * 2.5);
          el("line", { x1: wx, y1: yy, x2: wx + side * (2 + r() * 3.5), y2: yy - 1.5 + r() * 3 - 2, stroke: "#ffffff", "stroke-width": .45, opacity: .8 }, g);
        }
      }
    } else if (type === 5) {
      // pale root ending in a smooth, glossy bronze swelling
      el("path", { d: "M-1.8 0 L-1.8 -6 L1.8 -6 L1.8 0 Z", fill: f("#e2cfa4"), stroke: sh ? "none" : ROOT.edge, "stroke-width": .5 }, g);
      el("ellipse", { cx: 0, cy: -11, rx: 3.6, ry: 6.5, fill: f(c) }, g);
      hi("M-1.8 -14 C-2.2 -12 -2.2 -9.5 -1.6 -8", 1.2);
    } else {
      // shrivelled and wrinkled
      el("path", { d: "M-1.6 0 L-2.4 -3 L-1.2 -6 L-2.6 -9 L-1 -12 L-1.6 -14.5 L.6 -15 L1.6 -12 L.8 -9 L2.4 -6 L1.2 -3 L1.6 0 Z", fill: f(c) }, g);
      if (!sh) {
        el("path", { d: "M-1.6 -4 L.8 -4.6 M-1.4 -7.6 L1.2 -8 M-1 -10.8 L.6 -11.2", stroke: "#3f3a33", "stroke-width": .6, fill: "none" }, g);
      }
    }
  }

  function bez(p0, p1, p2, p3, t) {
    var u = 1 - t;
    return {
      x: u * u * u * p0.x + 3 * u * u * t * p1.x + 3 * u * t * t * p2.x + t * t * t * p3.x,
      y: u * u * u * p0.y + 3 * u * u * t * p1.y + 3 * u * t * t * p2.y + t * t * t * p3.y
    };
  }

  // Lay out main roots across the dish, laterals off them, and a tip on each lateral.
  function rootPlan(p) {
    // Try roomy spacing first; tighten it until all 100 tips fit.
    var gaps = [20, 18, 16.5, 15, 13.5, 12, 10.5];
    for (var gi = 0; gi < gaps.length; gi++) {
      var plan = tryPlan(p, gaps[gi]);
      if (plan.tips.length >= 100) return plan;
    }
    return plan;
  }

  function tryPlan(p, gap) {
    var r = rng(p.seed ^ 0x9e3779b9);
    var C = 200, R = 168;
    var mains = [], tips = [];
    for (var m = 0; m < 8 && tips.length < 100; m++) {
      var a0 = r() * Math.PI * 2, a1 = a0 + Math.PI * (0.6 + r() * 0.8);
      var p0 = { x: C + 205 * Math.cos(a0), y: C + 205 * Math.sin(a0) };
      var p3 = { x: C + 205 * Math.cos(a1), y: C + 205 * Math.sin(a1) };
      var p1 = { x: C + (r() - .5) * 240, y: C + (r() - .5) * 240 };
      var p2 = { x: C + (r() - .5) * 240, y: C + (r() - .5) * 240 };
      var w = 4.5 + r() * 3;
      mains.push({ d: "M" + p0.x + " " + p0.y + " C" + p1.x + " " + p1.y + " " + p2.x + " " + p2.y + " " + p3.x + " " + p3.y, w: w });
      var side = 1, prev = bez(p0, p1, p2, p3, 0);
      for (var s = 1; s <= 220; s++) {
        var t = s / 220, pt = bez(p0, p1, p2, p3, t);
        if (Math.hypot(pt.x - C, pt.y - C) > R) { prev = pt; continue; }
        var ang = Math.atan2(pt.y - prev.y, pt.x - prev.x);
        prev = pt;
        if (r() > 0.6) continue;
        side = -side;
        var la = ang + side * (0.8 + r() * 0.7);
        var len = 14 + r() * 22;
        var end = { x: pt.x + len * Math.cos(la), y: pt.y + len * Math.sin(la) };
        if (Math.hypot(end.x - C, end.y - C) > R - 12) continue;
        var ok = tips.every(function (q) { return Math.hypot(q.x - end.x, q.y - end.y) > gap; });
        if (!ok) continue;
        var bend = (r() - .5) * 0.7;
        var mid = { x: pt.x + len * .5 * Math.cos(la + bend), y: pt.y + len * .5 * Math.sin(la + bend) };
        tips.push({ x: end.x, y: end.y, from: pt, mid: mid, rot: la * 180 / Math.PI + 90, w: 1.8 + r() * .6 });
        if (tips.length >= 100) break;
      }
    }
    return { mains: mains, tips: tips, r: r };
  }

  function drawScope(p) {
    clear(scope);
    var defs = el("defs", {}, scope);
    var clip = el("clipPath", { id: "dishClip" }, defs);
    el("circle", { cx: 200, cy: 200, r: 178 }, clip);
    var lensClip = el("clipPath", { id: "lensClip" }, defs);
    var lensCircle = el("circle", { cx: 200, cy: 200, r: 64 }, lensClip);
    var wg = el("radialGradient", { id: "water", cx: "38%", cy: "34%", r: "75%" }, defs);
    el("stop", { offset: "0%", "stop-color": "#f4ead2" }, wg);
    el("stop", { offset: "100%", "stop-color": "#c9b48a" }, wg);
    var rim = el("linearGradient", { id: "rim", x1: "0", y1: "0", x2: "1", y2: "1" }, defs);
    el("stop", { offset: "0%", "stop-color": "#8f8a80" }, rim);
    el("stop", { offset: "100%", "stop-color": "#2b2824" }, rim);

    // table shadow, glass rim, water
    el("ellipse", { cx: 212, cy: 214, rx: 190, ry: 190, fill: "rgba(0,0,0,.55)" }, scope);
    el("circle", { cx: 200, cy: 200, r: 192, fill: "url(#rim)" }, scope);
    var art = el("g", { id: "dishArt" }, scope);
    var inner = el("g", { "clip-path": "url(#dishClip)" }, art);
    el("rect", { x: 0, y: 0, width: 400, height: 400, fill: "url(#water)" }, inner);
    // the scoring grid printed on the dish
    var grid = "";
    for (var gx = 20; gx < 400; gx += 24) grid += "M" + gx + " 0V400M0 " + gx + "H400";
    el("path", { d: grid, stroke: "rgba(70,50,25,.35)", "stroke-width": .8, fill: "none" }, inner);

    var plan = rootPlan(p);
    var counts = apportion(p.tips.slice());
    var types = [];
    counts.forEach(function (n, t) { for (var j = 0; j < n; j++) types.push(t); });
    shuffle(types, plan.r);

    var shadowG = el("g", { transform: "translate(2.5 3.5)" }, inner);
    var rootG = el("g", {}, inner);
    plan.mains.forEach(function (m) {
      el("path", { d: m.d, fill: "none", stroke: SHADOW, "stroke-width": m.w, "stroke-linecap": "round" }, shadowG);
      el("path", { d: m.d, fill: "none", stroke: ROOT.edge, "stroke-width": m.w + 1.6, "stroke-linecap": "round" }, rootG);
    });
    plan.tips.forEach(function (t) {
      var d = "M" + t.from.x.toFixed(1) + " " + t.from.y.toFixed(1) + " Q" + t.mid.x.toFixed(1) + " " + t.mid.y.toFixed(1) + " " + t.x.toFixed(1) + " " + t.y.toFixed(1);
      el("path", { d: d, fill: "none", stroke: SHADOW, "stroke-width": t.w, "stroke-linecap": "round" }, shadowG);
      el("path", { d: d, fill: "none", stroke: ROOT.edge, "stroke-width": t.w + 1.2, "stroke-linecap": "round" }, rootG);
      t.d = d;
    });
    plan.mains.forEach(function (m) {
      el("path", { d: m.d, fill: "none", stroke: ROOT.body, "stroke-width": m.w, "stroke-linecap": "round" }, rootG);
    });
    plan.tips.forEach(function (t) {
      el("path", { d: t.d, fill: "none", stroke: ROOT.body, "stroke-width": t.w, "stroke-linecap": "round" }, rootG);
    });
    plan.mains.forEach(function (m) {
      el("path", { d: m.d, fill: "none", stroke: ROOT.hi, "stroke-width": m.w * .28, "stroke-linecap": "round", opacity: .75, transform: "translate(-.9 -.9)" }, rootG);
    });

    var tipG = el("g", {}, inner);
    plan.tips.forEach(function (t, i) {
      var type = types[i] === undefined ? 0 : types[i];
      var tf = "translate(" + t.x.toFixed(1) + " " + t.y.toFixed(1) + ") rotate(" + t.rot.toFixed(1) + ")";
      drawTip(el("g", { transform: tf }, shadowG), type, true, plan.r);
      var g = el("g", { transform: tf }, tipG);
      el("title", {}, g).textContent = TIPS[type].name;
      drawTip(g, type, false, plan.r);
      if (!reduceMotion) {
        g.style.opacity = 0;
        g.style.transition = "opacity .25s " + (i * 7) + "ms";
        requestAnimationFrame(function () { requestAnimationFrame(function () { g.style.opacity = 1; }); });
      }
    });
    if (plan.tips.length < 100) console.warn("only placed", plan.tips.length, "tips for", p.id);

    // glass glare, light from the upper left
    el("path", { d: "M70 120 A150 150 0 0 1 150 45", fill: "none", stroke: "rgba(255,255,255,.55)", "stroke-width": 5, "stroke-linecap": "round" }, scope);
    el("circle", { cx: 200, cy: 200, r: 178, fill: "none", stroke: "rgba(0,0,0,.35)", "stroke-width": 3 }, scope);

    // magnifier
    var lens = el("g", { "pointer-events": "none", visibility: "hidden" }, scope);
    var lensG = el("g", { "clip-path": "url(#lensClip)" }, lens);
    el("rect", { x: 0, y: 0, width: 400, height: 400, fill: "#c9b48a" }, lensG);
    var use = el("use", { href: "#dishArt" }, lensG);
    var ring = el("circle", { cx: 200, cy: 200, r: 64, fill: "none", stroke: "#14110e", "stroke-width": 5 }, lens);
    var ring2 = el("circle", { cx: 200, cy: 200, r: 66.5, fill: "none", stroke: "#a9d158", "stroke-width": 1.5 }, lens);
    function moveLens(e) {
      var pt = scope.createSVGPoint();
      pt.x = e.clientX; pt.y = e.clientY;
      var q = pt.matrixTransform(scope.getScreenCTM().inverse());
      if (Math.hypot(q.x - 200, q.y - 200) > 182) { lens.setAttribute("visibility", "hidden"); return; }
      [lensCircle, ring, ring2].forEach(function (c) { c.setAttribute("cx", q.x); c.setAttribute("cy", q.y); });
      use.setAttribute("transform", "translate(" + q.x + " " + q.y + ") scale(2.6) translate(" + (-q.x) + " " + (-q.y) + ")");
      lens.setAttribute("visibility", "visible");
    }
    scope.onpointermove = moveLens;
    scope.onpointerdown = moveLens;
    scope.onpointerleave = function () { lens.setAttribute("visibility", "hidden"); };
  }

  function drawTipBars(p) {
    var counts = apportion(p.tips.slice());
    var box = document.getElementById("tipBars");
    box.innerHTML = TIPS.map(function (t, i) {
      return '<div class="tb"><svg viewBox="-15 -26 30 30" aria-hidden="true" data-tip="' + i + '"></svg>' +
        "<span>" + t.name + "</span>" +
        '<span class="bar"><i style="width:' + counts[i] + "%;background:" + t.color + '"></i></span>' +
        '<span class="n">' + counts[i] + "</span></div>";
    }).join("");
    box.querySelectorAll("svg[data-tip]").forEach(function (svg) {
      var g = el("g", { transform: "translate(0 1)" }, svg);
      el("path", { d: "M0 6 L0 0", stroke: ROOT.body, "stroke-width": 2.2 }, g);
      drawTip(g, +svg.getAttribute("data-tip"), false, rng(7));
    });
  }

  var SX = { l: 50, r: 12, t: 12, b: 44, w: 460, h: 320 };
  function sx(f) { return SX.l + (f / 100) * (SX.w - SX.l - SX.r); }
  function sy(v) { return SX.h - SX.b - (v / 70) * (SX.h - SX.t - SX.b); }

  function drawScatter() {
    clear(scatter);
    var ax = el("g", { "font-family": FONT, "font-size": 12, fill: COL.muted }, scatter);
    [0, 25, 50, 75, 100].forEach(function (v) {
      el("line", { x1: sx(v), x2: sx(v), y1: SX.t, y2: SX.h - SX.b, stroke: "#2c251f" }, ax);
      el("text", { x: sx(v), y: SX.h - SX.b + 17, "text-anchor": "middle" }, ax).textContent = v;
    });
    [0, 20, 40, 60].forEach(function (v) {
      el("line", { x1: SX.l, x2: SX.w - SX.r, y1: sy(v), y2: sy(v), stroke: "#2c251f" }, ax);
      el("text", { x: SX.l - 8, y: sy(v) + 4, "text-anchor": "end" }, ax).textContent = v;
    });
    el("text", { x: (SX.l + SX.w - SX.r) / 2, y: SX.h - 6, "text-anchor": "middle", "font-size": 13 }, ax).textContent = "Fremont ancestry (%)";
    var my = (SX.t + SX.h - SX.b) / 2;
    el("text", { x: 13, y: my, "text-anchor": "middle", "font-size": 13, transform: "rotate(-90 13 " + my + ")" }, ax).textContent = "EMF tips (%)";

    var pts = el("g", {}, scatter);
    scored.forEach(function (p) {
      var x = sx(p.f) + (p.r1 - 0.5) * 6, y = sy(p.emf);
      var g = el("g", { class: "pt", transform: "translate(" + x.toFixed(1) + "," + y.toFixed(1) + ")", tabindex: 0, role: "button" }, pts);
      el("title", {}, g).textContent = p.id + ": " + Math.round(p.f) + "% Fremont, " + p.emf + "% EMF, " + (p.dry ? "drought" : "well-watered");
      if (p.dry) el("path", { d: "M0 -4.8 L4.4 3 L-4.4 3 Z", fill: COL.dr, "fill-opacity": .9 }, g);
      else el("circle", { r: 3.8, fill: COL.ww, "fill-opacity": .9 }, g);
      g.addEventListener("click", function () { pickRoot(p); });
      g.addEventListener("keydown", function (e) { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pickRoot(p); } });
      p.dot = g;
    });
    var sel = el("g", { id: "sel", "pointer-events": "none" }, scatter);
    el("circle", { r: 9, fill: "none", stroke: COL.lit, "stroke-width": 2.5 }, sel);
    sel.style.display = "none";
  }

  function pickRoot(p) {
    current = p;
    drawScope(p);
    drawTipBars(p);
    var sel = document.getElementById("sel");
    sel.style.display = "";
    sel.setAttribute("transform", p.dot.getAttribute("transform"));
    p.dot.parentNode.appendChild(p.dot);
    document.getElementById("scopeRead").innerHTML =
      "<strong>" + p.id + "</strong>, " + Math.round(p.f) + "% Fremont (" + p.cls + "), " +
      (p.dry ? "drought" : "well-watered") + " bench" +
      '<span class="emf">' + Math.round(p.emf) + "% EMF</span>" +
      (p.emf === 0 ? "Not one fungal tip." : "of the tips scored were wrapped in fungus.");
  }

  document.getElementById("pull").addEventListener("click", function () {
    var p;
    do { p = scored[Math.floor(Math.random() * scored.length)]; } while (scored.length > 1 && p === current);
    pickRoot(p);
  });

  drawScatter();
  pickRoot(scored.reduce(function (a, b) { return b.emf > a.emf ? b : a; }));

  /* =====================================================================
     4. NOTES
     ===================================================================== */
  var REPO = "https://github.com/beabock/bock-cottonwood-drought-ancestry-2027/blob/main/";
  var NOTES = [
    { fig: "86% vs 69%", h: "Drought killed cuttings.",
      p: "254 of 294 well-watered cuttings were alive in October. Under drought, 186 of 269.",
      src: "results/08_sample_flow_extra_tests/survival_by_group.csv" },
    { fig: "p = 0.002", h: "More Fremont ancestry, fewer survivors, in both treatments.",
      p: "Survival fell as Fremont ancestry rose (β = −0.0112 per 1% Fremont, z = −3.14). Drought did not change the slope (joint test of the interaction terms, p = 0.79).",
      src: "results/02_main_models/formatted_results_main_models.md" },
    { fig: "31.9%", h: "New stem growth peaked at intermediate ancestry. Probably.",
      p: "New stem mass followed a hump (quadratic term p = 0.028) with a best-guess peak at 31.9% Fremont. In 2000 bootstrap draws the peak fell inside 0 to 100% in 92.2% of them.",
      src: "results/23_new_stem_curvature/strings.csv" },
    { fig: "−0.124", h: "Fremont roots carried less EMF. Other fungi showed no trend.",
      p: "EMF colonization dropped 0.124 percentage points per 1% Fremont ancestry (p < 0.001; 78 plants scored for all three fungal groups). No ancestry slope for arbuscular mycorrhizal fungi (p = 0.678) or dark septate endophytes (p = 0.623).",
      src: "results/02_main_models/formatted_results_main_models.md" },
    { fig: "14.0% vs 0.2%", h: "Host ancestry shaped the root fungi. Drought barely did.",
      p: "Cross type explained 14.0% of the variation in fungal composition (PERMANOVA, p = 0.002). Drought explained 0.2% (p = 0.934).",
      src: "results/02_main_models/formatted_results_main_models.md" },
    { fig: "−19.4%", h: "Under drought, more EMF went with less new stem.",
      p: "In droughted plants, new stem mass was 19.4% lower for every 10 percentage points more EMF (95% CI 3.3 to 32.8% lower, p = 0.021). No clear link in well-watered plants (p = 0.213).",
      src: "results/08_sample_flow_extra_tests/emf_simple_slopes.csv" },
    { fig: "0.43×", h: "Fremont leaves had lower stomatal conductance.",
      p: "Well-watered Fremont-end trees had 0.43 times the stomatal conductance of narrowleaf-end trees (95% CI 0.31 to 0.59). Under drought the gap narrowed to 0.66 times (95% CI 0.46 to 0.94).",
      src: "results/02_main_models/formatted_results_main_models.md" }
  ];
  document.getElementById("notesList").innerHTML = NOTES.map(function (n) {
    return '<div class="note"><div class="fig">' + n.fig + "</div><h3>" + n.h + "</h3><p>" + n.p +
      '</p><a href="' + REPO + n.src + '">' + n.src.split("/").pop() + "</a></div>";
  }).join("");
})();
