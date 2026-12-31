// Plot the calibration statistics copied into data/ by cpv_calib_report.
// No server or external library is needed: data/geometry.js,
// data/epochs.js and data/<epoch>/data.js call the CPV methods below.
"use strict";

const CPV = {
    geometry: null,
    epochs: [],
    data: {},
    pending: 0,

    setGeometry(geometry) {
        this.geometry = geometry;
    },

    setEpochs(epochs) {
        this.epochs = epochs;
        this.pending = epochs.length;
        if (!epochs.length) {
            setStatus("No collections found in data/. Run cpv_calib_report to add one.");
            return;
        }
        for (const epoch of epochs) {
            const script = document.createElement("script");
            script.src = `data/${epoch.directory}/data.js`;
            script.onerror = () => {
                setStatus(`Could not load data/${epoch.directory}/data.js.`);
                this.done();
            };
            document.body.appendChild(script);
        }
    },

    addEpoch(epoch) {
        this.data[epoch.label] = epoch;
        this.done();
    },

    done() {
        this.pending -= 1;
        if (this.pending === 0) {
            init();
        }
    },
};

const CMAPS = {
    viridis: ["#440154", "#482878", "#3e4989", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58",
              "#b5de2b", "#fde725"],
    RdBu_r: ["#053061", "#2166ac", "#4393c3", "#92c5de", "#d1e5f0", "#f7f7f7", "#fddbc7", "#f4a582",
             "#d6604d", "#b2182b", "#67001f"],
};
const TYPE_COLORS = ["#d9480f", "#1971c2", "#2f9e44", "#ae3ec9", "#f08c00", "#495057"];
const MISSING = "#e5e7eb";
const FP_HALF = 325;
const MAP = 600;
// Detector boxes of the current map in SVG units, for the hover highlight.
let detectorBoxes = {};

function setStatus(text) {
    document.getElementById("explore-status").textContent = text;
}

function hexToRgb(hex) {
    return [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16));
}

function colorAt(cmap, t) {
    const stops = CMAPS[cmap] || CMAPS.viridis;
    const x = Math.min(Math.max(t, 0), 1)*(stops.length - 1);
    const i = Math.min(Math.floor(x), stops.length - 2);
    const a = hexToRgb(stops[i]);
    const b = hexToRgb(stops[i + 1]);
    const f = x - i;
    return `rgb(${a.map((v, k) => Math.round(v + f*(b[k] - v))).join(",")})`;
}

function fmt(v) {
    if (v === null || v === undefined || !Number.isFinite(v)) {
        return "";
    }
    const a = Math.abs(v);
    if (a !== 0 && (a < 1e-3 || a >= 1e5)) {
        return v.toExponential(2);
    }
    return String(Number(v.toPrecision(4)));
}

function percentile(sorted, q) {
    if (!sorted.length) {
        return NaN;
    }
    const x = q*(sorted.length - 1);
    const i = Math.floor(x);
    return i + 1 < sorted.length ? sorted[i] + (x - i)*(sorted[i + 1] - sorted[i]) : sorted[i];
}

function finiteSorted(values) {
    return values.filter((v) => v !== null && Number.isFinite(v)).sort((a, b) => a - b);
}

function series(epoch, name) {
    if (!epoch) {
        return null;
    }
    if (epoch.statistics[name]) {
        return {...epoch.statistics[name], status: null};
    }
    const test = epoch.tests[name];
    if (test) {
        return {label: `${test.id || ""} ${name}: ${test.label}`, values: test.values, status: test.status,
                range: null, cmap: "viridis"};
    }
    return null;
}

function keyed(epoch, values) {
    const map = new Map();
    epoch.detector.forEach((det, i) => map.set(`${det}:${epoch.amplifier[i]}`, values[i]));
    return map;
}

function detectorType(det) {
    const info = CPV.geometry.detectors[String(det)];
    return info ? info[1] : "unknown";
}

// The quantity drawn for the current selection, keyed by "det:amp".
function displayed(state) {
    const a = series(CPV.data[state.epochA], state.statistic);
    const b = series(CPV.data[state.epochB], state.statistic);
    if (!a) {
        return null;
    }
    const valuesA = keyed(CPV.data[state.epochA], a.values);
    const failed = new Set();
    if (state.mode === "A" || !b) {
        if (a.status) {
            const statusA = keyed(CPV.data[state.epochA], a.status);
            statusA.forEach((s, key) => s === "FAIL" && failed.add(key));
        }
        return {values: valuesA, label: a.label, range: a.range, cmap: a.cmap, failed,
                overlay: b ? keyed(CPV.data[state.epochB], b.values) : null};
    }
    const valuesB = keyed(CPV.data[state.epochB], b.values);
    const values = new Map();
    valuesA.forEach((va, key) => {
        const vb = valuesB.get(key);
        if (va !== null && vb !== null && vb !== undefined && Number.isFinite(va) && Number.isFinite(vb)) {
            values.set(key, state.mode === "diff" ? vb - va : vb/va - 1);
        }
    });
    if (b.status) {
        const statusB = keyed(CPV.data[state.epochB], b.status);
        statusB.forEach((s, key) => s === "FAIL" && failed.add(key));
    }
    const label = state.mode === "diff" ? `${a.label}: B \u2212 A` : `${a.label}: B / A \u2212 1`;
    return {values, label, range: null, cmap: "RdBu_r", failed, overlay: null};
}

function colorRange(shown, state) {
    let [vMin, vMax] = shown.range && state.mode === "A" ? shown.range : [NaN, NaN];
    if (!Number.isFinite(vMin)) {
        const sorted = finiteSorted([...shown.values.values()]);
        vMin = percentile(sorted, 0.01);
        vMax = percentile(sorted, 0.99);
    }
    if (shown.cmap === "RdBu_r" || (vMin < 0 && vMax > 0)) {
        const half = Math.max(Math.abs(vMin), Math.abs(vMax));
        [vMin, vMax] = [-half, half];
    }
    if (!(vMax > vMin)) {
        const pad = Math.abs(vMin)*0.01 || 1e-12;
        [vMin, vMax] = [vMin - pad, vMax + pad];
    }
    return [vMin, vMax];
}

function drawMap(shown, vRange) {
    const scale = MAP/(2*FP_HALF);
    const px = (x) => (x + FP_HALF)*scale;
    const py = (y) => (FP_HALF - y)*scale;
    const [vMin, vMax] = vRange;
    const parts = [`<svg viewBox="0 0 ${MAP + 110} ${MAP}" xmlns="http://www.w3.org/2000/svg">`];
    const detBoxes = {};
    const outlines = [];
    for (const [det, amp, x0, y0, x1, y1] of CPV.geometry.amps) {
        const key = `${det}:${amp}`;
        const v = shown.values.get(key);
        const has = v !== null && v !== undefined && Number.isFinite(v);
        const fill = has ? colorAt(shown.cmap, (v - vMin)/(vMax - vMin)) : MISSING;
        const name = (CPV.geometry.detectors[String(det)] || [String(det)])[0];
        parts.push(`<rect x="${px(x0).toFixed(2)}" y="${py(y1).toFixed(2)}" width="${((x1 - x0)*scale).toFixed(2)}"`
                   + ` height="${((y1 - y0)*scale).toFixed(2)}" fill="${fill}" data-det="${det}">`
                   + `<title>${name} (${det}) ${amp}: ${has ? fmt(v) : "no data"}</title></rect>`);
        if (shown.failed.has(key)) {
            outlines.push(`<rect x="${px(x0).toFixed(2)}" y="${py(y1).toFixed(2)}"`
                          + ` width="${((x1 - x0)*scale).toFixed(2)}" height="${((y1 - y0)*scale).toFixed(2)}"`
                          + ` fill="none" stroke="#e03131" stroke-width="1.2" pointer-events="none"/>`);
        }
        const box = detBoxes[det] || [x0, y0, x1, y1];
        detBoxes[det] = [Math.min(box[0], x0), Math.min(box[1], y0), Math.max(box[2], x1), Math.max(box[3], y1)];
    }
    detectorBoxes = {};
    for (const [det, [x0, y0, x1, y1]] of Object.entries(detBoxes)) {
        detectorBoxes[det] = [px(x0), py(y1), (x1 - x0)*scale, (y1 - y0)*scale];
        parts.push(`<rect x="${px(x0).toFixed(2)}" y="${py(y1).toFixed(2)}" width="${((x1 - x0)*scale).toFixed(2)}"`
                   + ` height="${((y1 - y0)*scale).toFixed(2)}" fill="none" stroke="#adb5bd"`
                   + ` stroke-width="0.4" pointer-events="none"/>`);
    }
    parts.push(...outlines);
    parts.push('<rect id="hover-box" fill="none" stroke="#212529" stroke-width="2" visibility="hidden"'
               + ' pointer-events="none"/>'
               + '<text id="hover-label" class="hover-label" text-anchor="middle" visibility="hidden"'
               + ' pointer-events="none"></text>');

    // Colorbar the height of the map, with five ticks evenly spaced in value.
    const stops = Array.from({length: 21}, (_, i) =>
        `<stop offset="${i/20}" stop-color="${colorAt(shown.cmap, 1 - i/20)}"/>`).join("");
    parts.push(`<defs><linearGradient id="cbar" x1="0" y1="0" x2="0" y2="1">${stops}</linearGradient></defs>`);
    parts.push(`<rect x="${MAP + 12}" y="0" width="16" height="${MAP}" fill="url(#cbar)" stroke="#adb5bd"/>`);
    for (let i = 0; i < 5; i++) {
        const y = MAP - i*MAP/4;
        const value = vMin + i*(vMax - vMin)/4;
        parts.push(`<line x1="${MAP + 28}" x2="${MAP + 33}" y1="${y}" y2="${y}" stroke="#495057"/>`
                   + `<text x="${MAP + 36}" y="${Math.min(Math.max(y + 4, 10), MAP - 2)}">${fmt(value)}</text>`);
    }
    parts.push("</svg>");
    return parts.join("");
}

// Outline the detector under the mouse and show its R##-S## name.
function attachHover(container) {
    const box = container.querySelector("#hover-box");
    const label = container.querySelector("#hover-label");
    container.onmousemove = (event) => {
        const det = event.target.dataset ? event.target.dataset.det : undefined;
        if (det === undefined || !detectorBoxes[det]) {
            box.setAttribute("visibility", "hidden");
            label.setAttribute("visibility", "hidden");
            return;
        }
        const [x, y, w, h] = detectorBoxes[det];
        const name = (CPV.geometry.detectors[det] || [det])[0].replace("_", "-");
        for (const [key, value] of Object.entries({x, y, width: w, height: h})) {
            box.setAttribute(key, value.toFixed(2));
        }
        label.setAttribute("x", Math.min(Math.max(x + w/2, 50), MAP - 50).toFixed(2));
        label.setAttribute("y", (y > 20 ? y - 6 : y + h + 16).toFixed(2));
        label.textContent = `${name} (${det})`;
        box.setAttribute("visibility", "visible");
        label.setAttribute("visibility", "visible");
    };
    container.onmouseleave = () => {
        box.setAttribute("visibility", "hidden");
        label.setAttribute("visibility", "hidden");
    };
}

function axes(width, height, margin, xRange, yTicks, xLabel, yLabel, yFormat) {
    const [xMin, xMax] = xRange;
    const sx = (x) => margin.left + (x - xMin)/(xMax - xMin)*(width - margin.left - margin.right);
    const parts = [`<rect x="${margin.left}" y="${margin.top}" width="${width - margin.left - margin.right}"`
                   + ` height="${height - margin.top - margin.bottom}" fill="none" stroke="#adb5bd"/>`];
    for (let i = 0; i < 5; i++) {
        const x = xMin + i*(xMax - xMin)/4;
        parts.push(`<text x="${sx(x)}" y="${height - margin.bottom + 16}" text-anchor="middle">${fmt(x)}</text>`);
    }
    for (const [y, value] of yTicks) {
        parts.push(`<text x="${margin.left - 6}" y="${y + 4}" text-anchor="end">${yFormat(value)}</text>`);
    }
    parts.push(`<text x="${(width + margin.left - margin.right)/2}" y="${height - 6}"`
               + ` text-anchor="middle">${xLabel}</text>`);
    parts.push(`<text transform="translate(14,${(height + margin.top - margin.bottom)/2}) rotate(-90)"`
               + ` text-anchor="middle">${yLabel}</text>`);
    return {parts, sx};
}

function drawHistogram(shown, vRange) {
    const width = 600;
    const height = 360;
    const margin = {left: 56, right: 30, top: 12, bottom: 44};
    const nBins = 60;
    const [vMin, vMax] = vRange;
    const types = [...new Set(CPV.geometry.amps.map(([det]) => detectorType(det)))].sort();
    const histograms = [];
    const fill = (map, dashed) => {
        const byType = {};
        map.forEach((v, key) => {
            if (v === null || !Number.isFinite(v)) {
                return;
            }
            const type = detectorType(key.split(":")[0]);
            byType[type] = byType[type] || [];
            byType[type].push(v);
        });
        for (const [type, values] of Object.entries(byType)) {
            const counts = new Array(nBins).fill(0);
            for (const v of values) {
                const t = (Math.min(Math.max(v, vMin), vMax) - vMin)/(vMax - vMin);
                counts[Math.min(Math.floor(t*nBins), nBins - 1)] += 1;
            }
            histograms.push({type, counts, dashed, n: values.length,
                             median: percentile(values.sort((a, b) => a - b), 0.5)});
        }
    };
    fill(shown.values, false);
    if (shown.overlay) {
        fill(shown.overlay, true);
    }
    const maxCount = Math.max(1, ...histograms.flatMap((h) => h.counts));
    const top = Math.pow(10, Math.ceil(Math.log10(maxCount*1.5)));
    const sy = (c) => height - margin.bottom - Math.log10(Math.max(c, 0.8)/0.8)/Math.log10(top/0.8)
        *(height - margin.top - margin.bottom);
    const yTicks = [];
    for (let c = 1; c <= top; c *= 10) {
        yTicks.push([sy(c), c]);
    }
    const {parts, sx} = axes(width, height, margin, vRange, yTicks, shown.label, "Amplifiers", String);
    parts.unshift(`<svg viewBox="0 0 ${width} ${height}" xmlns="http://www.w3.org/2000/svg">`);
    histograms.forEach((h, k) => {
        const color = TYPE_COLORS[types.indexOf(h.type) % TYPE_COLORS.length];
        let path = `M${sx(vMin)},${sy(0)}`;
        h.counts.forEach((c, i) => {
            const x0 = sx(vMin + i*(vMax - vMin)/nBins);
            const x1 = sx(vMin + (i + 1)*(vMax - vMin)/nBins);
            path += ` L${x0},${sy(c)} L${x1},${sy(c)}`;
        });
        path += ` L${sx(vMax)},${sy(0)}`;
        parts.push(`<path d="${path}" fill="none" stroke="${color}" stroke-width="1.5"`
                   + `${h.dashed ? ' stroke-dasharray="5 3"' : ""}/>`);
        const label = `${h.dashed ? "B " : ""}${h.type} (N=${h.n}): median ${fmt(h.median)}`;
        parts.push(`<text x="${width - margin.right - 6}" y="${margin.top + 16 + 14*k}" text-anchor="end"`
                   + ` fill="${color}">${label}</text>`);
    });
    parts.push("</svg>");
    return parts.join("");
}

// Collection names without the prefix they all share, e.g. "LSSTCam/calib/".
function shortLabels(labels) {
    let prefix = labels[0] || "";
    for (const label of labels) {
        while (!label.startsWith(prefix)) {
            prefix = prefix.slice(0, -1);
        }
    }
    const cut = labels.length > 1 ? prefix.lastIndexOf("/") + 1 : 0;
    return labels.map((label) => label.slice(cut));
}

function drawTrend(state) {
    const width = 600;
    const names = shortLabels(CPV.epochs.map((e) => e.label));
    const longest = Math.max(...names.map((n) => n.length));
    const margin = {left: 64, right: Math.min(16 + 5*longest, 200), top: 12,
                    bottom: Math.min(30 + 3.6*longest, 200)};
    const height = 270 + margin.bottom;
    const points = [];
    CPV.epochs.forEach((e, i) => {
        const epoch = CPV.data[e.label];
        const s = series(epoch, state.statistic);
        if (!s) {
            return;
        }
        const byType = {};
        s.values.forEach((v, j) => {
            if (v === null || !Number.isFinite(v)) {
                return;
            }
            const type = detectorType(epoch.detector[j]);
            byType[type] = byType[type] || [];
            byType[type].push(v);
        });
        for (const [type, values] of Object.entries(byType)) {
            const sorted = values.sort((a, b) => a - b);
            points.push({i, type, p05: percentile(sorted, 0.05), p50: percentile(sorted, 0.5),
                         p95: percentile(sorted, 0.95)});
        }
    });
    if (!points.length) {
        return "<p class=\"explore-note\">No collection has this statistic.</p>";
    }
    let yMin = Math.min(...points.map((p) => p.p05));
    let yMax = Math.max(...points.map((p) => p.p95));
    if (!(yMax > yMin)) {
        [yMin, yMax] = [yMin - (Math.abs(yMin)*0.01 || 1e-12), yMax + (Math.abs(yMax)*0.01 || 1e-12)];
    }
    const pad = 0.05*(yMax - yMin);
    [yMin, yMax] = [yMin - pad, yMax + pad];
    const n = CPV.epochs.length;
    const plotWidth = width - margin.left - margin.right;
    const sx = (i) => margin.left + (n === 1 ? plotWidth/2 : i/(n - 1)*plotWidth);
    const sy = (y) => height - margin.bottom - (y - yMin)/(yMax - yMin)*(height - margin.top - margin.bottom);
    const parts = [`<svg viewBox="0 0 ${width} ${height}" xmlns="http://www.w3.org/2000/svg">`,
                   `<rect x="${margin.left}" y="${margin.top}" width="${plotWidth}"`
                   + ` height="${height - margin.top - margin.bottom}" fill="none" stroke="#adb5bd"/>`];
    for (let k = 0; k < 5; k++) {
        const y = yMin + k*(yMax - yMin)/4;
        parts.push(`<text x="${margin.left - 6}" y="${sy(y) + 4}" text-anchor="end">${fmt(y)}</text>`);
    }
    CPV.epochs.forEach((e, i) => {
        const bold = e.label === state.epochA || e.label === state.epochB ? ' font-weight="600"' : "";
        parts.push(`<text transform="translate(${sx(i)},${height - margin.bottom + 12}) rotate(35)"${bold}>`
                   + `<title>${e.label}</title>${names[i]}</text>`);
    });
    const types = [...new Set(points.map((p) => p.type))].sort();
    const allTypes = [...new Set(CPV.geometry.amps.map(([det]) => detectorType(det)))].sort();
    types.forEach((type, k) => {
        const color = TYPE_COLORS[allTypes.indexOf(type) % TYPE_COLORS.length];
        const own = points.filter((p) => p.type === type);
        const band = own.map((p) => `${sx(p.i)},${sy(p.p95)}`).concat(
            own.slice().reverse().map((p) => `${sx(p.i)},${sy(p.p05)}`)).join(" ");
        parts.push(`<polygon points="${band}" fill="${color}" fill-opacity="0.15" stroke="none"/>`);
        parts.push(`<polyline points="${own.map((p) => `${sx(p.i)},${sy(p.p50)}`).join(" ")}" fill="none"`
                   + ` stroke="${color}" stroke-width="1.5"/>`);
        for (const p of own) {
            parts.push(`<circle cx="${sx(p.i)}" cy="${sy(p.p50)}" r="3" fill="${color}">`
                       + `<title>${CPV.epochs[p.i].label} ${type}: median ${fmt(p.p50)},`
                       + ` 5-95% ${fmt(p.p05)} to ${fmt(p.p95)}</title></circle>`);
        }
        parts.push(`<text x="${width - margin.right - 6}" y="${margin.top + 16 + 14*k}" text-anchor="end"`
                   + ` fill="${color}">${type}</text>`);
    });
    const s = series(CPV.data[state.epochA], state.statistic);
    parts.push(`<text transform="translate(14,${(height + margin.top - margin.bottom)/2}) rotate(-90)"`
               + ` text-anchor="middle">${s ? s.label : state.statistic}</text>`);
    parts.push("</svg>");
    return parts.join("");
}

function badge(status) {
    return status ? `<span class="badge ${status.toLowerCase()}">${status.replace("_", " ")}</span>` : "";
}

function measuredCells(r, first) {
    const start = first ? ' class="num start"' : ' class="num"';
    if (!r || r.status === "NOT_RUN") {
        return `<td${start}></td><td class="num"></td><td class="num"></td><td>${r ? badge(r.status) : ""}</td>`;
    }
    return `<td${start}>${fmt(r.median)} &plusmn; ${fmt(r.scatter)}</td><td class="num">${fmt(r.worst)}</td>`
        + `<td class="num">${r.nFail} / ${r.nTotal}</td><td>${badge(r.status)}</td>`;
}

function drawTests(state) {
    const a = CPV.data[state.epochA];
    const b = CPV.data[state.epochB];
    if (!a || !a.table.length) {
        return "<p class=\"explore-note\">No verifyCalibStats for this collection.</p>";
    }
    const rowsB = new Map((b ? b.table : []).map((r) => [r.test, r]));
    const names = shortLabels(b ? [state.epochA, state.epochB] : [state.epochA]);
    const group = (name) => `<th class="group" colspan="4" title="${name}">${name}</th>`;
    const sub = "<th class=\"start\">Median &plusmn; scatter</th><th>Worst</th><th>Failing</th><th>Status</th>";
    const header = `<thead><tr><th colspan="4"></th>${group(names[0])}${b ? group(names[1]) : ""}</tr>`
        + `<tr><th>ID</th><th>Calibration</th><th>Test</th><th>Requirement</th>${sub}${b ? sub : ""}</tr></thead>`;
    const body = a.table.map((r) => {
        const rb = rowsB.get(r.test);
        const changed = b && rb && rb.status !== r.status;
        const cls = r.status === "FAIL" || (rb && rb.status === "FAIL") ? "fail"
            : changed ? "changed" : r.status === "NOT_RUN" && (!rb || rb.status === "NOT_RUN") ? "not_run" : "";
        const requirement = r.comparison ? `${r.comparison} ${fmt(r.threshold)}` : "";
        return `<tr class="${cls}" title="${r.description}"><td>${r.id || ""}</td><td>${r.calib}</td>`
            + `<td class="code">${r.test}</td><td>${requirement}</td>${measuredCells(r, true)}`
            + `${b ? measuredCells(rb, true) : ""}</tr>`;
    }).join("");
    return `<div class="table-wrap"><table class="stats">${header}<tbody>${body}</tbody></table></div>`;
}

function state() {
    return {
        epochA: document.getElementById("epochA").value,
        epochB: document.getElementById("epochB").value,
        statistic: document.getElementById("statistic").value,
        mode: document.getElementById("mode").value,
    };
}

function render() {
    const s = state();
    document.getElementById("mode").disabled = !s.epochB;
    if (!s.epochB) {
        s.mode = "A";
    }
    const shown = displayed(s);
    document.getElementById("tests").innerHTML = drawTests(s);
    document.getElementById("trend").innerHTML = drawTrend(s);
    if (!shown) {
        document.getElementById("map").innerHTML = "<p class=\"explore-note\">Not in this collection.</p>";
        document.getElementById("histogram").innerHTML = "";
        return;
    }
    const vRange = colorRange(shown, s);
    document.getElementById("map-caption").textContent = shown.label;
    document.getElementById("map").innerHTML = drawMap(shown, vRange);
    attachHover(document.getElementById("map"));
    document.getElementById("histogram").innerHTML = drawHistogram(shown, vRange);
}

function option(value, text, selected) {
    return `<option value="${value}"${selected ? " selected" : ""}>${text}</option>`;
}

function init() {
    const labels = CPV.epochs.map((e) => e.label).filter((label) => CPV.data[label]);
    if (!labels.length) {
        return;
    }
    document.getElementById("epochA").innerHTML = labels.map((l, i) =>
        option(l, l, i === labels.length - 1)).join("");
    document.getElementById("epochB").innerHTML = option("", "none", true)
        + labels.map((l) => option(l, l, false)).join("");

    // Statistics grouped by the calibration they come from, one entry per
    // label; tests listed by their ID.
    const groups = new Map();
    const tests = new Map();
    for (const label of labels) {
        for (const [name, s] of Object.entries(CPV.data[label].statistics)) {
            const group = groups.get(s.group) || new Map();
            if (![...group.values()].includes(s.label) || group.has(name)) {
                group.set(name, s.label);
            }
            groups.set(s.group, group);
        }
        for (const [name, t] of Object.entries(CPV.data[label].tests)) {
            tests.set(name, t);
        }
    }
    const order = ["ptc", "linearizer", "cti", "bias", "dark", "flat", "defects", "crosstalk",
                   "electroBfDistortionMatrix"];
    const rank = (g) => (order.includes(g) ? order.indexOf(g) : order.length);
    const statisticGroups = [...groups.keys()].sort((x, y) => rank(x) - rank(y) || x.localeCompare(y))
        .map((g) => `<optgroup label="${g}">${[...groups.get(g).entries()]
            .sort((x, y) => x[0].localeCompare(y[0]))
            .map(([name, text]) => option(name, text, name === "ptc_gain")).join("")}</optgroup>`);
    const testId = (t) => t.id || "";
    const testOptions = [...tests.entries()]
        .sort((x, y) => testId(x[1]).localeCompare(testId(y[1]), undefined, {numeric: true}))
        .map(([name, t]) => `<option value="${name}" title="${t.label}">${testId(t)} ${name}</option>`).join("");
    document.getElementById("statistic").innerHTML = statisticGroups.join("")
        + `<optgroup label="Verification tests">${testOptions}</optgroup>`;

    for (const id of ["epochA", "epochB", "statistic", "mode"]) {
        document.getElementById(id).addEventListener("change", render);
    }
    setStatus(`${labels.length} collection${labels.length > 1 ? "s" : ""} loaded from data/.`);
    render();
}
