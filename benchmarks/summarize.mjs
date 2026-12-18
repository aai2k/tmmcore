/**
 * Format the current CPU measurements for the comparison page.
 * Run after the timing drivers. --write updates just the generated tables,
 * --check reports drift, and no option prints the tables for inspection.
 */
import { readFileSync, writeFileSync } from 'node:fs';

const read = name => JSON.parse(readFileSync(new URL(`./results_${name}.json`, import.meta.url), 'utf8'));
const py = read('py'), js = read('js'), jsBatch = read('js_batch');
const native = read('c'), rust = read('rust');
const pinned = read('fast_t1'), defaults = read('fast');
const plate = read('splitter_python');

function row(data, name) {
    const result = data.results.find(r => r.name === name);
    if (!result) throw new Error(`Missing benchmark case ${name}`);
    return result;
}

function timing(seconds) {
    if (!(Number.isFinite(seconds) && seconds > 0)) throw new Error('Missing or invalid timing');
    const ms = seconds * 1000;
    return ms.toFixed(ms < 10 ? 3 : ms < 100 ? 2 : 1);
}

function table(columns, rows) {
    const line = cells => `| ${cells.join(' | ')} |`;
    const rule = columns.map((_, i) => i ? '---:' : '---');
    return [columns, rule, ...rows].map(line).join('\n');
}

function label(r) {
    const layers = r.name.startsWith('AG') ? '7 (Ag)' : r.nLayers;
    return `${layers} × ${r.nLam}`;
}

function plateTable() {
    const groups = [
        ['tmmcore', 'one', 'tmmcore'],
        ['tmm_faster', 'one', 'tmm_faster_one'],
        ['tmm_faster', 'default', 'tmm_faster_default'],
    ];
    const rows = groups.map(([library, threads, key]) => {
        const runs = plate.results[key];
        const ms = runs.flatMap(run => run.ms).sort((a, b) => a - b);
        if (ms.length !== 10 || !ms.every(t => Number.isFinite(t) && t > 0) ||
            !runs.every(run => run.max_abs_error <= 1e-12)) throw new Error(`Invalid plate result for ${key}`);
        const cpu = runs.map(run => run.cpu_over_wall.toFixed(1)).join(' / ');
        return [library, threads, ((ms[4] + ms[5]) / 2).toFixed(3), cpu];
    });
    return table(['Python package', 'Threads', 'Median (ms)', 'CPU time / wall time, runs 1 and 2'], rows);
}

function coreTable(rows, batch) {
    const columns = ['Layers × points', 'JavaScript', 'WASM', 'Python', 'Rust', 'C'];
    const field = batch ? 'batch_s' : 'single_s';
    return table(columns, rows.map(r => {
        const node = row(batch ? jsBatch : js, r.name);
        const python = row(pinned, r.name)[batch ? 'batch' : 'single'];
        const times = [node.js_s, batch ? node.wasm_s : node.wasm_spec_s, python.tmmcore,
            row(rust, r.name)[field], r[field]];
        return [label(r), ...times.map(timing)];
    }));
}

function pythonTable(rows, batch) {
    const columns = ['Layers × points', 'tmmcore', 'tmm_faster', 'tmm_fast', 'Byrnes'];
    if (!batch) columns.push('tmmax');
    const field = batch ? 'batch' : 'single';
    return table(columns, rows.map(r => {
        const one = row(pinned, r.name)[field];
        const normal = row(defaults, r.name)[field];
        const pair = key => `${timing(one[key])} / ${timing(normal[key])}`;
        const byrnes = batch ? one.byrnes : row(py, r.name).seconds;
        const cells = [label(r), timing(one.tmmcore), pair('tmm_faster'), pair('tmm_fast'), timing(byrnes)];
        if (!batch) cells.push(timing(normal.tmmax));
        return cells;
    }));
}

function accuracyTable(rows) {
    return table(['Layers × points', 'JavaScript', 'WASM', 'Python and C', 'Rust'], rows.map(r => {
        const node = row(js, r.name);
        const errors = [node.js_max_abs_error, node.wasm_max_abs_error,
            r.max_abs_error, row(rust, r.name).max_abs_error];
        if (!errors.every(x => Number.isFinite(x) && x >= 0 && x <= 1e-12)) {
            throw new Error(`Missing or out-of-range R/T difference for ${r.name}`);
        }
        return [label(r), ...errors.map(x => x.toExponential(1))];
    }));
}

const single = native.results;
const batch = single.filter(r => r.nLam === 71);
if (pinned.threads !== 1 || defaults.threads !== 'default') {
    throw new Error('Expected single-thread and default runs');
}
if (js.wasm !== 'SIMD128' || jsBatch.wasm !== 'SIMD128') {
    throw new Error('Rerun the two JavaScript timing scripts with the SIMD module');
}
if (single.length !== 8 || batch.length !== 4) throw new Error('Expected 8 spectra and 4 batch cases');
if ([pinned, defaults, native, rust, jsBatch].some(data => data.nbatch !== 128)) {
    throw new Error('Expected batches of 128 stacks');
}
const tables = {
    'splitter-python': plateTable(),
    'core-single': coreTable(single, false),
    'python-single': pythonTable(single, false),
    'core-batch': coreTable(batch, true),
    'python-batch': pythonTable(batch, true),
    accuracy: accuracyTable(single),
};

const url = new URL('../docs/comparison.md', import.meta.url);
const original = readFileSync(url, 'utf8');
let page = original.replaceAll('\r\n', '\n');
for (const [name, content] of Object.entries(tables)) {
    const begin = `<!-- ${name} -->`, end = `<!-- /${name} -->`;
    const from = page.indexOf(begin), to = page.indexOf(end);
    if (from < 0 || from >= to) throw new Error(`Missing markers for ${name} in comparison.md`);
    page = page.slice(0, from + begin.length) + '\n\n' + content + '\n\n' + page.slice(to);
}
if (original.includes('\r\n')) page = page.replaceAll('\n', '\r\n');
if (process.argv.includes('--write')) {
    writeFileSync(url, page);
} else if (process.argv.includes('--check')) {
    if (page !== original) throw new Error('Rerun node benchmarks/summarize.mjs --write');
} else {
    console.log(Object.values(tables).join('\n\n'));
}
