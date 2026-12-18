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
const threaded = read('splitter_python');
const prepared = read('prepared');
const plate = read('splitter');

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

function threadMedian(key, name, data = threaded) {
    const runs = data.results[key].map(run => run[name]);
    const ms = runs.flatMap(run => run.ms).sort((a, b) => a - b);
    if (runs.length !== 2 || ms.length !== 10 || !ms.every(t => Number.isFinite(t) && t > 0)) {
        throw new Error(`Invalid spectrum timing for ${key}, ${name}`);
    }
    if (key.startsWith('tmm_faster') && !runs.every(run => run.max_abs_error <= 1e-12)) {
        throw new Error(`R or T differs for ${key}, ${name}`);
    }
    if (key.startsWith('native_') && !runs.every(run => key === 'native_' + run.ranges)) {
        throw new Error(`Unexpected number of ranges for ${key}, ${name}`);
    }
    return ((ms[4] + ms[5]) / 2).toFixed(3);
}

function threadTables(cases) {
    const grids = cases.map(r => [label(r), '0°', r.name]);
    for (const r of cases.filter(r => r.nLam === 701 && r.nLayers >= 21)) {
        grids.push([label(r), '45°', r.name + '/45']);
    }
    grids.push(['39 × 1001', '45°', 'plate39/g1001/45']);
    const python = grids.map(([grid, angle, name]) => {
        const pair = n => threadMedian('tmmcore_' + n, name) + ' / ' + threadMedian('tmm_faster_' + n, name);
        return [grid, angle, pair(1), pair(4), pair(8), threadMedian('tmm_faster_default', name)];
    });
    const packed = grids.map(([grid, angle, name]) =>
        [grid, angle, ...[1, 4, 8].map(n => threadMedian('native_' + n, name))]);
    const headings = ['Layers × points', 'Angle', '1 thread', '4 threads', '8 threads'];
    return {
        'splitter-python': table([...headings, 'tmm_faster default'], python),
        'threaded-c': table(headings, packed),
    };
}

function preparedTable(cases) {
    const rows = cases.map(r => {
        const time = key => threadMedian(key, r.name, prepared);
        const pair = n => time('prepared_' + n) + ' / ' + time('tmm_faster_' + n);
        return [label(r), time('ordinary_1'), pair(1), pair(4), pair(8), time('tmm_faster_default')];
    });
    return table(['Layers × points', 'Ordinary', '1 thread', '4 threads', '8 threads', 'tmm_faster default'], rows);
}

function plateTable() {
    function median(samples) {
        if (samples.length !== 10 || !samples.every(v => Number.isFinite(v) && v > 0)) {
            throw new Error('Expected ten warm batch timings for the plate');
        }
        const sorted = [...samples].sort((a, b) => a - b);
        return (sorted[4] + sorted[5]) / 2;
    }
    const times = r => {
        const ratios = r.release_ms.map((v, i) => v / r.source_ms[i]);
        const ms = [r.release_ms, r.source_ms].map(v => median(v).toFixed(3));
        return [ms.join(' / '), median(ratios).toFixed(2) + '×'];
    };
    const names = { rust: 'Rust', c: 'C', python: 'Python', wasm: 'WebAssembly', js: 'JavaScript' };
    const rows = Object.entries(names).map(([id, name]) => {
        const find = which => plate.rows.find(r => r.implementation === id && r.case === which);
        const clear = find('splitter'), absorbing = find('absorbing');
        if (!clear || !absorbing || clear.release !== absorbing.release) {
            throw new Error('Missing matching samples for ' + id);
        }
        return [name, clear.release, ...times(clear), ...times(absorbing)];
    });
    return table(['Implementation', 'Release', 'TiO₂ (ms)', 'Speedup', 'Ta₂O₅ (ms)', 'Speedup'], rows);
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
if ([pinned, defaults, native, rust, jsBatch, prepared].some(data => data.nbatch !== 128)) {
    throw new Error('Expected batches of 128 stacks');
}
const tables = {
    ...threadTables(single),
    'plate-release': plateTable(),
    'core-single': coreTable(single, false),
    'python-single': pythonTable(single, false),
    'core-batch': coreTable(batch, true),
    'python-batch': pythonTable(batch, true),
    'prepared-batch': preparedTable(batch),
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
