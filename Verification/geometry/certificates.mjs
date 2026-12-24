/* Check two bounds on ordered graphs using exact integer arithmetic.
   Node.js 18 or later. No solver or external module is required. */
import { readFileSync } from 'node:fs';

function requireThat(condition, reason) {
    if (!condition) throw new Error(reason);
}

function load(name) {
    const source = new URL(name + '.json', import.meta.url);
    const text = readFileSync(source, 'utf8').trim();
    const data = JSON.parse(text);
    requireThat(JSON.stringify(data) === text, 'noncanonical data or ambiguous key');
    return data;
}

function* choose(items, size, start = 0) {
    if (size === 0) {
        yield [];
        return;
    }
    for (let i = start; i <= items.length - size; i++) {
        for (const rest of choose(items, size - 1, i + 1)) yield [items[i], ...rest];
    }
}

function* universe() {
    // Vertex labels start at zero. Each edge has a unique internal index 10*i + j.
    // The certificate key instead uses the index in the ordered complete graph.
    for (const n of [4, 5]) {
        const vertices = Array.from({ length: n }, (_, i) => i);
        const all = [...choose(vertices, 2)].map(([a, b]) => 10*a + b);
        const paths = [...choose(vertices, 3)].map(([a, b, c]) => [10*a+c, 10*a+b, 10*b+c]);
        const code = edges => edges.map(e => all.indexOf(e)).join('');
        for (let k = 2*n - 3; k <= all.length; k++) {
            for (const edges of choose(all, k)) {
                const triangles = paths.filter(t => t.every(e => edges.includes(e)));
                function* cases(i, chosen) {
                    if (i < triangles.length) {
                        // Each branch designates one short edge as the smaller one.
                        const [long, p, q] = triangles[i];
                        yield* cases(i + 1, [...chosen, [long, p, q]]);
                        yield* cases(i + 1, [...chosen, [long, q, p]]);
                    } else {
                        const key = n + '_' + code(edges) + '-' + code(chosen.map(t => t[1]));
                        yield { n, edges, chosen, key };
                    }
                }
                yield* cases(0, []);
            }
        }
    }
}

function gcd(a, b) {
    while (b) [a, b] = [b, a % b];
    return a;
}

function prove({ n, edges, chosen }, certificate, alternative, left = 0, right = 320) {
    // Each positive multiplier has a row index, numerator and denominator.
    // Convert to a common denominator before combining rows.
    let denominator = 1n;
    requireThat(Array.isArray(certificate), 'missing multipliers');
    const mass = new Map();
    for (const record of certificate) {
        requireThat(Array.isArray(record) && record.length === 3 &&
                    record.every(Number.isSafeInteger), 'record type');
        const [row, m, d] = record;
        requireThat(m > 0 && d > 0 && row >= 0 && !mass.has(row), 'multiplier domain');
        denominator = denominator / gcd(denominator, BigInt(d)) * BigInt(d);
        mass.set(row, [BigInt(m), BigInt(d)]);
    }

    // Initialise the affine gap B - c^T y. For the alternative bound, the
    // endpoints left and right are those of the interval for 3200*u.
    const cap = alternative ? (n === 5 ? 19200 : 13440) : 1000 * (2*n - 4);
    const scale = alternative ? 3200 : 1000;
    let gap = denominator * BigInt(cap);
    let nextRow = 0;
    const coeff = new Map([['u', denominator * BigInt(alternative ? cap * 4/5 : cap)]]);
    function add(name, value) {
        coeff.set(name, (coeff.get(name) || 0n) + value);
    }
    function inequality(rhs, terms) {
        // For each selected row A_i y <= b_i, subtract lambda_i (b_i - A_i y).
        const row = nextRow++;
        if (!mass.has(row)) return;
        const [a, b] = mass.get(row);
        mass.delete(row);
        const weight = a * (denominator/b);
        gap -= weight * BigInt(rhs);
        for (const [key, c] of Object.entries(terms)) add(key, weight * BigInt(c));
    }
    for (const e of edges) add('r' + e, -BigInt(scale) * denominator);
    inequality(alternative ? right : 1, { u: alternative ? 3200 : 10 });
    if (alternative && left) inequality(-left, { u: -3200 });

    // Each triangle supplies ordering constraints and lower bounds on credit.
    for (const [j, [long, p, q]] of chosen.entries()) {
        const low = 'r' + p, high = 'r' + q, z = 'z' + j, s = 's' + j;
        if (!alternative) {
            add(s, -denominator);
            inequality(0, { [low]: 1, [high]: -1 });
            inequality(0, { [s]: 1, [low]: -1 });
            inequality(0, { [s]: 1, ['r'+long]: -1 });
            inequality(0, { [low]: 6, u: -4, [z]: -10 });
            inequality(0, { [low]: 10, ['b'+p]: -10, ['b'+q]: -10, u: -21, [z]: -10 });
        } else {
            // With at most five bisections of [0,320], right is even.
            requireThat(right % 2 === 0, 'non-integral tangent coefficient');
            inequality(0, { [low]: 3200, [high]: -3200 });
            inequality(96, { [low]: 2240 - 5*right/2, [high]: 96, [z]: -3200 });
            for (const v of [2, 3, 4]) {
                const tangent = (3 + v) * 640;
                inequality(v*v*80, { [low]: tangent - 5*right/2, [z]: -3200 });
                inequality(v*v*80, { [low]: tangent, u: -6720, [z]: -3200 });
            }
        }
    }

    // Only triangles with the given long edge can charge this edge.
    for (const e of edges) {
        const eligible = chosen.flatMap(([long], i) => long === e ? ['z'+i] : []);
        if (!alternative) inequality(2, { ['r'+e]: 2, ['b'+e]: 5 });
        for (const k of [1, 2]) {
            for (const subset of choose(eligible, k)) {
                const weight = alternative ? 3200 : 10;
                const terms = { ['r'+e]: weight };
                if (!alternative) terms['b'+e] = k === 1 ? 14 : 3;
                for (const z of subset) terms[z] = weight;
                inequality(weight, terms);
            }
        }
        if (alternative && eligible.length === 3) {
            for (const small of eligible) {
                const terms = { ['r'+e]: 3200 };
                for (const z of eligible) terms[z] = small === z ? 800 : 3200;
                inequality(3200, terms);
            }
        }
    }
    requireThat(!mass.size, 'unresolved row');
    // Minimise the affine remainder over the unit box.
    for (const c of coeff.values()) if (c < 0n) gap += c;
    requireThat(gap >= 0n, 'negative margin');
    return gap === 0n;
}

function audit(primary, secondary) {
    let k = 0, roots = 0, splits = 0, depth = 0;
    const counters = {}, seen = new Set();
    for (const m of universe()) {
        const id = m.n + 'v' + m.edges.length + 'e';
        const stats = counters[id] ??= {
            cases: 0, triangles: {}, tight: 0, alternative: 0, alternativeTight: 0
        };
        requireThat(!seen.has(m.key) && Object.hasOwn(primary, m.key), 'missing or repeated case');
        seen.add(m.key);
        roots++;
        stats.cases++;
        const t = m.chosen.length;
        stats.triangles[t] = (stats.triangles[t] || 0) + 1;
        if (prove(m, primary[m.key], false)) stats.tight++;

        // A null node splits the current interval. Both closed halves must pass.
        function cover(l, h, d) {
            requireThat(k < secondary.length, 'truncated tree');
            const witness = secondary[k++];
            if (witness !== null) {
                stats.alternative++;
                depth = Math.max(d, depth);
                if (prove(m, witness, true, l, h)) stats.alternativeTight++;
                return;
            }
            requireThat(d < 5, 'too many splits');
            splits++;
            const mid = (l + h) / 2;
            cover(l, mid, d + 1);
            cover(mid, h, d + 1);
        }
        cover(0, 320, 0);
    }
    requireThat(Object.keys(primary).length === seen.size, 'trailing case');
    requireThat(k === secondary.length && k === roots + 2*splits, 'trailing tree');
    requireThat(roots === 4544, 'unexpected universe');
    const sizes = Object.values(counters).map(s => s.cases).join(',');
    requireThat(sizes === '24,16,1000,1200,1280,1024', 'unexpected case counts');
    return { roots, leaves: roots + splits, splits, depth, counters };
}

const one = load('direct'), two = load('alternative');
const result = audit(one, two), altered = {};
function reject(title, fn) {
    try {
        fn();
    } catch (e) {
        altered[title] = e.message;
        return;
    }
    throw new Error('Accepted invalid input ' + title);
}

// All negative controls run in memory after the original proofs pass.
const first = universe().next().value;
const proof = one[first.key];
const halve = records => records.map(([j, p, d]) => [j, p, 2*d]);
const mutations = {
    empty: [],
    negative: [[0, -1, 1]],
    duplicate: [proof[0], ...proof],
    decimal: [[0, 1.5, 2]],
    unknown: [[9999, 1, 1]],
    zeroDenominator: [[2, 1, 0]],
    underweighted: halve(proof)
};
for (const [title, records] of Object.entries(mutations)) {
    reject('primary_' + title, () => prove(first, records, false));
}
reject('alternative_halfWeight', () => prove(first, halve(two[0]), true));
reject('alternative_missingLeftBranch', () => audit(one, [null]));
reject('alternative_falseSplit', () => audit(one, [null, ...two]));
reject('alternative_extraNode', () => audit(one, [...two, []]));
const deficient = { ...one };
delete deficient[first.key];
reject('primary_caseDeleted', () => audit(deficient, two));
console.log(JSON.stringify({ result, altered }, null, 2));
