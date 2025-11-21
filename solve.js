const fs = require("fs");

// ---------- Rational Class for exact fractions ----------
class Rational {
    constructor(n, d = 1n) {
        if (d === 0n) throw new Error("Zero denominator");
        if (d < 0n) { n = -n; d = -d; }
        const g = Rational.gcd(n < 0n ? -n : n, d);
        this.n = n / g;
        this.d = d / g;
    }

    static gcd(a, b) {
        while (b !== 0n) {
            const t = a % b;
            a = b;
            b = t;
        }
        return a;
    }

    add(r) { return new Rational(this.n * r.d + r.n * this.d, this.d * r.d); }
    sub(r) { return new Rational(this.n * r.d - r.n * this.d, this.d * r.d); }
    mul(r) { return new Rational(this.n * r.n, this.d * r.d); }
    div(r) { return new Rational(this.n * r.d, this.d * r.n); }
    isZero() { return this.n === 0n; }
}

// ---------- Convert base-N string to BigInt ----------
function decodeValue(baseStr, valueStr) {
    const base = BigInt(parseInt(baseStr));
    const s = valueStr.trim().toLowerCase();
    let result = 0n;

    for (const ch of s) {
        let digit;
        if (ch >= "0" && ch <= "9") digit = BigInt(ch.charCodeAt(0) - 48);
        else digit = BigInt(ch.charCodeAt(0) - 87); // 'a' → 10

        if (digit >= base) throw new Error("Invalid digit");
        result = result * base + digit;
    }
    return result;
}

// ---------- Gaussian Elimination for Rational Matrix ----------
function solveLinearSystem(M) {
    const n = M.length;
    const m = M[0].length;

    let row = 0;
    for (let col = 0; col < n && row < n; col++) {
        let pivot = -1;
        for (let i = row; i < n; i++) {
            if (!M[i][col].isZero()) { pivot = i; break; }
        }
        if (pivot === -1) continue;

        if (pivot !== row) {
            const temp = M[pivot];
            M[pivot] = M[row];
            M[row] = temp;
        }

        const pv = M[row][col];
        for (let j = col; j < m; j++)
            M[row][j] = M[row][j].div(pv);

        for (let i = 0; i < n; i++) {
            if (i === row) continue;
            const factor = M[i][col];
            if (factor.isZero()) continue;
            for (let j = col; j < m; j++)
                M[i][j] = M[i][j].sub(factor.mul(M[row][j]));
        }

        row++;
    }

    let sol = Array(n);
    for (let i = 0; i < n; i++) {
        let lead = -1;
        for (let j = 0; j < n; j++) {
            if (!M[i][j].isZero()) { lead = j; break; }
        }
        sol[lead] = M[i][n];
    }
    return sol;
}

// ---------- MAIN ----------
if (process.argv.length < 3) {
    console.log("Usage: node solve.js <input.json>");
    process.exit(1);
}

const file = process.argv[2];
const json = JSON.parse(fs.readFileSync(file, "utf8"));

const k = json.keys.k;

// Collect numeric keys
let entries = Object.keys(json)
    .filter(k => k !== "keys" && /^\d+$/.test(k))
    .map(k => [parseInt(k), json[k]])
    .sort((a, b) => a[0] - b[0]);

const points = entries.slice(0, k);

// Build system
const m = k - 1;
let A = Array.from({ length: k }, () => Array(k).fill(null));
let Y = Array(k).fill(null);

for (let i = 0; i < k; i++) {
    const x = BigInt(points[i][0]);
    const base = points[i][1].base;
    const val = points[i][1].value;
    const y = decodeValue(base, val);

    Y[i] = new Rational(y);

    let power = 1n;
    for (let j = 0; j < k; j++) {
        A[i][j] = new Rational(power);
        power *= x;
    }
}

// Build augmented matrix
let M = A.map((row, i) => [...row, Y[i]]);

// Solve
const sol = solveLinearSystem(M);

// Print constant term a0
const a0 = sol[0];
console.log(a0.d === 1n ? a0.n.toString() : `${a0.n}/${a0.d}`);
