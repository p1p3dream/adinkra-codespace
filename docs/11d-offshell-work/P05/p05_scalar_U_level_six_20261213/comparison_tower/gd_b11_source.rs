// First-order obstruction for the Cartan H3 scalar at theta degree 11 (b11).
//
// Reduction (see cartan-scalar-h3-extension-koszul-duality-reduction-20261213.md):
// b11 is first-order obstructed iff the scalar b5 lies in psi . Tor_4(B)_6^V.
// Every Spin(11)-equivariant element of B_n x Lambda^k is a polynomial map on the
// pure-spinor cone, determined by its value at the highest-weight pure spinor
// x0 (mask 31). That value is a highest-weight vector of weight n*omega5:
//   * psi(x0)     = the highest-weight vector of weight omega5 in V x S,
//   * y(x0)       = highest-weight vectors of weight 2*omega5 in V x Lambda^4 S,
//   * (psi.y)(x0) = sum 2g(v,w) psi_v ^ y_w in Lambda^5 S (up to the factor 2).
// Controls computed here as well:
//   * invariants of B3 x Lambda^5  = highest vectors of weight 3*omega5 in Lambda^5 S,
//   * invariants of B2 x Lambda^6  = highest vectors of weight 2*omega5 in Lambda^6 S.
// If the second space is zero, a nonzero invariant psi.y cannot be a boundary, so
// psi.y != 0 means b5 lies in psi.Tor_4^V and b11 is first-order obstructed.
//
// Modular kernels are only used to find candidates. The decisive vectors are
// rationally reconstructed, cleared to integers and re-verified exactly in i128.
//
// Conventions: spinor S = Lambda(C^5), basis masks 0..31, mode i occupied gives
// doubled weight +1 in coordinate i. Clifford generators of V: C_i = creation,
// A_i = annihilation (i = 0..4), P = parity. Invariant form g = anticommutator/2,
// so 2g(C_i, A_i) = 1 and 2g(P, P) = 2. Simple raising operators:
// a+_k a_(k+1) for k = 0..3 and a+_4 P.

use std::collections::HashMap;

const MODES: usize = 5;
const DIM_S: usize = 32;
const NGEN: usize = 2 * MODES + 1;
const NO_VECTOR: usize = NGEN; // sentinel: element of Lambda^k S without a V factor

type Mat = [[i64; DIM_S]; DIM_S];
type Key = (usize, Vec<usize>); // (generator index or NO_VECTOR, sorted theta letters)

fn below_sign(mask: usize, i: usize) -> i64 {
    if (mask & ((1usize << i) - 1)).count_ones() % 2 == 0 { 1 } else { -1 }
}

fn creation(i: usize) -> Mat {
    let mut m = [[0i64; DIM_S]; DIM_S];
    for mask in 0..DIM_S {
        if mask & (1 << i) == 0 {
            m[mask | (1 << i)][mask] = below_sign(mask, i);
        }
    }
    m
}

fn annihilation(i: usize) -> Mat {
    let mut m = [[0i64; DIM_S]; DIM_S];
    for mask in 0..DIM_S {
        if mask & (1 << i) != 0 {
            m[mask ^ (1 << i)][mask] = below_sign(mask, i);
        }
    }
    m
}

fn parity() -> Mat {
    let mut m = [[0i64; DIM_S]; DIM_S];
    for mask in 0..DIM_S {
        m[mask][mask] = if mask.count_ones() % 2 == 0 { 1 } else { -1 };
    }
    m
}

fn matmul(a: &Mat, b: &Mat) -> Mat {
    let mut c = [[0i64; DIM_S]; DIM_S];
    for i in 0..DIM_S {
        for k in 0..DIM_S {
            if a[i][k] == 0 {
                continue;
            }
            for j in 0..DIM_S {
                c[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    c
}

fn matsub(a: &Mat, b: &Mat) -> Mat {
    let mut c = [[0i64; DIM_S]; DIM_S];
    for i in 0..DIM_S {
        for j in 0..DIM_S {
            c[i][j] = a[i][j] - b[i][j];
        }
    }
    c
}

fn generators() -> Vec<Mat> {
    let mut g = Vec::new();
    for i in 0..MODES {
        g.push(creation(i));
    }
    for i in 0..MODES {
        g.push(annihilation(i));
    }
    g.push(parity());
    g
}

// Decompose a matrix known to lie in the span of the generators, then verify.
fn decompose(m: &Mat, gens: &[Mat]) -> [i64; NGEN] {
    let mut coeff = [0i64; NGEN];
    for (b, g) in gens.iter().enumerate() {
        'search: for r in 0..DIM_S {
            for c in 0..DIM_S {
                if g[r][c] != 0 {
                    assert_eq!(m[r][c] % g[r][c], 0);
                    coeff[b] = m[r][c] / g[r][c];
                    break 'search;
                }
            }
        }
    }
    let mut rebuilt = [[0i64; DIM_S]; DIM_S];
    for (b, g) in gens.iter().enumerate() {
        for r in 0..DIM_S {
            for c in 0..DIM_S {
                rebuilt[r][c] += coeff[b] * g[r][c];
            }
        }
    }
    assert!(rebuilt == *m, "commutator left the span of the Clifford generators");
    coeff
}

fn mask_weight(mask: usize) -> [i32; MODES] {
    let mut w = [0i32; MODES];
    for i in 0..MODES {
        w[i] = if mask & (1 << i) != 0 { 1 } else { -1 };
    }
    w
}

fn gen_weight(b: usize) -> [i32; MODES] {
    let mut w = [0i32; MODES];
    if b < MODES {
        w[b] = 2;
    } else if b < 2 * MODES {
        w[b - MODES] = -2;
    }
    w
}

fn add_w(a: [i32; MODES], b: [i32; MODES]) -> [i32; MODES] {
    let mut c = [0i32; MODES];
    for i in 0..MODES {
        c[i] = a[i] + b[i];
    }
    c
}

// Sort distinct letters, returning the permutation sign (0 if a letter repeats).
fn sort_sign(letters: &mut Vec<usize>) -> i64 {
    let mut sign = 1i64;
    let n = letters.len();
    for i in 0..n {
        for j in 0..n.saturating_sub(1 + i) {
            if letters[j] > letters[j + 1] {
                letters.swap(j, j + 1);
                sign = -sign;
            }
        }
    }
    for j in 1..n {
        if letters[j] == letters[j - 1] {
            return 0;
        }
    }
    sign
}

// Exact action of a Lie algebra element (spinor matrix x, adjoint table ad) on a
// basis element, by the derivation rule. Coefficients accumulate in i128.
fn apply_raise(x: &Mat, ad: &[[i64; NGEN]; NGEN], key: &Key, scale: i128, out: &mut HashMap<Key, i128>) {
    let (b, letters) = key;
    if *b != NO_VECTOR {
        for b2 in 0..NGEN {
            let c = ad[*b][b2];
            if c != 0 {
                *out.entry((b2, letters.clone())).or_insert(0) += scale * c as i128;
            }
        }
    }
    for pos in 0..letters.len() {
        let s = letters[pos];
        for t in 0..DIM_S {
            let c = x[t][s];
            if c == 0 {
                continue;
            }
            let mut moved = letters.clone();
            moved[pos] = t;
            let sg = sort_sign(&mut moved);
            if sg == 0 {
                continue;
            }
            *out.entry((*b, moved)).or_insert(0) += scale * (c * sg) as i128;
        }
    }
}

fn pow_mod(mut a: i128, mut e: i128, p: i128) -> i128 {
    let mut r = 1i128;
    a = a.rem_euclid(p);
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    r
}

// Right kernel of a dense matrix modulo p (p < 2^62 so products fit in i128).
fn kernel_mod(rows: &[Vec<i128>], ncols: usize, p: i128) -> Vec<Vec<i128>> {
    let mut m: Vec<Vec<i128>> = rows.iter().map(|r| r.iter().map(|v| v.rem_euclid(p)).collect()).collect();
    let mut pivot_cols = Vec::new();
    let mut r = 0usize;
    for c in 0..ncols {
        if r == m.len() {
            break;
        }
        let Some(pi) = (r..m.len()).find(|&i| m[i][c] != 0) else { continue };
        m.swap(r, pi);
        let inv = pow_mod(m[r][c], p - 2, p);
        for j in 0..ncols {
            m[r][j] = m[r][j] * inv % p;
        }
        for i in 0..m.len() {
            if i != r && m[i][c] != 0 {
                let f = m[i][c];
                for j in 0..ncols {
                    m[i][j] = (m[i][j] - f * m[r][j]).rem_euclid(p);
                }
            }
        }
        pivot_cols.push(c);
        r += 1;
    }
    let free: Vec<usize> = (0..ncols).filter(|c| !pivot_cols.contains(c)).collect();
    let mut basis = Vec::new();
    for &f in &free {
        let mut v = vec![0i128; ncols];
        v[f] = 1;
        for (ri, &pc) in pivot_cols.iter().enumerate() {
            v[pc] = (-m[ri][f]).rem_euclid(p);
        }
        basis.push(v);
    }
    basis
}

fn subsets(k: usize) -> Vec<Vec<usize>> {
    fn rec(start: usize, k: usize, cur: &mut Vec<usize>, all: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            all.push(cur.clone());
            return;
        }
        for s in start..DIM_S {
            cur.push(s);
            rec(s + 1, k, cur, all);
            cur.pop();
        }
    }
    let mut all = Vec::new();
    rec(0, k, &mut Vec::new(), &mut all);
    all
}

struct Space {
    basis: Vec<Key>,
    kernel_mod_p: Vec<Vec<i128>>,
}

// Highest-weight vectors of the given weight in V x Lambda^k S (with_vector) or Lambda^k S.
fn highest_vectors(k: usize, weight: [i32; MODES], with_vector: bool, raises: &[Mat], ads: &[[[i64; NGEN]; NGEN]], p: i128) -> Space {
    let gens: Vec<usize> = if with_vector { (0..NGEN).collect() } else { vec![NO_VECTOR] };
    let mut basis: Vec<Key> = Vec::new();
    for letters in subsets(k) {
        for &b in &gens {
            let mut w = if b == NO_VECTOR { [0i32; MODES] } else { gen_weight(b) };
            for &s in &letters {
                w = add_w(w, mask_weight(s));
            }
            if w == weight {
                basis.push((b, letters.clone()));
            }
        }
    }
    let mut target_index: HashMap<(usize, Key), usize> = HashMap::new();
    let mut columns: Vec<Vec<(usize, i128)>> = Vec::new();
    for key in &basis {
        let mut col = Vec::new();
        for (ri, x) in raises.iter().enumerate() {
            let mut out = HashMap::new();
            apply_raise(x, &ads[ri], key, 1, &mut out);
            for (tk, c) in out {
                if c == 0 {
                    continue;
                }
                let n = target_index.len();
                let idx = *target_index.entry((ri, tk)).or_insert(n);
                col.push((idx, c));
            }
        }
        columns.push(col);
    }
    let mut rows = vec![vec![0i128; basis.len()]; target_index.len()];
    for (ci, col) in columns.iter().enumerate() {
        for &(ri, c) in col {
            rows[ri][ci] += c;
        }
    }
    let kernel_mod_p = kernel_mod(&rows, basis.len(), p);
    Space { basis, kernel_mod_p }
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

// Rational reconstruction of a residue: n/d with |n|, d <= sqrt(p/2).
fn rational(a: i128, p: i128) -> (i128, i128) {
    let bound = ((p / 2) as f64).sqrt() as i128;
    let (mut r0, mut r1) = (p, a.rem_euclid(p));
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 > bound {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    assert!(t1 != 0 && t1.abs() <= bound, "rational reconstruction failed");
    if t1 < 0 { (-r1, -t1) } else { (r1, t1) }
}

// Clear denominators of a reconstructed kernel vector into a primitive integer vector.
fn integer_vector(v: &[i128], p: i128) -> Vec<i128> {
    let fracs: Vec<(i128, i128)> = v.iter().map(|&a| rational(a, p)).collect();
    let mut lcm = 1i128;
    for &(_, d) in &fracs {
        lcm = lcm / gcd(lcm, d) * d;
    }
    let mut ints: Vec<i128> = fracs.iter().map(|&(n, d)| n * (lcm / d)).collect();
    let g = ints.iter().fold(0i128, |acc, &x| gcd(acc, x));
    if g > 1 {
        for x in ints.iter_mut() {
            *x /= g;
        }
    }
    ints
}

// Exact check that an integer vector is killed by every simple raising operator.
fn is_highest_exact(space: &Space, v: &[i128], raises: &[Mat], ads: &[[[i64; NGEN]; NGEN]]) -> bool {
    for (ri, x) in raises.iter().enumerate() {
        let mut out = HashMap::new();
        for (key, &c) in space.basis.iter().zip(v.iter()) {
            if c != 0 {
                apply_raise(x, &ads[ri], key, c, &mut out);
            }
        }
        if out.values().any(|&c| c != 0) {
            return false;
        }
    }
    true
}

// 2 g(v,w) psi_v ^ y_w, exact over the integers.
fn pairing_product(psi_space: &Space, psi: &[i128], y_space: &Space, y: &[i128]) -> HashMap<Vec<usize>, i128> {
    let mut prod: HashMap<Vec<usize>, i128> = HashMap::new();
    for (pk, &pc) in psi_space.basis.iter().zip(psi.iter()) {
        if pc == 0 {
            continue;
        }
        for (qk, &qc) in y_space.basis.iter().zip(y.iter()) {
            if qc == 0 {
                continue;
            }
            let (bv, pl) = pk;
            let (bw, ql) = qk;
            let metric: i128 = if (*bv < MODES && *bw == *bv + MODES) || (*bw < MODES && *bv == *bw + MODES) {
                1
            } else if *bv == 2 * MODES && *bw == 2 * MODES {
                2
            } else {
                0
            };
            if metric == 0 {
                continue;
            }
            let mut letters = pl.clone();
            letters.extend(ql.iter().cloned());
            let sg = sort_sign(&mut letters);
            if sg == 0 {
                continue;
            }
            *prod.entry(letters).or_insert(0) += pc * qc * metric * sg as i128;
        }
    }
    prod.retain(|_, c| *c != 0);
    prod
}

fn main() {
    let primes: [i128; 2] = [2305843009213693951, 1000000007];
    let gens = generators();
    let mut raises: Vec<Mat> = Vec::new();
    for k in 0..MODES - 1 {
        raises.push(matmul(&gens[k], &gens[MODES + k + 1]));
    }
    raises.push(matmul(&gens[MODES - 1], &gens[2 * MODES]));
    let mut ads: Vec<[[i64; NGEN]; NGEN]> = Vec::new();
    for x in &raises {
        let mut table = [[0i64; NGEN]; NGEN];
        for (b, g) in gens.iter().enumerate() {
            let comm = matsub(&matmul(x, g), &matmul(g, x));
            table[b] = decompose(&comm, &gens);
        }
        ads.push(table);
    }
    for x in &raises {
        for t in 0..DIM_S {
            assert_eq!(x[t][31], 0, "mask 31 is not highest");
        }
    }
    let omega5 = [1i32; MODES];
    let two_omega5 = [2i32; MODES];
    let three_omega5 = [3i32; MODES];

    for &p in &primes {
        let psi_space = highest_vectors(1, omega5, true, &raises, &ads, p);
        let y_space = highest_vectors(4, two_omega5, true, &raises, &ads, p);
        let inv_b3_l5 = highest_vectors(5, three_omega5, false, &raises, &ads, p);
        let inv_b2_l6 = highest_vectors(6, two_omega5, false, &raises, &ads, p);
        println!(
            "prime {p}: psi {} (of {}), y {} (of {}), invariants B3xL5 {} (of {}), invariants B2xL6 {} (of {})",
            psi_space.kernel_mod_p.len(),
            psi_space.basis.len(),
            y_space.kernel_mod_p.len(),
            y_space.basis.len(),
            inv_b3_l5.kernel_mod_p.len(),
            inv_b3_l5.basis.len(),
            inv_b2_l6.kernel_mod_p.len(),
            inv_b2_l6.basis.len()
        );
        if p != primes[0] {
            continue;
        }
        // Exact certificate on the large prime.
        assert_eq!(psi_space.kernel_mod_p.len(), 1);
        let psi = integer_vector(&psi_space.kernel_mod_p[0], p);
        assert!(is_highest_exact(&psi_space, &psi, &raises, &ads), "psi is not an exact highest vector");
        for (yi, ymod) in y_space.kernel_mod_p.iter().enumerate() {
            let y = integer_vector(ymod, p);
            let exact = is_highest_exact(&y_space, &y, &raises, &ads);
            let prod = pairing_product(&psi_space, &psi, &y_space, &y);
            let mut entries: Vec<_> = prod.iter().collect();
            entries.sort();
            println!(
                "  y[{yi}]: exact highest vector {exact}, max |entry| {}, psi.y at x0 has {} nonzero exact Lambda^5 coefficients",
                y.iter().map(|x| x.abs()).max().unwrap_or(0),
                entries.len()
            );
            for (letters, c) in entries.iter().take(11) {
                println!("    {:?} -> {}", letters, c);
            }
        }
    }
}
