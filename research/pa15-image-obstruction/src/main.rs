//! Frozen degree-16 PA15 target-image obstruction, not the degree-17 coupled system.
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, env, fs, path::Path, time::Instant};
const P: [u64; 3] = [1073741783, 1073741723, 1073741719];
const ROWS: usize = 10560;
const CURL: usize = 1760;
const N: usize = 15;
const BASIS_SHA: &str = "2f008f49e78fa0e0f7615d60948e1ab31a5a11e38653d81fbfdc419309034707";
const GAMMA_SHA: &str = "93f4200583654637e547ab699042b0c6d6550b9dceac18f834b0b409043ae1d1";
const MANIFEST_SHA: &str = "2560852e2d309e57532b88a74dcb44f183ed84188e5677148b6d3915c66f9d3e";
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
struct Z {
    r: u64,
    i: u64,
}
const ZERO: Z = Z { r: 0, i: 0 };
const ONE: Z = Z { r: 1, i: 0 };
fn pow(mut a: u64, mut n: u64, p: u64) -> u64 {
    let mut r = 1;
    while n != 0 {
        if n & 1 != 0 {
            r = r * a % p;
        }
        a = a * a % p;
        n >>= 1;
    }
    r
}
fn res(x: i64, p: u64) -> u64 {
    x.rem_euclid(p as i64) as u64
}
impl Z {
    fn add(self, b: Self, p: u64) -> Self {
        Self {
            r: (self.r + b.r) % p,
            i: (self.i + b.i) % p,
        }
    }
    fn sub(self, b: Self, p: u64) -> Self {
        Self {
            r: (self.r + p - b.r) % p,
            i: (self.i + p - b.i) % p,
        }
    }
    fn mul(self, b: Self, p: u64) -> Self {
        Self {
            r: (self.r * b.r % p + p - self.i * b.i % p) % p,
            i: (self.r * b.i + self.i * b.r) % p,
        }
    }
    fn scale(self, b: i64, p: u64) -> Self {
        self.mul(Self { r: res(b, p), i: 0 }, p)
    }
    fn inv(self, p: u64) -> Self {
        assert_ne!(self, ZERO);
        let n = (self.r * self.r + self.i * self.i) % p;
        assert_ne!(n, 0);
        let inv = pow(n, p - 2, p);
        let z = Self {
            r: self.r * inv % p,
            i: (p - self.i) * inv % p,
        };
        assert_eq!(self.mul(z, p), ONE);
        z
    }
}
fn hash(raw: &[u8]) -> String {
    format!("{:x}", Sha256::digest(raw))
}
fn read_bound(path: &Path, sha: &str) -> Vec<u8> {
    let b = fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    assert_eq!(hash(&b), sha, "input hash mismatch: {}", path.display());
    b
}
fn u32at(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(b[at..at + 4].try_into().unwrap())
}
fn u64at(b: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(b[at..at + 8].try_into().unwrap())
}
fn basis(raw: &[u8]) -> Vec<Vec<Vec<Z>>> {
    assert_eq!(raw.len(), 21704);
    assert_eq!(&raw[..8], b"Q1PAKR2\0");
    for (at, value) in [(8, 2), (12, 30), (16, 10560), (20, 15)] {
        assert_eq!(u32at(raw, at), value);
    }
    assert_eq!(u64at(raw, 96), 450);
    let mut out = vec![vec![vec![ZERO; 30]; N]; 3];
    let free: Vec<_> = (0..N).map(|w| u32at(raw, 36 + 4 * w) as usize).collect();
    assert_eq!(free.iter().copied().collect::<BTreeSet<_>>().len(), N);
    assert!(free.iter().all(|&x| x < 30));
    for s in 0..3 {
        for v in 0..N {
            for c in 0..30 {
                let q = (v * 30 + c) * 2;
                let mut lane = [0u64; 2];
                for k in 0..2 {
                    let num = u64at(raw, 104 + 8 * (q + k)) as i64;
                    let den = u64at(raw, 104 + 7200 + 8 * (q + k));
                    assert_ne!(den, 0);
                    assert_ne!(den % P[s], 0);
                    lane[k] = res(num, P[s]) * pow(den % P[s], P[s] - 2, P[s]) % P[s];
                }
                out[s][v][c] = Z {
                    r: lane[0],
                    i: lane[1],
                };
            }
            for w in 0..N {
                assert_eq!(out[s][v][free[w]], if v == w { ONE } else { ZERO });
            }
        }
    }
    out
}
// A0=-2 A_Eq3.1g. Transpose below is algebraic transpose, not a Lorentz adjoint.
struct Target {
    entries: Vec<(usize, usize, i64)>,
}
impl Target {
    fn from_gamma(raw: &[u8]) -> Self {
        assert_eq!(raw.len(), 12304);
        assert_eq!(&raw[..8], b"SDFOCKV1");
        let g = &raw[16..16 + 11 * 1024];
        // Certify the real signed gamma convention before constructing A0.
        for a in 0..11 {
            for b in 0..11 {
                for r in 0..32 {
                    for c in 0..32 {
                        let mut sum = 0i64;
                        for k in 0..32 {
                            sum += (g[a * 1024 + r * 32 + k] as i8 as i64)
                                * (g[b * 1024 + k * 32 + c] as i8 as i64)
                                + (g[b * 1024 + r * 32 + k] as i8 as i64)
                                    * (g[a * 1024 + k * 32 + c] as i8 as i64);
                        }
                        assert_eq!(
                            sum,
                            if a == b && r == c {
                                if a == 0 {
                                    -2
                                } else {
                                    2
                                }
                            } else {
                                0
                            }
                        );
                    }
                }
            }
        }
        let pairs: Vec<_> = (0..11)
            .flat_map(|a| (a + 1..11).map(move |b| (a, b)))
            .collect();
        let mut pair_index = [[0usize; 11]; 11];
        let mut pg = vec![vec![vec![0i64; 32]; 32]; 55];
        for (n, &(a, b)) in pairs.iter().enumerate() {
            pair_index[a][b] = n;
            for r in 0..32 {
                for c in 0..32 {
                    for k in 0..32 {
                        pg[n][r][c] += (if a == 0 { -1 } else { 1 })
                            * (g[a * 1024 + r * 32 + k] as i8 as i64)
                            * (g[b * 1024 + k * 32 + c] as i8 as i64);
                    }
                }
            }
        }
        let mut entries = Vec::new();
        let mut four = 0;
        for a in 0..11 {
            for b in a + 1..11 {
                for c in b + 1..11 {
                    for d in c + 1..11 {
                        let q = [a, b, c, d];
                        for u in 0..4 {
                            for v in u + 1..4 {
                                let rest: Vec<_> =
                                    (0..4).filter(|&j| j != u && j != v).map(|j| q[j]).collect();
                                let seq = [q[u], q[v], rest[0], rest[1]];
                                let inversions = (0..4)
                                    .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
                                    .filter(|&(i, j)| seq[i] > seq[j])
                                    .count();
                                let sign = if inversions % 2 == 0 { 1 } else { -1 };
                                let fp = pair_index[q[u]][q[v]];
                                let sp = pair_index[rest[0]][rest[1]];
                                for alpha in 0..32 {
                                    for spin in 0..32 {
                                        let coef = sign * pg[fp][alpha][spin];
                                        if coef != 0 {
                                            entries.push((
                                                alpha * 330 + four,
                                                sp * 32 + spin,
                                                coef,
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                        four += 1;
                    }
                }
            }
        }
        assert_eq!(four, 330);
        Self { entries }
    }
    fn exact(&self, x: &[i64], transpose: bool) -> Vec<i64> {
        assert_eq!(x.len(), if transpose { ROWS } else { CURL });
        let mut y = vec![0i64; if transpose { CURL } else { ROWS }];
        for &(r, c, v) in &self.entries {
            let (to, from) = if transpose { (c, r) } else { (r, c) };
            y[to] += v * x[from];
        }
        y
    }
    fn gram_exact(&self, x: &[i64]) -> Vec<i64> {
        self.exact(&self.exact(x, false), true)
    }
    fn certify_inverse(&self) -> usize {
        let mut mutations = 0;
        for j in 0..CURL {
            let mut x = vec![0; CURL];
            x[j] = 1;
            let gx = self.gram_exact(&x);
            let g2x = self.gram_exact(&gx);
            let g3x = self.gram_exact(&g2x);
            for k in 0..CURL {
                assert_eq!(g3x[k] - 321 * g2x[k] + 24444 * gx[k], 381024 * x[k]);
                mutations += usize::from(g3x[k] - 321 * g2x[k] + 24443 * gx[k] != 381024 * x[k]);
            }
        }
        assert!(mutations > 0);
        mutations
    }
    fn modular(&self, x: &[Z], transpose: bool, p: u64) -> Vec<Z> {
        assert_eq!(x.len(), if transpose { ROWS } else { CURL });
        let len = if transpose { CURL } else { ROWS };
        let mut real = vec![0i64; len];
        let mut imag = vec![0i64; len];
        for &(r, c, v) in &self.entries {
            let (to, from) = if transpose { (c, r) } else { (r, c) };
            real[to] += v * x[from].r as i64;
            imag[to] += v * x[from].i as i64;
        }
        (0..len)
            .map(|i| Z {
                r: res(real[i], p),
                i: res(imag[i], p),
            })
            .collect()
    }
    fn obstruction(&self, y: &[Z], p: u64) -> Vec<Z> {
        let z = self.modular(y, true, p);
        let gz = self.modular(&self.modular(&z, false, p), true, p);
        let g2z = self.modular(&self.modular(&gz, false, p), true, p);
        let x: Vec<_> = (0..CURL)
            .map(|j| {
                g2z[j]
                    .sub(gz[j].scale(321, p), p)
                    .add(z[j].scale(24444, p), p)
            })
            .collect();
        let forward = self.modular(&x, false, p);
        y.iter()
            .zip(forward)
            .map(|(&a, b)| a.scale(381024, p).sub(b, p))
            .collect()
    }
}
#[derive(Clone, Serialize)]
struct Witness {
    archive: usize,
    mask: u32,
    free: u32,
    dg4: usize,
    values: Vec<Z>,
}
#[derive(Default)]
struct Accumulator {
    pivots: Vec<usize>,
    echelon: Vec<Vec<Z>>,
    witness: Vec<Witness>,
}
impl Accumulator {
    fn push(&mut self, w: Witness, p: u64) {
        let mut row = w.values.clone();
        assert_eq!(row.len(), N);
        for (k, &pivot) in self.pivots.iter().enumerate() {
            let f = row[pivot];
            for j in 0..N {
                row[j] = row[j].sub(f.mul(self.echelon[k][j], p), p);
            }
        }
        if let Some(pivot) = row.iter().position(|&x| x != ZERO) {
            let inv = row[pivot].inv(p);
            for x in &mut row {
                *x = x.mul(inv, p);
            }
            self.pivots.push(pivot);
            self.echelon.push(row);
            self.witness.push(w);
        }
    }
    fn nullspace(&self, p: u64) -> Vec<Vec<Z>> {
        let mut out = Vec::new();
        for free in 0..N {
            if self.pivots.contains(&free) {
                continue;
            }
            let mut x = vec![ZERO; N];
            x[free] = ONE;
            for k in (0..self.pivots.len()).rev() {
                let pivot = self.pivots[k];
                let mut sum = ZERO;
                for j in pivot + 1..N {
                    sum = sum.add(self.echelon[k][j].mul(x[j], p), p);
                }
                x[pivot] = ZERO.sub(sum, p);
            }
            for row in &self.echelon {
                let sum = row
                    .iter()
                    .zip(&x)
                    .fold(ZERO, |z, (&a, &b)| z.add(a.mul(b, p), p));
                assert_eq!(sum, ZERO);
            }
            out.push(x);
        }
        out
    }
}
fn determinant(mut a: Vec<Vec<Z>>, p: u64) -> (usize, Z) {
    let mut rank = 0;
    let mut d = ONE;
    for col in 0..N {
        let Some(pivot) = (rank..a.len()).find(|&r| a[r][col] != ZERO) else {
            continue;
        };
        if rank != pivot {
            a.swap(rank, pivot);
            d = ZERO.sub(d, p);
        }
        let value = a[rank][col];
        d = d.mul(value, p);
        let inv = value.inv(p);
        for j in col..N {
            a[rank][j] = a[rank][j].mul(inv, p);
        }
        for r in 0..a.len() {
            if r == rank {
                continue;
            }
            let f = a[r][col];
            for j in col..N {
                a[r][j] = a[r][j].sub(f.mul(a[rank][j], p), p);
            }
        }
        rank += 1;
    }
    (rank, if rank == N { d } else { ZERO })
}
fn archive_y(
    raw: &[u8],
    mask: u32,
    free: u32,
    basis: &[Vec<Vec<Z>>],
) -> (Vec<Vec<Vec<Z>>>, usize, Vec<Vec<Z>>) {
    assert_eq!(&raw[..8], b"Q1RPLV1\0");
    assert_eq!(u32at(raw, 8), 1);
    assert_eq!(u32at(raw, 12), 0);
    assert_eq!(mask.count_ones(), 16);
    assert!(free < 32);
    let count = u64at(raw, 16) as usize;
    let runs = u64at(raw, 24) as usize;
    let offsets = 96 + count.checked_mul(56).unwrap();
    let rows = offsets + (runs + 1).checked_mul(8).unwrap();
    assert_eq!(rows + runs.checked_mul(40).unwrap(), raw.len());
    assert_eq!(
        hash(&raw[96..]),
        raw[32..64]
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>()
    );
    assert_eq!(
        hash(&raw[rows..]),
        raw[64..96]
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>()
    );
    assert_eq!(u64at(raw, offsets), 0);
    assert_eq!(u64at(raw, offsets + 8 * runs), count as u64);
    let mut y = vec![vec![vec![ZERO; ROWS]; N]; 3];
    let mut seen = BTreeSet::new();
    let mut pa_runs = 0;
    let mut positive_control = vec![vec![ZERO; ROWS]; 3];
    for run in 0..runs {
        let at = rows + 40 * run;
        let key = u64at(raw, at);
        let col = u32at(raw, at + 8) as usize;
        assert_eq!(u32at(raw, at + 12), 0);
        assert!(col < 87);
        assert_eq!(key >> 61, 6);
        assert_eq!(((key >> 19) & 0xffffffff) as u32, mask);
        assert_eq!(((key >> 14) & 31) as u32, free);
        let row = (key & 0x3fff) as usize;
        assert!(row < ROWS);
        assert!(seen.insert((row, col)));
        let start = u64at(raw, offsets + 8 * run) as usize;
        let end = u64at(raw, offsets + 8 * (run + 1)) as usize;
        assert!(start <= end && end <= count);
        let mut sums = [ZERO; 3];
        for k in start..end {
            let ca = 96 + 56 * k;
            assert_eq!(u64at(raw, ca), key);
            assert_eq!(u32at(raw, ca + 8) as usize, col);
            assert_eq!(u32at(raw, ca + 12), 0);
            for s in 0..3 {
                let z = Z {
                    r: u32at(raw, ca + 16 + s * 8) as u64,
                    i: u32at(raw, ca + 20 + s * 8) as u64,
                };
                assert!(z.r < P[s] && z.i < P[s]);
                sums[s] = sums[s].add(z, P[s]);
            }
        }
        for s in 0..3 {
            assert_eq!(
                sums[s],
                Z {
                    r: u32at(raw, at + 16 + s * 8) as u64,
                    i: u32at(raw, at + 20 + s * 8) as u64
                }
            );
        }
        if col == 30 {
            for s in 0..3 {
                positive_control[s][row] = sums[s];
            }
        }
        if col >= 30 {
            continue;
        }
        pa_runs += 1;
        for s in 0..3 {
            for v in 0..N {
                y[s][v][row] = y[s][v][row].add(sums[s].mul(basis[s][v][col], P[s]), P[s]);
            }
        }
    }
    (y, pa_runs, positive_control)
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(
        args.len(),
        5,
        "usage: TOOL INPUT_ROOT BASIS MANIFEST NEW_OUTPUT_DIRECTORY"
    );
    let root = Path::new(&args[1]);
    let out = Path::new(&args[4]);
    assert!(!out.exists(), "output directory already exists");
    let start = Instant::now();
    let n = basis(&read_bound(Path::new(&args[2]), BASIS_SHA));
    let manifest = read_bound(Path::new(&args[3]), MANIFEST_SHA);
    let gamma_path = root
        .join("results/universal_covariant_inventory/direct_spinor_superderivative_gamma_v1.bin");
    let a = Target::from_gamma(&read_bound(&gamma_path, GAMMA_SHA));
    eprintln!(
        "certifying complete integer inverse identity on {CURL} basis vectors, entries={}",
        a.entries.len()
    );
    let mutations = a.certify_inverse();
    eprintln!("complete inverse identity passed; mutation coordinates={mutations}");
    let mut acc: [Accumulator; 3] = std::array::from_fn(|_| Accumulator::default());
    let mut receipts = Vec::new();
    let mut positive_control_nonzero = [0usize; 3];
    let text = String::from_utf8(manifest).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("PA15_ARCHIVES_V1"));
    for line in lines {
        let t: Vec<_> = line.split('\t').collect();
        assert_eq!(t.len(), 6);
        let ordinal = t[0].parse::<usize>().unwrap();
        let mask = t[1].parse::<u32>().unwrap();
        let free = t[2].parse::<u32>().unwrap();
        let raw = read_bound(&root.join(t[5]), t[4]);
        assert_eq!(raw.len(), t[3].parse::<usize>().unwrap());
        let (y, pa_runs, control) = archive_y(&raw, mask, free, &n);
        let mut nonzero = [0usize; 3];
        let mut control_nonzero = [0usize; 3];
        for s in 0..3 {
            control_nonzero[s] = control[s].iter().filter(|&&z| z != ZERO).count();
            positive_control_nonzero[s] += control_nonzero[s];
            assert!(
                a.obstruction(&control[s], P[s]).iter().all(|&z| z == ZERO),
                "archived Ppsi column30 is not in the reconstructed target image"
            );
            let obstructions: Vec<_> = y[s].iter().map(|v| a.obstruction(v, P[s])).collect();
            for row in 0..ROWS {
                let values: Vec<_> = (0..N).map(|v| obstructions[v][row]).collect();
                nonzero[s] += usize::from(values.iter().any(|&z| z != ZERO));
                if acc[s].pivots.len() < N {
                    acc[s].push(
                        Witness {
                            archive: ordinal,
                            mask,
                            free,
                            dg4: row,
                            values,
                        },
                        P[s],
                    );
                }
            }
        }
        let ranks: Vec<_> = acc.iter().map(|x| x.pivots.len()).collect();
        eprintln!("archive={ordinal} PA_runs={pa_runs} ranks={ranks:?}");
        receipts.push(serde_json::json!({"ordinal":ordinal,"mask":mask,"free":free,"sha256":t[4],"path":t[5],"pa_runs":pa_runs,"nonzero_obstruction_rows":nonzero,"accumulated_ranks":ranks,"ppsi_column30_nonzero_coordinates":control_nonzero,"ppsi_column30_obstruction_residuals":[0,0,0]}));
        if acc.iter().all(|x| x.pivots.len() == N) {
            break;
        }
    }
    let mut lanes = Vec::new();
    for s in 0..3 {
        let rows: Vec<_> = acc[s].witness.iter().map(|w| w.values.clone()).collect();
        let (rank, det) = determinant(rows.clone(), P[s]);
        assert_eq!(rank, acc[s].pivots.len());
        let mut mutated = rows;
        if rank == N {
            mutated[N - 1] = mutated[0].clone();
            assert_eq!(determinant(mutated, P[s]).0, N - 1);
            assert_ne!(det, ZERO);
        }
        lanes.push(serde_json::json!({"prime":P[s],"rank":rank,"determinant":det,"duplicate_row_rank":if rank==N{Some(N-1)}else{None},"nullspace":acc[s].nullspace(P[s]),"witness":acc[s].witness}));
    }
    let excluded = acc.iter().all(|a| a.pivots.len() == N);
    assert!(positive_control_nonzero.iter().all(|&n| n > 0));
    let report = serde_json::json!({"schema":"pa15-degree16-target-image-obstruction-rust-v2","passed":true,"candidate_dimension":N,"all_three_fields_exclude":excluded,
        "equation":"Y_N z = A_Eq3.1g t, with arbitrary t in k^1760 at each frozen degree-16 interval",
        "obstruction":"381024 Y_N - A0 (G^2 - 321 G + 24444 I) A0^T Y_N; G=A0^T A0; A0=-2 A_Eq3.1g",
        "integer_inverse_identity":{"basis_vectors":CURL,"residuals":0,"constant_mutation_nonzero_coordinates":mutations,"a0_entries":a.entries.len()},
        "positive_control":{"archived_column":30,"nonzero_coordinates":positive_control_nonzero,"obstruction_residuals":[0,0,0]},
        "basis_sha256":BASIS_SHA,"gamma_sha256":GAMMA_SHA,"manifest_sha256":MANIFEST_SHA,"archives":receipts,"fields":lanes,
        "source_sha256":hash(include_bytes!("main.rs")),"wall_seconds":start.elapsed().as_secs_f64(),
        "boundary":"Degree-16 necessary target-image condition on the frozen PA15 span. Modular factor runs replayed; rational interpretation inherited from the pinned archive authority. Not the summed degree-17 condition, not the full q2 coupled system, not a parent-completeness theorem."});
    fs::create_dir_all(out).unwrap();
    fs::write(
        out.join("report.json"),
        serde_json::to_vec_pretty(&report).unwrap(),
    )
    .unwrap();
    println!(
        "all_three_fields_exclude={excluded} wall_seconds={:.3}",
        start.elapsed().as_secs_f64()
    );
}
#[cfg(test)]
mod tests {
    use super::*;
    fn witness(values: Vec<Z>) -> Witness {
        Witness {
            archive: 0,
            mask: 0,
            free: 0,
            dg4: 0,
            values,
        }
    }
    #[test]
    fn gaussian_inverse() {
        for p in P {
            assert_eq!(p % 4, 3);
            for z in [ONE, Z { r: 2, i: 3 }, Z { r: 0, i: 1 }] {
                assert_eq!(z.mul(z.inv(p), p), ONE);
            }
        }
    }
    #[test]
    fn combinations_not_individual_columns() {
        let mut a = Accumulator::default();
        let mut r = vec![ZERO; N];
        r[0] = ONE;
        r[1] = ONE.scale(-1, P[0]);
        a.push(witness(r), P[0]);
        assert_eq!(a.nullspace(P[0]).len(), 14);
        assert_eq!(a.nullspace(P[0])[0][0], ONE);
    }
    #[test]
    fn identity_minor_and_duplicate() {
        let mut rows = vec![vec![ZERO; N]; N];
        for i in 0..N {
            rows[i][i] = ONE;
        }
        assert_eq!(determinant(rows.clone(), P[0]), (N, ONE));
        rows[N - 1] = rows[0].clone();
        assert_eq!(determinant(rows, P[0]).0, N - 1);
    }
    #[test]
    #[should_panic]
    fn malformed_candidate_rejected() {
        basis(&[0; 21704]);
    }
}
