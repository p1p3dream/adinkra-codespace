// Split B4 calculation. The 432 is the K=1/2 block of vector tensor X*.
// A vector is a list of occupied entries across X tensor (X* + vector tensor X*).
use std::{collections::BTreeMap, fs, io::BufRead};
#[cfg(small)]
const P: i64 = 65521;
#[cfg(not(small))]
const P: i64 = 65537;
const N: usize = 128;
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
const CRE: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
const ETA: [i64; 9] = [1, 1, -1, 1, -1, 1, -1, 1, -1];
fn inv(x: i64) -> i64 {
    let mut a = x.rem_euclid(P);
    let mut b = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 == 1 {
            b = b * a % P
        }
        a = a * a % P;
        n /= 2
    }
    assert!(b != 0);
    b
}
type VecS = Vec<(usize, i64)>;
fn canon(mut a: VecS) -> VecS {
    a.sort_unstable_by_key(|x| x.0);
    let mut n = 0;
    for i in 0..a.len() {
        let (u, v) = a[i];
        if n != 0 && u == a[n - 1].0 {
            a[n - 1].1 += v
        } else {
            a[n] = (u, v);
            n += 1
        }
    }
    a.truncate(n);
    a.retain_mut(|(_, v)| {
        *v = v.rem_euclid(P);
        *v != 0
    });
    a
}
fn axpy(a: &mut VecS, x: i64, b: &VecS) {
    a.extend(b.iter().map(|&(k, v)| (k, v * x % P)))
}
fn linear(x: i64, a: &VecS, y: i64, b: &VecS) -> VecS {
    let mut z = vec![];
    axpy(&mut z, x, a);
    axpy(&mut z, y, b);
    canon(z)
}
fn index(t: usize, r: usize, c: usize) -> usize {
    (t * N + r) * N + c
}
fn decode(k: usize) -> (usize, usize, usize) {
    (k / N / N, k / N % N, k % N)
}
fn mask(i: usize) -> usize {
    2 * i + (i.count_ones() as usize & 1)
}
fn q(i: usize, m: usize) -> (usize, i64) {
    let k = CRE.iter().position(|&a| a == i || a + i == 15).unwrap();
    let b = 1 << k;
    let s = if (m & (b - 1)).count_ones() % 2 == 1 {
        -1
    } else {
        1
    };
    (
        m ^ b,
        if CRE[k] == i {
            if m & b == 0 {
                s
            } else {
                0
            }
        } else {
            if m & b != 0 {
                2 * H[i] * s
            } else {
                0
            }
        },
    )
}
fn pair(f: usize, g: usize) -> VecS {
    (0..N)
        .filter_map(|i| {
            let (u, a) = q(g, mask(i));
            let (v, b) = q(f, u);
            (a * b != 0).then_some((index(0, v / 2, i), a * b))
        })
        .collect()
}
struct Op {
    cols: Vec<VecS>,
    rows: Vec<VecS>,
}
impl Op {
    fn make(s: VecS) -> Self {
        let mut z = Self {
            cols: vec![vec![]; N],
            rows: vec![vec![]; N],
        };
        for (k, v) in canon(s) {
            let (t, i, j) = decode(k);
            assert_eq!(t, 0);
            z.cols[j].push((i, v));
            z.rows[i].push((j, v));
        }
        z
    }
    fn left(&self, x: &VecS) -> VecS {
        let mut out = vec![];
        for &(k, v) in x {
            let (t, i, j) = decode(k);
            for &(r, w) in &self.cols[i] {
                out.push((index(t, r, j), v * w));
            }
        }
        canon(out)
    }
}
struct Plane {
    a: usize,
    b: usize,
    j: Op,
}
fn generators(raw: &[u8]) -> Vec<Plane> {
    let entry = |g, i, j| {
        let t: usize = 72 + 2 * (1024 * g + 32 * i + j);
        i16::from_le_bytes([raw[t], raw[t + 1]]) as i64
    };
    let frame = |a: usize, i: usize, j: usize| {
        if a == 0 {
            entry(0, i, j)
        } else {
            let u = (a + 3) / 2;
            entry(u, i, j) + ETA[a] * entry(u + 5, i, j)
        }
    };
    let mut ops = vec![];
    for a in 0..8 {
        for b in a + 1..9 {
            let mut s = vec![];
            for i in 0..16 {
                for j in 0..16 {
                    let v = (0..32)
                        .map(|k| frame(b, i, k) * frame(a, k, j))
                        .sum::<i64>();
                    if v != 0 {
                        axpy(&mut s, H[j] * v * inv(8), &pair(i, 15 - j))
                    }
                }
            }
            ops.push(Plane {
                a,
                b,
                j: Op::make(s),
            });
        }
    }
    ops
}
// Apply 2K where K[A]_a = eta_a sum_b A_b J_ab.
fn k2(g: &[Plane], x: &VecS) -> VecS {
    let mut z = vec![];
    for &(k, v) in x {
        let (t, i, j) = decode(k);
        assert_ne!(t, 0);
        for h in g {
            let (a, s) = if t == 1 + h.b {
                (h.a, 1)
            } else if t == 1 + h.a {
                (h.b, -1)
            } else {
                continue;
            };
            for &(c, w) in &h.j.rows[j] {
                z.push((index(a + 1, i, c), 2 * s * ETA[a] * v * w));
            }
        }
    }
    canon(z)
}
fn y(g: &[Plane], mut x: VecS) -> VecS {
    for m in [17, 8, -3] {
        x = linear(1, &k2(g, &x), -m, &x)
    }
    x = linear(inv(448), &x, 0, &vec![]);
    assert_eq!(x, k2(g, &x));
    x
}
fn cas(g: &[Plane], x: &VecS, d4: bool) -> VecS {
    let mut z = vec![];
    for h in g {
        if d4 && h.a == 0 {
            continue;
        }
        let act = |u: &VecS| {
            let mut out = h.j.left(u);
            for &(k, v) in u {
                let (t, i, j) = decode(k);
                for &(c, w) in &h.j.rows[j] {
                    out.push((index(t, i, c), -v * w));
                }
                if t == 1 + h.a {
                    out.push((index(1 + h.b, i, j), ETA[h.a] * v))
                }
                if t == 1 + h.b {
                    out.push((index(1 + h.a, i, j), -ETA[h.b] * v))
                }
            }
            canon(out)
        };
        axpy(&mut z, -ETA[h.a] * ETA[h.b], &act(&act(x)));
    }
    canon(z)
}
fn sources(g: &[Plane]) -> [VecS; 4] {
    let one = (0..N).map(|i| (index(0, i, i), 1)).collect::<VecS>();
    let mut c8 = vec![];
    for h in g {
        if h.a > 0 {
            axpy(&mut c8, -ETA[h.a] * ETA[h.b], &h.j.left(&h.j.left(&one)))
        }
    }
    // D=(3-4 C8/7) on X. C8 on the eights is 7 and on the 56s is 15.
    let d = linear(3, &one, -4 * inv(7), &canon(c8));
    let sign = |a| {
        (0..N)
            .map(|i| {
                (
                    index(1 + a, i, i),
                    if (mask(i) & 225).count_ones() % 2 == 0 {
                        1
                    } else {
                        P - 1
                    },
                )
            })
            .collect::<VecS>()
    };
    let w = linear(1, &d, 1, &y(g, sign(0)));
    let mut chan = [vec![], vec![]];
    let table = [
        [
            (7, 1),
            (7, -1),
            (11, -1),
            (11, 1),
            (13, 1),
            (13, -1),
            (14, -1),
            (14, 1),
        ],
        [
            (8, 1),
            (8, 1),
            (4, 1),
            (4, 1),
            (2, 1),
            (2, 1),
            (1, 1),
            (1, 1),
        ],
    ];
    for h in &g[..8] {
        let a = h.b;
        assert_eq!(h.a, 0);
        let mut u = h.j.left(&one);
        let mut dj = vec![];
        for &(k, v) in &d {
            let (_, i, j) = decode(k);
            for &(c, b) in &h.j.rows[j] {
                dj.push((index(0, i, c), v * b))
            }
        }
        axpy(&mut u, inv(4), &linear(1, &h.j.left(&d), -1, &canon(dj)));
        let xx = linear(2, &canon(u), 0, &vec![]);
        let yy = y(g, linear(inv(2), &sign(a), 1, &h.j.left(&sign(0))));
        let m = linear(1, &xx, 1, &yy);
        for k in 0..2 {
            let (j, v) = table[k][a - 1];
            axpy(&mut chan[k], v, &Op::make(pair(15 * k, j)).left(&m));
        }
    }
    let [a, b] = chan;
    [one, w, canon(a), canon(b)]
}
fn bank(data: &[u8], s: &[VecS; 4]) -> BTreeMap<usize, VecS> {
    let mut z = BTreeMap::from([(22, s[1].clone()), (49, s[2].clone()), (50, s[3].clone())]);
    let le = |p: usize| i32::from_le_bytes(data[p..p + 4].try_into().unwrap()) as i64;
    assert_eq!(le(0), 22);
    let mut p = 4;
    for i in 0..22 {
        let count = le(p);
        p += 4;
        let mut mat = vec![];
        for _ in 0..count {
            mat.push((
                index(0, data[p] as usize / 2, data[p + 1] as usize / 2),
                le(p + 2),
            ));
            p += 6
        }
        let m = Op::make(mat);
        for (v, j) in s.iter().zip([i, 27 + i, 51 + 2 * i, 52 + 2 * i]) {
            z.insert(j, m.left(v));
        }
    }
    assert_eq!(p, data.len());
    assert_eq!(z.len(), 91);
    z
}
type Row = Vec<i64>;
// Column-first, rightmost pivot elimination with full back reduction.
fn reduce(a: &mut [Row]) -> Vec<usize> {
    let mut piv = vec![];
    let mut n = 0;
    for j in (0..a[0].len()).rev() {
        if let Some(k) = (n..a.len()).find(|&i| a[i][j] != 0) {
            a.swap(n, k);
            let c = inv(a[n][j]);
            for t in &mut a[n] {
                *t = *t * c % P
            }
            let pivot = a[n].clone();
            for (i, row) in a.iter_mut().enumerate() {
                let b = row[j];
                if b == 0 || i == n {
                    continue;
                }
                for (x, &y) in row.iter_mut().zip(&pivot) {
                    *x = (*x - b * y).rem_euclid(P)
                }
            }
            piv.push(j);
            n += 1;
        }
    }
    piv
}
fn reconstruct(vars: &Row, rows: &[Row]) -> Row {
    let mut out = vec![0; rows[0].len()];
    for (&a, row) in vars.iter().zip(rows) {
        if a == 0 {
            continue;
        }
        for (x, &y) in out.iter_mut().zip(row) {
            *x = (*x + a * y) % P;
        }
    }
    out
}
fn pullback(v: &Row, images: &[Row]) -> Row {
    images
        .iter()
        .map(|x| v.iter().zip(x).map(|(c, d)| c * d).sum::<i64>() % P)
        .collect()
}
fn main() {
    let arg: Vec<_> = std::env::args().collect();
    let g = generators(&fs::read(&arg[1]).unwrap());
    let s = sources(&g);
    println!("p={P} source sizes {:?}", s.each_ref().map(|x| x.len()));
    let b = bank(&fs::read(&arg[2]).unwrap(), &s);
    let codes = b.keys().copied().collect::<Vec<_>>();
    let cols = b.values().collect::<Vec<_>>();
    let mut table = BTreeMap::new();
    for (i, v) in cols.iter().enumerate() {
        for &(k, c) in *v {
            table.entry(k).or_insert_with(|| vec![0; 91])[i] = c
        }
    }
    let mut coords = table.keys().copied().collect::<Vec<_>>();
    let mut table = table.into_values().collect::<Vec<_>>();
    let piv = reduce(&mut table);
    assert_eq!(piv.len(), 50);
    table.truncate(50);
    println!(
        "bank rank 50 reverse pivot IDs {:?}",
        piv.iter().map(|&j| codes[j]).collect::<Vec<_>>()
    );
    let mut rows = vec![];
    let mut count = 0;
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let (key, v) = line.split_once('[').unwrap();
        let key = key
            .split_whitespace()
            .map(|k| k.parse::<u32>().unwrap())
            .collect::<Vec<_>>();
        let data = v
            .trim_end_matches(']')
            .split(',')
            .map(|x| x.trim().parse::<i64>().unwrap())
            .collect::<Row>();
        assert_eq!(data.len(), 95);
        let row = piv.iter().map(|&j| data[codes[j]]).collect::<Row>();
        let test = reconstruct(&row, &table);
        for (i, &id) in codes.iter().enumerate() {
            assert_eq!(test[i], data[id], "key {key:?}, column {id}")
        }
        if key[0] + 16 - key[2].count_ones() == 3 {
            rows.push(row)
        }
        count += 1;
    }
    assert_eq!((count, rows.len()), (131, 21));
    println!("all 131 x 91 archived entries pass, 21 count-three rows");
    let mut base = vec![];
    for &j in &piv {
        let v = cols[j];
        let ypart = v
            .iter()
            .copied()
            .filter(|(k, _)| *k >= N * N)
            .collect::<VecS>();
        assert_eq!(k2(&g, &ypart), ypart);
        base.push(v.clone());
    }
    let mut tensors = base.clone();
    for d4 in [false, true] {
        for v in &base {
            tensors.push(cas(&g, v, d4))
        }
    }
    tensors.push(s[0].clone());
    coords.extend(tensors.iter().flat_map(|v| v.iter().map(|x| x.0)));
    coords.sort_unstable();
    coords.dedup();
    // Right-side pivot block is the chosen original basis. All 101 extra columns must reduce globally.
    let mut a = vec![vec![0; 151]; coords.len()];
    for (j, v) in tensors.iter().enumerate() {
        for &(k, c) in v {
            let i = coords.binary_search(&k).unwrap();
            a[i][150 - j] = c;
        }
    }
    let inds = reduce(&mut a);
    assert_eq!(inds, (101..151).rev().collect::<Vec<_>>());
    let images = (50..151)
        .map(|j| (0..50).map(|i| a[i][150 - j]).collect::<Row>())
        .collect::<Vec<_>>();
    let (c9, c8) = (&images[..50], &images[50..100]);
    let unit = &images[100];
    for i in 0..50 {
        assert_eq!(reconstruct(&c9[i], c8), reconstruct(&c8[i], c9))
    }
    for c in [c9, c8] {
        assert_eq!(reconstruct(unit, c), vec![0; 50]);
    }
    println!("all 50 basis columns: 432 projector and both Casimirs closed, commuting, annihilate marked tensor");
    // Rectangular powers, independent of pivot choices in each stage.
    let mut test = rows.clone();
    let mut ranks = vec![];
    for depth in 0..=50 {
        let n = reduce(&mut test).len();
        ranks.push(n);
        test.truncate(n);
        if depth > 0 && ranks[depth - 1] == n {
            break;
        }
        let mut tmp = vec![];
        for u in &test {
            for c in [c9, c8] {
                tmp.push(pullback(u, c));
            }
        }
        test.extend(tmp);
    }
    println!("count-three dual span by total degree {ranks:?}");
    assert_eq!(test.len(), 49);
    for v in &test {
        assert_eq!(pullback(v, &[unit.clone()]), vec![0]);
    }
    assert!(unit.iter().any(|&x| x != 0));
    println!("kernel = marked line");
}
