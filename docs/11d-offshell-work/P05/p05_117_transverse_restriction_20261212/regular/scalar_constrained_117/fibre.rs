// Independent incidence calculation: representatives with 2 or 3 negatives.
// Complement is handled by separating even and odd polynomials.
const P: i64 = 1009;
fn labels(j: u32) -> Vec<u16> {
    (0..=u16::MAX).filter(|v| v.count_ones() == j).collect()
}
fn val(x: u16, a: u16) -> i64 {
    if (x & a).count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
struct Rows {
    piv: Vec<Option<Vec<i64>>>,
    dim: usize,
}
impl Rows {
    fn new(n: usize) -> Self {
        Self {
            piv: vec![None; n],
            dim: 0,
        }
    }
    fn add(&mut self, mut r: Vec<i64>) {
        let n = self.piv.len();
        assert_eq!(r.len(), n);
        for i in 0..n {
            let a = r[i].rem_euclid(P);
            if a == 0 {
                continue;
            }
            if let Some(b) = &self.piv[i] {
                for (x, y) in r[i..].iter_mut().zip(&b[i..]) {
                    *x -= a * y;
                }
            } else {
                let inv = (1..P).find(|&x| x * a % P == 1).unwrap();
                for x in &mut r[i..] {
                    *x = (*x * inv).rem_euclid(P);
                }
                self.piv[i] = Some(r);
                self.dim += 1;
                return;
            }
        }
    }
}
fn census(x: &[u16], high: u32) -> (Vec<usize>, usize) {
    let mut out = vec![];
    let mut b = [Rows::new(x.len()), Rows::new(x.len())];
    for j in 0..=high {
        let m = &mut b[(j % 2) as usize];
        let start = m.dim;
        for a in labels(j) {
            if m.dim == x.len() {
                break;
            }
            m.add(x.iter().map(|&s| val(s, a)).collect());
        }
        out.push(m.dim - start);
    }
    assert!(b.iter().all(|r| r.dim == x.len()));
    let wt = out.iter().enumerate().map(|(j, d)| j * d).sum();
    println!("slices size {}: layers {out:?}, t-weight {wt}", 2 * x.len());
    (out, wt)
}
fn main() {
    let x2 = labels(2);
    let x3 = labels(3);
    let x = [&x2[..], &x3[..]].concat();
    let (g2, w2) = census(&x2, 3);
    let (g3, w3) = census(&x3, 4);
    let (g, w) = census(&x, 5);
    assert_eq!(g2, [1, 16, 119, 104]);
    assert_eq!(g3, [1, 16, 119, 544, 440]);
    assert_eq!(g, [1, 16, 120, 560, 559, 104]);
    let e: Vec<_> = g
        .iter()
        .enumerate()
        .map(|(i, n)| n - g2.get(i).unwrap_or(&0))
        .collect();
    assert_eq!(e, [0, 0, 1, 456, 559, 104]);
    let h: Vec<i64> = x
        .iter()
        .map(|&s| labels(1).iter().map(|&i| val(s, i)).sum())
        .collect();
    let mut even = Rows::new(x.len());
    let mut odd = Rows::new(x.len());
    for j in 0..4 {
        let b = if j % 2 == 0 { &mut even } else { &mut odd };
        for a in labels(j) {
            b.add(x.iter().map(|&s| val(s, a)).collect());
        }
    }
    let low = odd.dim;
    for a in labels(1) {
        odd.add(
            x.iter()
                .zip(&h)
                .map(|(&s, u)| val(s, a) * (u * u - 144))
                .collect(),
        );
    }
    assert_eq!(odd.dim, low);
    for a in labels(2) {
        odd.add(
            x.iter()
                .zip(&h)
                .map(|(&s, u)| val(s, a) * u * (u * u - 100))
                .collect(),
        );
    }
    assert_eq!(odd.dim - low, 104);
    let low = even.dim;
    for a in labels(3) {
        even.add(x.iter().zip(&h).map(|(&s, u)| val(s, a) * u).collect());
    }
    assert_eq!(even.dim - low, 559);
    for (&s, u) in x.iter().zip(&h) {
        assert_eq!(u * u - 144, if s.count_ones() == 2 { 0 } else { -44 });
        assert_ne!(u * u + 144, 0);
    }
    let idx = w - w2 - w3;
    assert_eq!(idx, 2 * 240);
    let b = 65536usize;
    let head = (e[2] + e[3] - 16 * e[2]) * b;
    let soc = e[5] * b;
    let upper = soc + 16 * 256;
    assert!(head > upper);
    println!(
        "E layers {e:?}; h:G3->G4 559; h^3:G2->G5 104; delta index {}",
        idx / 2 * b
    );
    println!(
        "E head >= {head}; E socle {soc}; J socle <= {upper}; pairing corank >= {}",
        256 * (head - upper).div_ceil(17 * 256)
    );
    let old = include_str!("../special/support.log");
    assert!(old.contains("dual mask 65287, nonzero -15795664071732294499833728356976368272408576/458961804539403569549767"));
    let mut m = 65287u16;
    for i in 3..=7 {
        assert_eq!(m >> i & 1, 0);
        m |= 1 << i;
    }
    assert_eq!(m, u16::MAX);
    println!(
        "old five-label survivor 3..7: {:04x} -> {m:04x}; new fifth radical power zero",
        65287u16
    );
}
