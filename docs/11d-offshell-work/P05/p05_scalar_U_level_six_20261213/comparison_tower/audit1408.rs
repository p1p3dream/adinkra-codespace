use std::collections::{BTreeMap as M, HashMap};
type Triple = [u8; 3];
type Tensor = [u8; 5];
type W = [i8; 5];
type Pair = [i64; 2];
type State = (Triple, u32);
fn plus(mut a: W, b: W) -> W {
    for i in 0..5 {
        a[i] += b[i]
    }
    a
}
fn wt(k: &[u8]) -> W {
    std::array::from_fn(|j| {
        k.iter()
            .map(|i| if i & (1 << j) != 0 { 1 } else { -1 })
            .sum()
    })
}
fn exterior(mut m: u32) -> W {
    let mut w = [0; 5];
    while m != 0 {
        w = plus(w, wt(&[m.trailing_zeros() as u8]));
        m &= m - 1
    }
    w
}
fn raising(i: u8, j: u8) -> Option<u8> {
    if j == 4 {
        (i < 16).then_some(i | 16)
    } else {
        ((i >> j) & 3 == 2).then_some(i ^ (3 << j))
    }
}
fn eval(
    k: Tensor,
    w: &[u8],
    bank: &M<Tensor, Pair>,
    memo: &mut HashMap<(Tensor, Vec<u8>), Pair>,
) -> Pair {
    if w.is_empty() {
        return bank.get(&k).copied().unwrap_or_default();
    }
    if let Some(&v) = memo.get(&(k, w.to_vec())) {
        return v;
    }
    let mut out = [0; 2];
    for i in 0..5 {
        if let Some(u) = raising(k[i], *w.last().unwrap()) {
            let mut a = k;
            a[i] = u;
            a[1..].sort();
            let p = eval(a, &w[..w.len() - 1], bank, memo);
            for j in 0..2 {
                out[j] += p[j]
            }
        }
    }
    memo.insert((k, w.to_vec()), out);
    out
}
fn sign(m: u32) -> i64 {
    if m.count_ones() % 2 == 0 {
        1
    } else {
        -1
    }
}
fn op(m: u32, i: u8) -> Vec<(u32, i64)> {
    let mut y = vec![];
    let a = 1u32 << i;
    let b = 1u32 << (31 - i);
    if m & a != 0 {
        y.push((m ^ a, sign(m & (a - 1))))
    }
    if m & b == 0 {
        y.push((m ^ b, -sign((i & 10) as u32) * sign(m & (b - 1))))
    }
    y
}
type Image = M<(usize, u32), Pair>;
fn down((k, m): State) -> Vec<StateSign> {
    let mut a = vec![];
    for l in 0..3 {
        if k[l] >= 16 {
            let mut r = k;
            r[l] -= 16;
            r.sort();
            a.push(((r, m), 1));
        }
    }
    for j in 0..16 {
        let lo = 1 << j;
        let hi = lo << 16;
        if m & lo == 0 && m & hi != 0 {
            a.push(((k, m ^ hi ^ lo), sign((hi - 1) & m) * sign((lo - 1) & m)));
        }
    }
    a
}
type StateSign = (State, i64);
struct Read {
    bank: M<Tensor, Pair>,
    memo: HashMap<(Tensor, Vec<u8>), Pair>,
}
impl Read {
    fn run(&mut self, v: &[StateSign]) -> Image {
        let mut z = Image::new();
        let words = [vec![], vec![4], vec![4, 3], vec![4, 3, 4]];
        for &((k, m), s) in v {
            for j in 0..32 {
                for (y, c) in op(m, j) {
                    for i in 0..32 {
                        let mut p = [i, j, k[0], k[1], k[2]];
                        p[1..].sort();
                        let w = wt(&p);
                        if w[..3] != [3, 3, 1] {
                            continue;
                        }
                        let id = match (w[3], w[4]) {
                            (1, 1) => 0,
                            (1, -1) => 1,
                            (-1, 1) => 2,
                            (-1, -1) => 3,
                            _ => continue,
                        };
                        let a = eval(p, &words[id], &self.bank, &mut self.memo);
                        if a == [0, 0] {
                            continue;
                        }
                        for (u, d) in op(y, i) {
                            let r = z.entry((id, u)).or_default();
                            for l in 0..2 {
                                r[l] += a[l] * s * c * d;
                            }
                        }
                    }
                }
            }
        }
        z.retain(|_, e| *e != [0, 0]);
        z
    }
}
fn select(z: &Image) -> i64 {
    [
        (0, 0xe8aaeaaa, 1),
        (0, 0xeaa8aaea, 1),
        (1, 0xeaaaaae8, -1),
        (3, 0xeaaaeaa8, -1),
    ]
    .into_iter()
    .map(|(id, m, s)| {
        let [a, b] = z.get(&(id, m)).copied().unwrap_or_default();
        s * (a + 63 * b)
    })
    .sum()
}
fn inputs(w: W, deg: u32) -> Vec<State> {
    let mut out = vec![];
    let mut masks = vec![];
    for bits in 0..65536u32 {
        if bits.count_ones() != (19 - w[0]) as u32 {
            continue;
        }
        let mut m = 0xaaaaaaaau32;
        for i in 0..16 {
            if bits >> i & 1 != 0 {
                m ^= 1 << (4 * (i / 2) + 1 + i % 2);
            }
        }
        if deg == 0 || m.count_ones() == deg {
            masks.push((m, exterior(m)));
        }
    }
    for a in (3..32u8).step_by(4) {
        for b in (a..32).step_by(4) {
            for c in (b..32).step_by(4) {
                let k = [a, b, c];
                let t = wt(&k);
                for &(m, v) in &masks {
                    if plus(t, v) == w {
                        out.push((k, m))
                    }
                }
            }
        }
    }
    out.sort_by_key(|&(k, m)| (k, (m ^ 0xaaaaaaaa).trailing_zeros()));
    out
}
fn rank(mut rows: Vec<Vec<i128>>) -> usize {
    let mut r = 0;
    for c in 0..rows[0].len() {
        let Some(i) = (r..rows.len()).find(|&j| rows[j][c] != 0) else {
            continue;
        };
        rows.swap(r, i);
        for j in r + 1..rows.len() {
            let mut m = rows[j][c];
            if m == 0 {
                continue;
            }
            let mut u = rows[r][c];
            let (mut a, mut b) = (m, u);
            while b != 0 {
                (a, b) = (b, a % b)
            }
            m /= a;
            u /= a;
            for l in c..rows[j].len() {
                rows[j][l] = rows[j][l] * u - rows[r][l] * m;
            }
        }
        r += 1;
    }
    r
}
fn det(mut a: Vec<Vec<i128>>) -> i128 {
    let mut scale = 1;
    let mut s = 1;
    for i in 0..6 {
        let Some(p) = (i..6).find(|&k| a[k][i] != 0) else {
            return 0;
        };
        if p != i {
            s = -s;
            a.swap(p, i);
        }
        for r in i + 1..6 {
            for c in i + 1..6 {
                let z = a[i][i] * a[r][c] - a[r][i] * a[i][c];
                assert_eq!(z % scale, 0);
                a[r][c] = z / scale;
            }
        }
        scale = a[i][i];
    }
    s * scale
}
fn main() {
    let mut read = Read {
        bank: M::new(),
        memo: HashMap::new(),
    };
    for i in 0..2 {
        for line in std::fs::read_to_string(format!("row1408_{i}.tsv"))
            .unwrap()
            .lines()
        {
            let a = line
                .split_whitespace()
                .map(|x| x.parse::<i64>().unwrap())
                .collect::<Vec<_>>();
            read.bank
                .entry(std::array::from_fn(|j| a[j] as u8))
                .or_default()[i] = a[5];
        }
    }
    let v = [
        (([3, 31, 31], 0xeaaaaae8), -10),
        (([7, 7, 31], 0xeeaaaaa8), 11),
        (([15, 19, 31], 0xeaaaaae8), -18),
    ];
    for &((k, m), _) in &v {
        assert_eq!(plus(wt(&k), exterior(m)), [16, 6, 4, 2, 2]);
        assert_eq!(m.count_ones(), 17);
    }
    assert!(read.run(&v).values().all(|&[a, b]| a + 63 * b == 0));
    for i in 0..3 {
        let mut test = v;
        test[i].1 *= -1;
        assert!(read.run(&test).values().any(|&[a, b]| a + 63 * b != 0));
    }
    let lv = v
        .iter()
        .flat_map(|&(s, z)| down(s).into_iter().map(move |(t, a)| (t, z * a)))
        .collect::<Vec<_>>();
    let v0 = select(&read.run(&lv));
    assert_eq!(v0, 5376);
    let k = inputs([16, 6, 4, 2, 0], 19);
    assert_eq!(k.len(), 46);
    for s in k {
        assert_eq!(select(&read.run(&[(s, 1)])), 0);
    }
    println!("three-term cycle, three sign mutations rejected, lowered value {v0}, 46/46 corrections killed");
    for beta in [2, 0] {
        let v = inputs([18, 4, 2, beta, 2], 0);
        let u = inputs([18, 4, 2, beta, 0], 17);
        let mut rows = M::<(u8, usize, u32), Vec<Pair>>::new();
        let n = v.len() + u.len();
        for (j, &s) in v.iter().chain(u.iter()).enumerate() {
            let mut tests = vec![(u8::from(j >= v.len()), vec![(s, 1)])];
            if s.1.count_ones() == 15 {
                tests.push((1, down(s)))
            }
            for (q, w) in tests {
                for ((id, m), a) in read.run(&w) {
                    rows.entry((q, id, m)).or_insert_with(|| vec![[0, 0]; n])[j] = a;
                }
            }
        }
        let r = rows.values().collect::<Vec<_>>();
        let mat = |x: i128, y: i128| {
            r.iter()
                .map(|row| {
                    row.iter()
                        .map(|&[a, b]| x * a as i128 + y * b as i128)
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        if beta == 2 {
            for y in -3..=3 {
                let a = mat(1, y);
                let d = det(a
                    .iter()
                    .map(|r| [0, 1, 2, 3, 30, 31].iter().map(|&j| r[j]).collect())
                    .collect());
                assert_eq!(d.abs(), 94810963968 * (63 - y).pow(3) * (301 - 3 * y));
                assert!(rank(a[2..].iter().map(|r| r[30..].to_vec()).collect()) <= 3);
            }
            println!("seven determinant evaluations and correction bounds checked");
        } else {
            let a = mat(3, 301);
            let ranks = (
                rank(a[..4].to_vec()),
                rank(a[4..].iter().map(|r| r[40..].to_vec()).collect()),
                rank(a),
            );
            assert_eq!(ranks, (3, 6, 10));
            println!("3:301 independent ranks {ranks:?}");
        }
    }
}
