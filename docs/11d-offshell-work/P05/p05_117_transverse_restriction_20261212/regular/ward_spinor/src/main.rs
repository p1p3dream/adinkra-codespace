mod audit;
#[allow(dead_code)]
mod src {
    include!("../source.rs");
    pub fn columns(semi: bool) -> Vec<(W, Vec<V>)> {
        build(semi)
    }
    pub fn vecparts(a: usize) -> V {
        eigen(a)
    }
}
include!("native.rs");
include!("fock.rs");
fn sign(n: u32) -> i64 {
    if n % 2 == 0 {
        1
    } else {
        -1
    }
}
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn unzipped(s: &str) -> Vec<u8> {
    let p = std::process::Command::new("gzip")
        .args(["-dc", s])
        .output()
        .unwrap();
    assert!(p.status.success());
    p.stdout
}
fn banks(home: &str) -> Vec<B> {
    (0..9)
        .map(|id| {
            let j: Value = serde_json::from_slice(&unzipped(&format!(
                "{home}/mixed/results/static/root{}.json.gz",
                id.max(1)
            )))
            .unwrap();
            let b = B {
                a: id,
                t: j["theta"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|t| Th {
                        sp: d(&t["sp"]),
                        ex: d(&t["ex"]),
                        e: d(&t["e"]),
                    })
                    .collect(),
                cs: d(&j["cs"]),
                ts: d(&j["ts"]),
                br: d(&j["br"]),
                act: d(&j["act"]),
                h: d(&j["h"]),
                right: d(&j["right"]),
                l: d(&j["scale"]),
            };
            assert_eq!(b.h, H);
            assert_eq!(b.l, 2);
            assert!(b.right[id].iter().all(|&(i, j, _)| i < 16 && j >= 16));
            b
        })
        .collect()
}
fn pw(mut n: i64, p: i64) -> i64 {
    let mut a = 1;
    let mut e = p - 2;
    while e > 0 {
        if e % 2 != 0 {
            a = a * n % p;
        }
        n = n * n % p;
        e /= 2;
    }
    a
}
type Table = M<(i32, usize), M<u16, i64>>;
fn seed(path: &str, p: i64) -> Table {
    let buf = unzipped(path);
    let s = std::str::from_utf8(&buf)
        .unwrap()
        .split_once("\"entries\":[[")
        .unwrap()
        .1
        .strip_suffix("]]}")
        .unwrap();
    let mut z = Table::new();
    let num = |b: &str| b.parse::<i32>().unwrap();
    let residue = |b: &str| {
        b.as_bytes()
            .iter()
            .filter(|c| c.is_ascii_digit())
            .fold(0i64, |a, &j| (a * 10 + (j - 48) as i64) % p)
            * if b.starts_with('-') { -1 } else { 1 }
    };
    for row in s.split("],[") {
        let (head, rest) = row.split_once(",[").unwrap();
        let mut it = head.split(',');
        let e = num(it.next().unwrap());
        let r = num(it.next().unwrap());
        let u = num(it.next().unwrap()) as usize;
        let (m, tail) = rest.split_once("],").unwrap();
        let m = m
            .split(',')
            .filter(|s| !s.is_empty())
            .fold(0u16, |v, t| v | (1 << num(t)));
        assert_eq!(2 * e, r + 11 - m.count_ones() as i32);
        let (n, d) = tail.split_once(',').unwrap();
        let den = residue(d);
        assert!(den != 0);
        let a = residue(n) * pw(den, p) % p;
        assert!(z.entry((r, u)).or_default().insert(m, a).is_none());
    }
    z
}
fn forwards(b: &B, r: i32, u: usize, z: &Table, p: i64) -> (M<u16, i64>, usize) {
    let mut a = vec![0i64; 65536];
    let i = b.a;
    let mut cost = 0;
    for k in 0..2 {
        let s = r + 1 - 2 * k as i32;
        if !(0..=4).contains(&s) {
            continue;
        }
        let th = &b.t[b.cs[i][k] as usize];
        for &(v, w) in &th.sp[u] {
            if let Some(l) = z.get(&(s, v)) {
                for (&m, &x) in l {
                    a[m as usize] += x * w;
                    cost += 1;
                }
            }
        }
        if let Some(l) = z.get(&(s, u)) {
            for (&m, &x) in l {
                a[m as usize] += x * th.e[s as usize];
                cost += 1;
                for e in 0..16 {
                    let b = 1u16 << e;
                    for &(j, w) in &th.ex[e] {
                        let c = 1u16 << j;
                        if m & c == 0 {
                            continue;
                        }
                        let rem = m ^ c;
                        if rem & b != 0 {
                            continue;
                        }
                        a[(rem | b) as usize] += x * w * sg(rem & (c - 1)) * sg(rem & (b - 1));
                        cost += 1;
                    }
                }
            }
        }
    }
    for &(j, k, w) in &b.right[i] {
        for &(v, l) in &b.act[k - 16][u] {
            if let Some(line) = z.get(&(r, v)) {
                for (&m, &x) in line {
                    for (d, occupied, f) in [(j, false, 1), (15 - j, true, -H[j])] {
                        let bit = 1u16 << d;
                        if (m & bit != 0) == occupied {
                            a[(m ^ bit) as usize] +=
                                w * l * sg(u as u16) * x * sg(m & (bit - 1)) * f;
                            cost += 1;
                        }
                    }
                }
            }
        }
    }
    let a: M<_, _> = a
        .into_iter()
        .enumerate()
        .filter(|(_, v)| v % p != 0)
        .map(|(m, x)| (m as u16, x.rem_euclid(p)))
        .collect();
    for m in a.keys().take(6).copied().chain([0, 65535, 65287]) {
        let direct = b
            .single(i, (r, u, m))
            .iter()
            .map(|(&(s, v, t), y)| y * z.get(&(s, v)).and_then(|l| l.get(&t)).copied().unwrap_or(0))
            .sum::<i64>()
            .rem_euclid(p);
        assert_eq!(direct, a.get(&m).copied().unwrap_or(0));
    }
    (a, cost)
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args[1] == "source" {
        src::validate();
        return;
    }
    if args[3] == "verify" {
        audit::run(&args);
        return;
    }
    let p: i64 = args[3].parse().unwrap();
    let bank = banks(&args[1]);
    let z = seed(&args[2], p);
    println!("seed size {}", z.values().map(|l| l.len()).sum::<usize>());
    let cols = src::columns(true).pop().unwrap().1;
    let mut piv = M::<usize, Vec<i64>>::new();
    let mut total = 0;
    for ru in &args[4..] {
        let ru = ru.parse::<usize>().unwrap();
        let r = (ru / 256) as i32;
        let u = ru % 256;
        let mut cost = 0;
        let mut n = 0;
        let mut fo = vec![];
        for b in &bank {
            let (a, t) = forwards(b, r, u, &z, p);
            cost += t;
            n += a.len();
            let f = fock(&a, p);
            assert!((0..256usize)
                .filter(|x| x.count_ones() % 2 != 0)
                .all(|x| (0..256).all(|y| f[fidx(x, y)] == 0)));
            fo.push(f);
        }
        total += cost;
        assert!(total <= 15000000);
        println!("r={r} u={u} moves {cost} support {n}");
        let mut eval = vec![];
        for c in &cols {
            let mut v = vec![0i64; 65536];
            for &(id, scale) in c {
                let x = id % 256;
                let y = id / 256 % 256;
                for (j, l) in src::vecparts(id / 65536) {
                    for w in 0..256 {
                        v[y * 256 + w] += scale * l * fo[j][fidx(x, w)];
                    }
                }
            }
            eval.push(v);
        }
        let mut sig = 0i64;
        for m in 0..=u16::MAX {
            let cnt = r + 16 - m.count_ones() as i32;
            if cnt != 1 && cnt != 3 {
                continue;
            }
            let pre = inverse_row(m);
            let mut row: Vec<_> = eval
                .iter()
                .map(|v| {
                    pre.iter()
                        .map(|&(x, y, k)| k * v[x * 256 + y])
                        .sum::<i64>()
                        .rem_euclid(p)
                })
                .collect();
            for &a in &row {
                sig = (sig * 71 + a) % p;
            }
            if row.iter().any(|&x| x != 0) {
                println!("row {r} {u} {m} {:?}", row);
            }
            for i in 0..row.len() {
                let a = row[i];
                if a == 0 {
                    continue;
                }
                if let Some(b) = piv.get(&i) {
                    for j in i..row.len() {
                        row[j] = (row[j] - a * b[j]).rem_euclid(p);
                    }
                } else {
                    for x in &mut row {
                        *x = *x * pw(a, p) % p;
                    }
                    piv.insert(i, row);
                    break;
                }
            }
        }
        println!("rank {} signature {sig}", piv.len());
        if piv.len() == 38 {
            break;
        }
    }
    println!("cost {total}");
}
