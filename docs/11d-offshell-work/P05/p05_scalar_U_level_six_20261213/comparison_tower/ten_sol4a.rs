// Independent signed contractions. Use unnormalized alternating products via Clifford multiplication minus metric traces.
type Int = i128;
fn parity(w: u32) -> Int {
    1 - 2 * Int::from(w.count_ones() % 2)
}
fn mate(i: u32) -> u32 {
    if i == 8 {
        8
    } else {
        (i + 4) % 8
    }
}
fn met(i: u32, j: u32) -> Int {
    if i != mate(j) {
        0
    } else if i == 8 {
        2
    } else {
        1
    }
}
fn op(mut x: u32, j: u32) -> (u32, Int) {
    if j == 8 {
        return (x, parity(x));
    }
    let b = 1 << (j % 4);
    if (x & b == 0) != (j < 4) {
        return (x, 0);
    }
    x ^= b;
    (x, parity(x & (b - 1)))
}
fn val(a: u32, mut b: u32, js: &[u32]) -> Int {
    let mut t = parity(a & 10);
    for &j in js.iter().rev() {
        let (y, c) = op(b, j);
        b = y;
        t *= c;
    }
    t * Int::from((a ^ b) == 15)
}

fn alt(a: u32, b: u32, is: &mut [u32], k: usize) -> Int {
    if k == is.len() {
        return val(a, b, is);
    }
    let mut x = 0;
    for j in k..is.len() {
        is.swap(k, j);
        x += if k == j { 1 } else { -1 } * alt(a, b, is, k + 1);
        is.swap(k, j);
    }
    x
}
type Row = [Int; 4];
fn read(unit: bool, wrong: bool) -> std::collections::BTreeMap<(u32, u32), Row> {
    let head = [
        (61432, 15, -1),
        (64492, 15, 1),
        (65002, 15, -1),
        (65212, 15, 1),
        (65242, 15, -1),
        (65254, 15, -1),
        (65257, 15, -4),
        (65258, 14, -1),
        (65260, 13, 1),
        (65272, 11, 1),
        (65512, 7, 1),
    ];

    let mut out = std::collections::BTreeMap::new();
    // G = gamma4 gamma5. Table B(Ga,Gamma^I b) B(f,Gamma_I c).
    let mut h = vec![[0; 4]; 65536];
    for i in 0u32..512 {
        let j = i.count_ones() as usize;
        if ![0, 2, 3, 4].contains(&j) {
            continue;
        }
        let mut u: Vec<_> = (0..9).filter(|&k| (i >> k) & 1 == 1).collect();
        let mut v: Vec<_> = u.iter().map(|&k| mate(k)).collect();
        let sc = if unit { 1 } else { 1 << (i & 255).count_ones() };
        let fac = [1, 1, 2, 6, 24][j];
        for a in 0..16 {
            let (aa, x) = op(a, 5);
            let (aa, y) = op(aa, 4);
            if x * y == 0 {
                continue;
            }
            for b in 0..16 {
                let z = alt(aa, b, &mut v, 0) * x * y;
                if z == 0 {
                    continue;
                }
                for c in 0..16 {
                    for f in 0..16 {
                        let w = (if unit { 16 } else { 1 }) * z * sc * alt(f, c, &mut u, 0);
                        assert_eq!(w % (fac * fac), 0);
                        h[(a * 4096 + b * 256 + c * 16 + f) as usize][j.saturating_sub(1)] +=
                            w / (fac * fac);
                    }
                }
            }
        }
    }
    for (m, f, n) in head {
        for a in 0..16 {
            if m >> a & 1 == 0 {
                continue;
            }
            let l = m ^ (1u32 << a);
            for c in 0..16 {
                if l >> c & 1 == 0 {
                    continue;
                }
                let rest = l ^ (1 << c);
                for b in 0..16 {
                    let z = h[(a * 4096 + b * 256 + c * 16 + f) as usize];
                    if z == [0; 4] {
                        continue;
                    }
                    let e = out.entry((rest, b)).or_insert([0; 4]);
                    for k in 0..4 {
                        e[k] += n
                            * z[k]
                            * if wrong {
                                1
                            } else {
                                parity(m >> (a + 1)) * parity(l >> (c + 1))
                            };
                    }
                }
            }
        }
    }
    out.retain(|_, v| *v != [0; 4]);
    out
}
fn main() {
    for (u, w) in [(false, false), (true, false), (false, true)] {
        let h = read(u, w);
        let exact = [(28656, 0), (30696, 0), (31720, 1), (32488, 3)]
            .map(|k| h.get(&k).copied().unwrap_or([0; 4]));
        println!("control {exact:?}");
        assert_eq!(
            exact
                == [[0, 4, 4, -24], [0, -4, 12, 8], [0, -4, 4, 0], [-8, 0, 0, 8]]
                    .map(|a| a.map(|x| x * if u { 16 } else { 1 })),
            !u && !w
        );
        let mut v: Vec<(usize, Row)> = vec![];
        for (k, r) in &h {
            let mut a = *r;
            for &(j, b) in &v {
                a = std::array::from_fn(|l| a[l] * b[j] - b[l] * a[j]);
            }
            if let Some(j) = a.iter().position(|&x| x != 0) {
                println!("{k:?} {r:?} pivot {j}: {}", a[j]);
                v.push((j, a));
            }
            if v.len() == 4 {
                break;
            }
        }
        println!("unit={u} unsigned={w} rank {} rows {}", v.len(), h.len());
    }
}
