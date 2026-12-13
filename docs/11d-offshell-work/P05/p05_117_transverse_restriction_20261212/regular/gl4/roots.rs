use std::{
    collections::BTreeMap as Map,
    fs,
    io::{self, BufRead},
};
const C: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
const H: [i64; 16] = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
fn q(i: usize, x: usize) -> (usize, i64) {
    let j = C.iter().position(|&a| a == i || a + i == 15).unwrap();
    let b = 1 << j;
    let insert = C[j] == i;
    let s = if (x & (b - 1)).count_ones() % 2 == 0 {
        1
    } else {
        -1
    };
    (
        x ^ b,
        if (x & b == 0) != insert {
            0
        } else if insert {
            s
        } else {
            2 * s * H[i]
        },
    )
}
type Row = [i64; 22];
type Mat = [Row; 22];
type Op = Map<(usize, usize), i64>;
fn bracket(a: &Op, b: &Op) -> Op {
    let mut z = Op::new();
    for (&(x, y), &v) in a {
        for (&(s, t), &w) in b {
            if y == s {
                *z.entry((x, t)).or_default() += v * w;
            }
            if x == t {
                *z.entry((s, y)).or_default() -= v * w;
            }
        }
    }
    z.retain(|_, v| *v != 0);
    z
}
fn tr(a: &Op, b: &Op) -> i64 {
    a.iter()
        .map(|(&(x, y), v)| v * b.get(&(y, x)).unwrap_or(&0))
        .sum()
}
fn inv(mut x: i64, p: i64) -> i64 {
    let mut n = p - 2;
    let mut a = 1;
    while n > 0 {
        if n & 1 == 1 {
            a = a * x % p;
        }
        x = x * x % p;
        n /= 2;
    }
    assert_ne!(a, 0);
    a.rem_euclid(p)
}
fn mul(v: Row, b: &Mat, p: i64) -> Row {
    std::array::from_fn(|i| (0..22).map(|k| v[k] * b[k][i]).sum::<i64>().rem_euclid(p))
}
fn gram_inv(bank: &[Op], p: i64) -> Mat {
    let mut a: Mat =
        std::array::from_fn(|i| std::array::from_fn(|j| tr(&bank[i], &bank[j]).rem_euclid(p)));
    let mut b: Mat = std::array::from_fn(|i| std::array::from_fn(|j| (i == j) as i64));
    for i in 0..22 {
        let j = (i..22).find(|&k| a[k][i] != 0).unwrap();
        a.swap(j, i);
        b.swap(j, i);
        let u = inv(a[i][i], p);
        for k in 0..22 {
            a[i][k] = a[i][k] * u % p;
            b[i][k] = b[i][k] * u % p;
        }
        for j in 0..22 {
            if j == i {
                continue;
            }
            let z = a[j][i];
            for k in 0..22 {
                a[j][k] = (a[j][k] - z * a[i][k]).rem_euclid(p);
                b[j][k] = (b[j][k] - z * b[i][k]).rem_euclid(p);
            }
        }
    }
    b
}
fn add(m: &mut Map<usize, Row>, mut r: Row, p: i64) -> bool {
    for i in 0..22 {
        if r[i] == 0 {
            continue;
        }
        let z = r[i];
        if let Some(old) = m.get(&i) {
            for k in i..22 {
                r[k] = (r[k] - z * old[k]).rem_euclid(p);
            }
        } else {
            let u = inv(z, p);
            for k in i..22 {
                r[k] = r[k] * u % p;
            }
            m.insert(i, r);
            return true;
        }
    }
    false
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let p: i64 = args[1].parse().unwrap();
    let b = fs::read(&args[2]).unwrap();
    let gamma = fs::read(&args[3]).unwrap();
    let g = |i: usize, x: usize, y: usize| {
        let k = 72 + 2 * (1024 * i + 32 * x + y);
        i16::from_le_bytes([gamma[k], gamma[k + 1]]) as i64
    };
    let val = |i| i32::from_le_bytes(b[i..i + 4].try_into().unwrap());
    assert_eq!(val(0), 22);
    let mut off = 4;
    let mut bank = vec![];
    for _ in 0..22 {
        let n = val(off);
        off += 4;
        let mut m = Op::new();
        for _ in 0..n {
            m.insert((b[off] as usize, b[off + 1] as usize), val(off + 2) as i64);
            off += 6;
        }
        bank.push(m);
    }
    assert_eq!(off, b.len());
    let invg = gram_inv(&bank, p);
    let mut id = [0; 22];
    for i in [0, 14, 20, 9, 12, 3, 17, 21] {
        id[i] = 2;
    }
    for i in [5, 7, 6, 8] {
        id[i] = 1;
    }
    let dot = |r: &Row| (0..22).map(|i| r[i] * id[i]).sum::<i64>().rem_euclid(p);
    let charge: Vec<Op> = (0..16)
        .map(|i| {
            (0..256)
                .filter_map(|x| {
                    let (y, c) = q(i, x);
                    (c != 0).then_some(((y, x), c))
                })
                .collect()
        })
        .collect();
    let spin = |a: usize, b: usize| {
        let mut s = Op::new();
        let mut rhs = vec![Op::new(); 16];
        for i in 0..16 {
            for u in 0..32 {
                let c = (0..32).map(|k| g(a, u, k) * g(b, k, i)).sum::<i64>();
                if c == 0 {
                    continue;
                }
                assert!(u < 16);
                for (&key, &v) in &charge[u] {
                    *rhs[i].entry(key).or_default() += 4 * c * v;
                }
                for x in 0..256 {
                    let (y, h) = q(15 - i, x);
                    let (z, l) = q(u, y);
                    *s.entry((z, x)).or_default() += c * H[i] * h * l;
                }
            }
        }
        s.retain(|_, v| *v != 0);
        assert_ne!(s.len(), 0);
        for i in 0..16 {
            assert_eq!(bracket(&s, &charge[i]), rhs[i]);
        }
        s
    };
    let project = |z: &Op| {
        mul(
            std::array::from_fn(|k| tr(z, &bank[k]).rem_euclid(p)),
            &invg,
            p,
        )
    };
    for i in 0..22 {
        assert_eq!(project(&bank[i]), std::array::from_fn(|k| (k == i) as i64));
    }
    let mut maps = vec![];
    for (a, b, c, d) in [(2, 3, 7, 8), (2, 0, 7, 0)] {
        let f = spin(a, b);
        let e = spin(c, d);
        let mut mat = [[0; 22]; 22];
        for (i, v) in bank.iter().enumerate() {
            let z = bracket(&f, &bracket(&e, v));
            let w = project(&z);
            for j in 0..22 {
                mat[j][i] = w[j];
            }
        }
        for r in &mat {
            assert_eq!(dot(r), 0);
        }
        maps.push(mat);
    }
    let mut gate = Map::new();
    let mut items = vec![];
    for line in io::stdin().lock().lines() {
        let line = line.unwrap();
        let (key, data) = line.split_once('[').unwrap();
        let k: Vec<u16> = key.split_whitespace().map(|s| s.parse().unwrap()).collect();
        if k[0] as u32 + 16 - k[2].count_ones() != 3 {
            continue;
        }
        let r: Row = data
            .split(',')
            .take(22)
            .map(|s| s.trim().parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert_eq!(dot(&r), 0);
        if add(&mut gate, r, p) {
            items.push((key.to_string(), r));
        }
    }
    println!("p={p} initial={}", items.len());
    let mut n = 0;
    while n < items.len() {
        for (j, a) in maps.iter().enumerate() {
            let z = mul(items[n].1, a, p);
            if add(&mut gate, z, p) {
                let tag = format!("{}:{j}", items[n].0);
                println!("{} {tag}", gate.len());
                items.push((tag, z));
            }
        }
        n += 1;
    }
    println!("final {}", gate.len());
    for f in 0..22 {
        if gate.contains_key(&f) {
            continue;
        }
        let mut v = [0; 22];
        v[f] = 1;
        for (&j, r) in gate.iter().rev() {
            v[j] = (-(j + 1..22).map(|k| r[k] * v[k]).sum::<i64>()).rem_euclid(p);
        }
        println!("ker {f}: {v:?}");
    }
}
