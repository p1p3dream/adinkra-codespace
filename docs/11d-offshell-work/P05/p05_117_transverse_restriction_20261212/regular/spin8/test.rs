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
struct Test {
    p: i64,
    mat: Map<usize, Row>,
    ids: Vec<String>,
    d: i64,
}
impl Test {
    fn add(&mut self, mut r: Row, tag: String) {
        let p = self.p;
        for j in 0..22 {
            let a = r[j].rem_euclid(p);
            if a == 0 {
                continue;
            }
            if let Some(old) = self.mat.get(&j) {
                for k in j..22 {
                    r[k] = (r[k] - a * old[k]).rem_euclid(p);
                }
            } else {
                let mut inv = 1;
                let mut u = a;
                let mut n = p - 2;
                while n > 0 {
                    if n % 2 == 1 {
                        inv = inv * u % p
                    }
                    u = u * u % p;
                    n /= 2;
                }
                for k in j..22 {
                    r[k] = (r[k] * inv).rem_euclid(p);
                }
                self.mat.insert(j, r);
                self.ids.push(tag);
                self.d = self.d * a % p;
                return;
            }
        }
    }
    fn report(&self) {
        println!(
            "p {} rank {} pivot product {} rows {:?}",
            self.p,
            self.mat.len(),
            self.d,
            self.ids
        );
        for f in 0..22 {
            if self.mat.contains_key(&f) {
                continue;
            }
            let mut v = [0; 22];
            v[f] = 1;
            for (&j, r) in self.mat.iter().rev() {
                v[j] = (-(j + 1..22).map(|k| r[k] * v[k]).sum::<i64>()).rem_euclid(self.p);
            }
            println!("ker {f}: {v:?}");
        }
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let p = args[1].parse().unwrap();
    let b = fs::read(&args[2]).unwrap();
    let gamma = fs::read(&args[3]).unwrap();
    let g = |i: usize, x: usize, y: usize| {
        let k = 72 + 2 * (1024 * i + 32 * x + y);
        i16::from_le_bytes([gamma[k], gamma[k + 1]]) as i64
    };
    let val = |i| i32::from_le_bytes(b[i..i + 4].try_into().unwrap());
    assert_eq!(val(0), 22);
    let mut off = 4;
    let mut vs = vec![];
    for _ in 0..22 {
        let n = val(off);
        off += 4;
        let mut m = vec![];
        for _ in 0..n {
            m.push((b[off] as usize, b[off + 1] as usize, val(off + 2) as i64));
            off += 6;
        }
        vs.push(m);
    }
    assert_eq!(off, b.len());
    let mut id = [0; 22];
    for i in [0, 14, 20, 9, 12, 3, 17, 21] {
        id[i] = 2;
    }
    for i in [5, 7, 6, 8] {
        id[i] = 1;
    }
    let mut test = Test {
        p,
        mat: Map::new(),
        ids: vec![],
        d: 1,
    };
    for (a, b) in [(2, 8), (2, 3), (7, 8)] {
        let mut m = [[0i64; 16]; 16];
        let mut j = vec![[0i64; 256]; 256];
        for i in 0..16 {
            for u in 0..16 {
                let z = (0..32).map(|k| g(a, u, k) * g(b, k, i)).sum::<i64>();
                m[u][i] = z;
                if z != 0 {
                    for x in 0..256 {
                        let (y, l) = q(15 - i, x);
                        let (k, h) = q(u, y);
                        j[k][x] += H[i] * z * l * h;
                    }
                }
            }
        }
        for x in 0..256 {
            for i in 0..16 {
                let mut v = [0; 256];
                let (y, c) = q(i, x);
                for t in 0..256 {
                    v[t] += j[t][y] * c;
                    let (u, e) = q(i, t);
                    v[u] -= e * j[t][x];
                }
                for t in 0..16 {
                    let (u, e) = q(t, x);
                    v[u] -= 4 * m[t][i] * e;
                }
                assert_eq!(v, [0; 256]);
            }
        }
        let mut eq = Map::new();
        for (k, mat) in vs.iter().enumerate() {
            for &(x, y, c) in mat {
                for t in 0..256 {
                    if j[t][x] != 0 {
                        eq.entry((t, y)).or_insert([0; 22])[k] += j[t][x] * c;
                    }
                    if j[y][t] != 0 {
                        eq.entry((x, t)).or_insert([0; 22])[k] -= j[y][t] * c;
                    }
                }
            }
        }
        for ((x, y), r) in eq {
            assert_eq!((0..22).map(|k| id[k] * r[k]).sum::<i64>(), 0);
            if (a, b) == (2, 8) {
                assert_eq!(r, [0; 22]);
            }
            test.add(r, format!("{a}:{b}:{x}:{y}"));
        }
        println!("root {a},{b} rank {}", test.mat.len());
    }
    let mut n = 0;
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
        assert_eq!((0..22).map(|j| id[j] * r[j]).sum::<i64>() % p, 0);
        n += 1;
        test.add(r, format!("low:{k:?}"));
    }
    assert_eq!(n, 21);
    test.report();
}
