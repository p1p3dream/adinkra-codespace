use serde_json::json;
use sha2::{Digest, Sha256};
use std::{env, fs};
type G = [[Z; 32]; 32];
type V = [Z; 32];
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
struct Z(i64, i64);
impl Z {
    fn add(self, b: Z) -> Z {
        Z(self.0 + b.0, self.1 + b.1)
    }
    fn scale(self, c: i64) -> Z {
        Z(self.0 * c, self.1 * c)
    }
    fn mul(self, b: Z) -> Z {
        Z(self.0 * b.0 - self.1 * b.1, self.0 * b.1 + self.1 * b.0)
    }
    fn exact_div(self, c: i64) -> Z {
        assert_eq!((self.0 % c, self.1 % c), (0, 0));
        Z(self.0 / c, self.1 / c)
    }
}
const O: Z = Z(0, 0);
fn apply(g: &G, v: &V) -> V {
    std::array::from_fn(|i| (0..32).fold(O, |s, j| s.add(g[i][j].mul(v[j]))))
}
fn raw(p: &str, h: &str) -> Vec<u8> {
    let b = fs::read(p).unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&b)), h);
    b
}
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3, "H1760MJ1 SQPGATE1");
    let ob = raw(
        &a[1],
        "9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044",
    );
    let rb = raw(
        &a[2],
        "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    );
    let o: [G; 11] = std::array::from_fn(|a| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| Z(ob[16392 + 1024 * a + 32 * i + j] as i8 as i64, 0))
        })
    });
    let r: [G; 11] = std::array::from_fn(|a| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let p = 72 + 2 * (1024 * a + 32 * j + i);
                Z(
                    i16::from_le_bytes(rb[p..p + 2].try_into().unwrap()) as i64
                        * if (1..=5).contains(&a) { 2 } else { 1 },
                    0,
                )
            })
        })
    });
    // Twice the marked covector isometry, initially w0=e^10.
    let mut v = [[O; 11]; 11];
    v[0][10] = Z(2, 0);
    v[1][0] = Z(1, 0);
    v[1][1] = Z(-1, 0);
    v[6][0] = Z(-2, 0);
    v[6][1] = Z(-2, 0);
    for a in 2..6 {
        let i = 2 * a - 2;
        v[a][i] = Z(1, 0);
        v[a][i + 1] = Z(0, 1);
        v[a + 5][i] = Z(2, 0);
        v[a + 5][i + 1] = Z(0, -2);
    }
    for i in 0..11 {
        for j in 0..11 {
            let x = (0..11).fold(O, |s, k| {
                s.add(v[i][k].mul(v[j][k]).scale(if k == 0 { -1 } else { 1 }))
            });
            assert_eq!(
                x,
                Z(
                    if (i == 0 && j == 0) || (i > 0 && j > 0 && i.abs_diff(j) == 5) {
                        4
                    } else {
                        0
                    },
                    0
                )
            );
        }
    }
    let mut k: [G; 11] = std::array::from_fn(|a| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..11).fold(O, |z, b| z.add(v[a][b].mul(o[b][i][j]))))
        })
    });
    let mut top = (0..32)
        .map(|s| {
            let mut u = [O; 32];
            u[s] = Z(1, 0);
            for a in 1..6 {
                u = apply(&k[a], &apply(&k[a + 5], &u));
            }
            u
        })
        .find(|u| u.iter().any(|&x| x != O))
        .unwrap();
    let mut d = 1;
    while top.iter().all(|z| z.0 % 2 == 0 && z.1 % 2 == 0) {
        top = top.map(|z| z.exact_div(2));
        d *= 2;
    }
    let tt = 31;
    let weight = apply(&r[0], &std::array::from_fn(|i| Z(i64::from(i == tt), 0)))[tt].0;
    if apply(&k[0], &top) != top.map(|z| z.scale(2 * weight)) {
        v[0][10] = Z(-2, 0);
        k[0] = k[0].map(|row| row.map(|z| z.scale(-1)));
    }
    let mut t = [None; 32];
    t[tt] = Some(top);
    let mut ready = vec![tt];
    while let Some(i) = ready.pop() {
        let u = t[i].unwrap();
        for a in 6..11 {
            let targets: Vec<_> = (0..32)
                .filter_map(|j| (r[a][j][i] != O).then_some((j, r[a][j][i].0)))
                .collect();
            if targets.is_empty() {
                continue;
            }
            assert_eq!(targets.len(), 1);
            let (j, x) = targets[0];
            assert_eq!(x.abs(), 1);
            let w = apply(&k[a], &u).map(|z| z.exact_div(2 * x));
            if let Some(was) = t[j] {
                assert_eq!(w, was)
            } else {
                t[j] = Some(w);
                ready.push(j);
            }
        }
    }
    let t = t.map(Option::unwrap);
    for a in 0..11 {
        for j in 0..32 {
            let expected = std::array::from_fn(|i| {
                (0..32).fold(O, |z, k| z.add(t[k][i].mul(r[a][k][j]).scale(2)))
            });
            assert_eq!(apply(&k[a], &t[j]), expected);
        }
    }
    let sp = |x: &[Z]| {
        x.iter()
            .enumerate()
            .filter(|&(_, z)| *z != O)
            .map(|(i, z)| (i, z.0, z.1))
            .collect::<Vec<_>>()
    };
    // The chosen geometric highest output w2 ⊗ s31 is covector w2 (denominator 2) and the exact spin column 31.
    let w2 = sp(&v[2]);
    let s31 = sp(&t[31]);
    // The input archive's raw w6 is twice its internal normalized gamma slot.
    // Thus its raw -w2∧w6 s15/4 transports to -w2num∧ell s15/4 below.
    let ell = v[6].map(|z| z.exact_div(2));
    let input: [[V; 11]; 11] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let form = ell[i].mul(v[2][j]).add(ell[j].mul(v[2][i]).scale(-1));
            t[15].map(|s| form.mul(s))
        })
    });
    let expect: [V; 11] = v[2].map(|z| t[31].map(|s| z.mul(s)));
    for j in 0..11 {
        let tr = (0..11).fold([O; 32], |z, i| {
            let part = apply(&o[i], &input[i][j]);
            std::array::from_fn(|a| z[a].add(part[a]))
        });
        assert_eq!(tr, [O; 32]);
        let contract = std::array::from_fn(|a| input[0][j][a].add(input[1][j][a]).scale(-1));
        let slash = apply(&k[1], &contract);
        assert_eq!(slash, expect[j].map(|x| x.scale(8)));
    }
    let im: Vec<_> = expect
        .into_iter()
        .flatten()
        .enumerate()
        .filter_map(|(i, z)| (z.1 != 0).then_some((i, z.1)))
        .collect();
    assert_eq!(im, [(65, -1), (96, 1)]);
    println!(
        "{}",
        json!({"scope":"explicit marked isometry over Q(i); not asserted to equal a separately pinned physical transport","witt_vector_columns_numerators":v.iter().map(|w|sp(w)).collect::<Vec<_>>(),"witt_vector_denominator":2,"spin_columns":t.iter().map(|z|sp(z)).collect::<Vec<_>>(),"gamma_entries_checked":11*32*32,"projector_power2_removed":d,"reference_image_vector_numerator":w2,"reference_image_spinor":s31,"twice_imaginary_reference_field":im,"all_component_transported_reference_checks":352,"physical_reads":0})
    );
}
