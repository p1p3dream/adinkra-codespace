// Check the compact 36 and 84 and all mixed maps on the two polarizations of the 120.
// Common factors of i and 1/2 suppressed in commutator tests.
#[allow(dead_code)]
mod pinned {
    include!("../../p05_117_transverse_restriction_20261212/garden/signed.rs");
    pub fn index(i: usize, j: usize) -> (usize, i32) {
        if i == 8 {
            return (j, if j < 8 { 1 } else { -1 });
        }
        let (y, s) = step(i, j);
        (y, i32::from(s))
    }
}
type M = [[i32; 16]; 16];
const Z: M = [[0; 16]; 16];
fn mul(a: &M, b: &M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..16).map(|k| a[i][k] * b[k][j]).sum()))
}
fn tr(a: &M) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}
fn ax(a: &M, b: &M, s: i32) -> M {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j] * s))
}
fn dot(a: &M, b: &M) -> i32 {
    a.iter()
        .flatten()
        .zip(b.iter().flatten())
        .map(|(a, b)| a * b)
        .sum()
}
fn main() {
    let mut g = [Z; 9];
    let mut id = Z;
    for x in 0..16 {
        id[x][x] = 1;
        for i in 0..9 {
            let (j, k) = pinned::index(i, x);
            g[i][j][x] = k;
        }
    }
    let mut b = vec![];
    for i in 0..9 {
        assert!(g[i] == tr(&g[i]));
        for j in 0..9 {
            let t = mul(&g[i], &g[j]);
            assert!(ax(&t, &mul(&g[j], &g[i]), 1) == if i == j { ax(&id, &id, 1) } else { Z });
            if i < j {
                b.push(t)
            }
        }
    }
    for i in 0..9 {
        for j in i + 1..9 {
            for k in j + 1..9 {
                b.push(mul(&mul(&g[i], &g[j]), &g[k]));
            }
        }
    }
    assert_eq!(b.len(), 120);
    for (i, a) in b.iter().enumerate() {
        assert!(ax(&tr(a), a, 1) == Z);
        for (j, c) in b.iter().enumerate() {
            assert_eq!(dot(a, c), if i == j { 16 } else { 0 });
        }
    }
    let mut counts = [0; 2];
    for (s, list) in [(&b[0..36]), (&g[..])].iter().enumerate() {
        for m in list.iter() {
            for (i, a) in b.iter().enumerate() {
                let v = ax(&mul(m, a), &mul(a, &tr(m)), 1);
                if v == Z {
                    continue;
                }
                let mut sq = 0;
                for (j, c) in b.iter().enumerate() {
                    let t = dot(&v, c);
                    if t != 0 {
                        assert_eq!(((i < 36) ^ (j < 36)) as usize, s);
                        counts[s] += 1;
                        sq += t * t;
                    }
                }
                assert_eq!(sq, 16 * dot(&v, &v));
            }
        }
    }
    assert!(counts[1] > 0);
    println!("Orthogonal 36+84 basis. 4320 compact and 1080 mixed columns tested; nonzero matrix entries {counts:?}.");
    // Signed rank-one projectors on the two 120s, normalized by 2.
    for sign in [-1, 1] {
        let mut trace = 0;
        for j in 0..120 {
            let t = if j < 36 { -1 } else { 1 };
            let p = [[1, sign * t], [sign * t, 1]];
            for a in 0..2 {
                trace += p[a][a];
                for k in 0..2 {
                    assert_eq!(p[a][0] * p[0][k] + p[a][1] * p[1][k], 2 * p[a][k])
                }
            }
        }
        assert_eq!(trace, 240);
        println!(
            "C={sign}: multiplicity {}, term rank {}, per parity {}",
            trace / 2,
            120 * 65536,
            120 * 32768
        );
    }
}
