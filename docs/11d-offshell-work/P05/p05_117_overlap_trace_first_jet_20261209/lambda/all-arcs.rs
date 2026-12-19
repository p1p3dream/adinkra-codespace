use std::{array::from_fn as ar, env, fs};
type M = [[i64; 32]; 32];
type V = [i64; 32];
fn mat(f: impl Fn(usize, usize) -> i64) -> M {
    ar(|i| ar(|j| f(i, j)))
}
fn mm(a: &M, b: &M) -> M {
    mat(|i, j| (0..32).map(|k| a[i][k] * b[k][j]).sum())
}
fn mv(a: &M, b: &V) -> V {
    ar(|i| (0..32).map(|k| a[i][k] * b[k]).sum())
}
fn sparse(a: &V) -> Vec<(usize, i64)> {
    a.iter().copied().enumerate().filter(|x| x.1 != 0).collect()
}
fn main() {
    let a = fs::read(env::args().nth(1).unwrap()).unwrap();
    assert_eq!(&a[..8], b"SQPGATE1");
    let g: Vec<_> = (0..11)
        .map(|k| {
            mat(|i, j| {
                let d = 72 + 2 * (1024 * k + 32 * i + j);
                i16::from_le_bytes(a[d..d + 2].try_into().unwrap()) as i64
            })
        })
        .collect();
    let r: V = ar(|i| i64::from(i == 0 || i == 7));
    let a: V = ar(|i| i64::from(i == 24 || i == 31));
    let al: V = ar(|i| if i < 16 { a[i + 16] } else { 0 });
    let labels = [0, 2, 3, 4, 5, 7, 8, 9, 10];
    let mut roots = Vec::new();
    for (i, &k) in labels.iter().enumerate() {
        for &j in &labels[i + 1..] {
            let m = mm(&g[k], &g[j]);
            if mm(&m, &m) == [[0; 32]; 32] {
                roots.push((k, j, m, mv(&m, &r), mv(&m, &a)));
            }
        }
    }
    assert_eq!(roots.len(), 32);
    let find = |wr: V, wa: V| {
        for i in 0..32 {
            for j in i..32 {
                for u in [-2, -1, 0, 1, 2] {
                    for v in [-2, -1, 0, 1, 2] {
                        let (_, _, x, xr, xa) = &roots[i];
                        let (_, _, y, yr, ya) = &roots[j];
                        if ar(|k| u * xr[k] + v * yr[k]) == wr
                            && ar(|k| u * xa[k] + v * ya[k]) == wa
                        {
                            return Some((
                                mat(|k, l| u * x[k][l] + v * y[k][l]),
                                [(roots[i].0, roots[i].1, u), (roots[j].0, roots[j].1, v)],
                            ));
                        }
                    }
                }
            }
        }
        None
    };
    let mut axes = vec![(0, 0, g[0])];
    for i in 2..=5 {
        for d in [-2, 2] {
            axes.push((i, d, mat(|j, k| g[i][j][k] + d * g[i + 5][j][k])));
        }
    }
    for (i, d, x) in axes {
        let aa = mv(&x, &al);
        let ar0 = mv(&x, &r);
        let ar1 = ar(|i| if i >= 16 { ar0[i - 16] } else { 0 });
        if aa == r {
            let t = ar1[24];
            assert_eq!(ar1, a.map(|x| x * t));
            println!("axis {i} {d}: diagonal scales 1+x,1{t:+}y");
            continue;
        }
        let (rr, rv) = find(aa, [0; 32]).unwrap();
        let (pp, pv) = find([0; 32], ar1.map(|v| -v)).unwrap();
        let rpa = mv(&mm(&rr, &pp), &a);
        let c = rpa[24];
        assert_eq!(rpa, a.map(|v| v * c));
        assert_eq!(mm(&rr, &rr), [[0; 32]; 32]);
        assert_eq!(mm(&pp, &pp), [[0; 32]; 32]);
        let jr = rv.into_iter().filter(|x| x.2 != 0).collect::<Vec<_>>();
        let jp = pv.into_iter().filter(|x| x.2 != 0).collect::<Vec<_>>();
        println!(
            "axis {i} {d}: R={jr:?}; P={jp:?}; c={c}; Aa={:?}; Ar={:?}",
            sparse(&aa),
            sparse(&ar1)
        );
    }
}
