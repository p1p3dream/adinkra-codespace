use std::{array::from_fn, env, fs};
type M = [[i64; 32]; 32];
type V = [i64; 32];
type J = [i64; 5]; // 1,x,y,x²,xy
fn mat(f: impl Fn(usize, usize) -> i64) -> M {
    from_fn(|i| from_fn(|j| f(i, j)))
}
fn mul(a: &M, b: &M) -> M {
    mat(|i, j| (0..32).map(|k| a[i][k] * b[k][j]).sum())
}
fn mv(a: &M, b: &V) -> V {
    from_fn(|i| (0..32).map(|k| a[i][k] * b[k]).sum())
}
fn prod(a: J, b: J) -> J {
    [
        a[0] * b[0],
        a[1] * b[0] + a[0] * b[1],
        a[2] * b[0] + a[0] * b[2],
        a[3] * b[0] + a[1] * b[1] + a[0] * b[3],
        a[4] * b[0] + a[1] * b[2] + a[2] * b[1] + a[0] * b[4],
    ]
}
fn rec(slots: &[J; 32], d: usize, i: usize, r: usize, p: J, o: &mut [[usize; 5]; 5]) {
    if d == 0 {
        for j in 0..5 {
            o[r][j] += usize::from(p[j] != 0)
        }
        return;
    }
    for t in i..32 {
        let x = prod(p, slots[t]);
        if x != [0; 5] {
            rec(slots, d - 1, t, r + usize::from(t < 16), x, o)
        }
    }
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
    let r: V = from_fn(|i| i64::from(i == 0 || i == 7));
    let a: V = from_fn(|i| i64::from(i == 24 || i == 31));
    let al: V = from_fn(|i| if i < 16 { a[i + 16] } else { 0 });
    let ax = |i: usize, s: i64| mat(|j, k| g[i][j][k] + s * g[i + 5][j][k]);
    let aligned = ax(2, -2);
    assert_eq!(mv(&aligned, &al)[..16], r[..16]);
    assert_eq!(
        mv(&aligned, &r)[..16],
        a[16..].iter().map(|x| -2 * x).collect::<Vec<_>>()
    );
    let ap = ax(3, -2);
    let l = mul(&g[7], &g[8]);
    let m = mul(&g[3], &g[7]);
    let u = mul(&g[2], &g[3]);
    let n = mul(&g[2], &g[8]);
    let rr = mat(|i, j| 2 * l[i][j] + m[i][j]);
    let pp = mat(|i, j| u[i][j] - 2 * n[i][j]);
    assert_eq!(mul(&rr, &rr), [[0; 32]; 32]);
    assert_eq!(mul(&pp, &pp), [[0; 32]; 32]);
    assert_eq!(mv(&rr, &a), [0; 32]);
    assert_eq!(mv(&pp, &r), [0; 32]);
    assert_eq!(mv(&rr, &r)[..16], mv(&ap, &al)[..16]);
    assert_eq!(
        mv(&pp, &a)[16..],
        mv(&ap, &r)[..16].iter().map(|x| -x).collect::<Vec<_>>()
    );
    assert_eq!(mv(&mul(&rr, &pp), &a), a.map(|v| -2 * v));
    // Compare all 32 linear jets under the exact arc, including mixed cancellation.
    let arc: [J; 32] = from_fn(|i| {
        let x = mv(&rr, &r)[i];
        let y = -mv(&pp, &a)[i];
        let xy = -mv(&mul(&rr, &pp), &a)[i] - 2 * a[i];
        [r[i] + a[i], x, y, 0, xy]
    });
    let direct = |m: &M| -> [J; 32] {
        let aa = mv(m, &al);
        let ar = mv(m, &r);
        from_fn(|i| {
            [
                r[i] + a[i],
                if i < 16 { aa[i] } else { 0 },
                if i >= 16 { ar[i - 16] } else { 0 },
                0,
                0,
            ]
        })
    };
    assert_eq!(arc, direct(&ap));
    assert_eq!(
        direct(&aligned),
        from_fn(|i| [r[i] + a[i], r[i], -2 * a[i], 0, 0])
    );
    let mut axes = vec![("Γ0".to_string(), g[0])];
    for i in 2..=5 {
        for s in [-2, 2] {
            axes.push((format!("Γ{i}{s:+}Γ{}", i + 5), ax(i, s)));
        }
    }
    for (name, g) in axes {
        let x = mv(&g, &al);
        let ar = mv(&g, &r);
        let y: V = from_fn(|i| if i >= 16 { ar[i - 16] } else { 0 });
        let slots = direct(&g);
        let mut n3 = [[0; 5]; 5];
        let mut n4 = [[0; 5]; 5];
        rec(&slots, 3, 0, 0, [1, 0, 0, 0, 0], &mut n3);
        rec(&slots, 4, 0, 0, [1, 0, 0, 0, 0], &mut n4);
        println!(
            "{name}\tx={:?}\ty={:?}\tcubic={n3:?}\tquartic={n4:?}",
            sparse(&x),
            sparse(&y)
        );
    }
}
