use std::collections::BTreeMap;
type W = [i32; 4];
type Ch = BTreeMap<W, i64>;
fn mul(a: &Ch, b: &Ch) -> Ch {
    let mut z = Ch::new();
    for (x, n) in a {
        for (y, m) in b {
            *z.entry(std::array::from_fn(|i| x[i] + y[i])).or_default() += n * m;
        }
    }
    z.retain(|_, v| *v != 0);
    z
}
fn main() {
    // Weights scaled by four: each Clifford spin weight is half of a signed sum of 8 spinor weights.
    let mut ch = Ch::from([([0; 4], 1)]);
    for i in 0..8 {
        let v: W = std::array::from_fn(|k| if i >> k & 1 == 0 { 1 } else { -1 });
        ch = mul(&ch, &Ch::from([(v, 1), (v.map(|u| -u), 1)]));
    }
    let mut roots = vec![];
    for i in 0..4 {
        let mut a = [0; 4];
        a[i] = -4;
        roots.push(a);
        for j in i + 1..4 {
            for s in [-4, 4] {
                a[j] = s;
                roots.push(a);
                a[j] = 0;
            }
        }
    }
    let mut denom = Ch::from([([0; 4], 1)]);
    for a in roots {
        denom = mul(&denom, &Ch::from([([0; 4], 1), (a, -1)]));
    }
    let dominant = |a: &Ch| -> Ch {
        mul(a, &denom)
            .into_iter()
            .filter(|(u, _)| u[0] >= u[1] && u[1] >= u[2] && u[2] >= u[3] && u[3] >= 0)
            .collect()
    };
    let d = dominant(&ch);
    assert_eq!(
        d,
        Ch::from([([8, 0, 0, 0], 1), ([4, 4, 4, 0], 1), ([6, 2, 2, 2], 1)])
    );
    assert_eq!(ch.values().sum::<i64>(), 256);
    let test = |a: &Ch| mul(a, &denom).get(&[0; 4]).copied().unwrap_or(0);
    assert_eq!(test(&ch), 0);
    assert_eq!(test(&mul(&ch, &ch)), 3);
    let mut plant = ch.clone();
    *plant.entry([0; 4]).or_default() += 1;
    assert_eq!(test(&plant), 1);
    let dims = [9 * 10 / 2 - 1, 9 * 8 * 7 / 6, (9 - 1) * 16];
    assert_eq!(dims, [44, 84, 128]);
    println!("Spin9 radical spinor highest weights x4={d:?} dimensions={dims:?}, trivial=0, tensor-square trivial=3, planted trivial=1");
    // Hyperbolic 32-label simple: dimension of PBW algebra, independent of the mask selection.
    let mut s = 1u64;
    while s * s < 1u64 << 32 {
        s *= 2;
    }
    assert_eq!(s * s, 1u64 << 32);
    assert_eq!(s * 128, 8388608);
    assert_eq!(s * 127, 8323072);
    assert_eq!(s - 256, 65280);
    println!("generic simple={s}, parent minus 127 simples={}, Spin9 necessary lower bound under the stated action={}",8388608-127*s,s*44);
}
