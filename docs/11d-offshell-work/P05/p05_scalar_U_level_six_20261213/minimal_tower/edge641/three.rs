#![allow(dead_code)]
include!("low.inc");
fn test(k: u32, w: W, ad: &[Mat]) {
    let mut rows = Map::<u32, Map<u32, i64>>::new();
    let mut n = 0;
    for m in (0u32..65536).filter(|m| m.count_ones() == k) {
        let t = (0..16)
            .filter(|j| m >> j & 1 != 0)
            .fold([0; 4], |x, j| sum(x, wt(j)));
        for j in 0..16 {
            if sum(t, wt(j)) != w {
                continue;
            }
            for i in 0..16 {
                if m >> i & 1 == 0 {
                    continue;
                }
                for (a, g) in ad.iter().enumerate() {
                    let z = s(i) * g[15 - i][j] * sig(m, i);
                    if z != 0 {
                        rows.entry((m ^ (1 << i)) * 128 + a as u32)
                            .or_default()
                            .insert(n, z);
                    }
                }
            }
            n += 1;
        }
    }
    let r = rows.len();
    let mut rows = rows.into_values().collect::<Vec<_>>();
    rows.sort_by_key(|x| x.len());
    let mut base = HashMap::new();
    for row in rows {
        pivot(row, &mut base);
        if base.len() == n as usize {
            break;
        }
    }
    println!(
        "k {k} weight {w:?} rows {r} cols {n} rank {} loss {}",
        base.len(),
        n as usize - base.len()
    );
}
fn main() {
    let mut v = [[0; 16]; 16];
    for i in 0usize..16 {
        v[i][i] = (-1i64).pow(i.count_ones());
    }
    let mut gam = vec![v];
    for j in 0..4 {
        for b in [true, false] {
            gam.push(prod(op(j, b), v));
        }
    }
    let mut g = vec![];
    for i in 0..9 {
        for j in 0..i {
            for l in 0..j {
                g.push(prod(bracket(gam[i], gam[j]), gam[l]).map(|r| r.map(|x| x * 2)));
                let s = prod(gam[l], bracket(gam[i], gam[j]));
                let t = g.last_mut().unwrap();
                for ii in 0..16 {
                    for jj in 0..16 {
                        t[ii][jj] = t[ii][jj] / 2 + s[ii][jj];
                    }
                }
            }
        }
    }
    assert_eq!(g.len(), 84);
    for k in [6, 5, 4] {
        test(k, [((k + 1) % 2) as i16; 4], &g);
    }
}
