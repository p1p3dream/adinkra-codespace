#![allow(dead_code)]
include!("../minimal_tower/edge641/nucleus.inc");
use std::collections::BTreeMap;
const P: i64 = 65521;
fn inv(x: i64) -> i64 {
    let mut t = x;
    let mut y = 1;
    let mut n = P - 2;
    while n != 0 {
        if n % 2 != 0 {
            y = y * t % P;
        }
        n /= 2;
        t = t * t % P;
    }
    y
}
fn main() {
    let args: Vec<u32> = std::env::args()
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    let k = args[0];
    let g = gamma();
    let mut blades = vec![];
    for j in 0u32..512 {
        if args[1..].contains(&j.count_ones()) {
            let b = (0..9)
                .filter(|i| j >> i & 1 == 1)
                .fold(eye(), |a, i| mul(a, g[i]));
            blades.push(b);
        }
    }
    let goal = (0u32..65536).filter(|x| x.count_ones() == k).count() * 16;
    let mut piv = vec![vec![]; 1 << 20];
    let mut used = 0;
    let mut visits = 0u64;
    let mut longest = 0;
    let mut rows = 0;
    for mask in (0u32..65536).filter(|x| x.count_ones() == k - 1) {
        for b in &blades {
            let mut r = BTreeMap::new();
            rows += 1;
            for i in 0..16 {
                if mask >> i & 1 == 0 {
                    let w = mask | 1 << i;
                    let t = b[i];
                    r.insert(
                        w as usize * 16 + (t.unsigned_abs() - 1) as usize,
                        t.signum() as i64 * sign(mask, i),
                    );
                }
            }
            while let Some((&i, &v)) = r.first_key_value() {
                if piv[i].is_empty() {
                    longest = longest.max(r.len());
                    let s = inv(v);
                    piv[i] = r
                        .into_iter()
                        .map(|(j, x)| (j, x * s % P))
                        .collect::<Vec<(usize, i64)>>();
                    assert_eq!(piv[i][0].1.abs() % P, 1);
                    used += 1;
                    break;
                }
                for &(j, a) in &piv[i] {
                    let t = (r.get(&j).copied().unwrap_or(0) - a * v) % P;
                    visits += 1;
                    if t == 0 {
                        r.remove(&j);
                    } else {
                        r.insert(j, t);
                    }
                }
                assert!(visits < 100000000, "bounded pilot");
            }
        }
        if used == goal {
            break;
        }
    }
    println!("k {k} grades {:?} blades {} rows {rows} rank {used}/{goal}, remaining {} maxwidth {longest} visits {visits}",&args[1..],blades.len(),goal-used)
}
