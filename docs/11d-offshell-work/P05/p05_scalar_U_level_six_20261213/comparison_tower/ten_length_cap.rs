use std::collections::BTreeMap;
type W = [i32; 3];
fn q(i: usize) -> W {
    std::array::from_fn(|j| if i >> j & 1 == 0 { -1 } else { 1 })
}
fn plus(x: W, y: W) -> W {
    std::array::from_fn(|i| x[i] + y[i])
}
fn main() {
    let rho = [5, 3, 1];
    for count in [4, 5] {
        let mut table = BTreeMap::new();
        for m in (0usize..256).filter(|m| m.count_ones() == count) {
            let x = (0..8).filter(|i| m >> i & 1 == 1).map(q).fold([0; 3], plus);
            for i in 0..8 {
                for j in 0..=i {
                    for k in 0..=j {
                        *table
                            .entry(plus(plus(x, q(i)), plus(q(j), q(k))))
                            .or_insert(0i64) += 1;
                    }
                }
            }
        }
        let target = if count == 5 { [4, 4, 0] } else { [5, 5, 1] };
        let mut n = 0;
        for ix in [
            [0, 1, 2],
            [1, 2, 0],
            [2, 0, 1],
            [1, 0, 2],
            [2, 1, 0],
            [0, 2, 1],
        ] {
            let parity = if ix[1] == (ix[0] + 1) % 3 { 1 } else { -1 };
            for j in 0usize..8 {
                let w: W = std::array::from_fn(|i| target[i] + rho[i] - rho[ix[i]] * q(j)[i]);
                n += parity
                    * q(j).iter().product::<i32>() as i64
                    * table.get(&w).copied().unwrap_or(0);
            }
        }
        println!(
            "length {count} source {} Spin7 target {target:?} multiplicity {n}",
            table.values().sum::<i64>()
        );
        if count == 5 {
            assert_eq!(n, 1)
        }
    }
}
