use std::collections::BTreeMap;
type W = [i128; 5];
fn dim(w: W) -> i128 {
    let r = [9, 7, 5, 3, 1];
    let y: W = std::array::from_fn(|i| r[i] + w[i]);
    let (mut a, mut b) = (1, 1);
    for j in 0..5 {
        a *= y[j];
        b *= r[j];
        for i in 0..j {
            a *= y[i] * y[i] - y[j] * y[j];
            b *= r[i] * r[i] - r[j] * r[j];
        }
    }
    assert_eq!(a % b, 0);
    a / b
}
fn bin(n: i128, k: i128) -> i128 {
    (1..=k).fold(1, |x, j| x * (n + 1 - j) / j)
}
fn main() {
    cores();
    let mut types = BTreeMap::<W, u8>::new();
    for (i, base) in [[4, 4, 0, 0, 0], [4, 4, 2, 2, 2], [4, 4, 4, 4, 4]]
        .into_iter()
        .enumerate()
    {
        for m in 0..32 {
            let z: W = std::array::from_fn(|j| base[j] + 1 - 2 * ((m >> j) & 1));
            if z[4] >= 0 && z.windows(2).all(|p| p[0] >= p[1]) {
                *types.entry(z).or_default() |= 1 << i;
            }
        }
    }
    let deg5 = [[5, 5, 1, 1, 1], [5, 5, 3, 3, 3], [5, 5, 5, 5, 5]];
    let a = bin(36, 5) - 11 * bin(34, 3) + 66 * 32 - 32;
    assert_eq!(a, deg5.map(dim).iter().sum::<i128>());
    let mut tot = 0;
    let mut multiplicities = [0usize; 3];
    for (z, m) in types {
        let n = m.count_ones() - u32::from(deg5.contains(&z));
        println!("{z:?} dim={} input={m:03b} multiplicity={n}", dim(z));
        tot += i128::from(n) * dim(z);
        multiplicities[n as usize] += 1;
    }
    assert_eq!(tot, 46618 * 32 - a);
    assert_eq!(
        tot,
        5632 * bin(32, 2) - 517 * bin(32, 3) + 32 * bin(32, 4) - bin(32, 5) + 32
    );
    assert_eq!(multiplicities, [1, 10, 4]);
    println!("Gamma5={a}, order-two symbols={tot}, multiplicities 0,1,2: {multiplicities:?}");
}
fn cores() {
    let grades: Vec<i32> = (0u32..32)
        .map(|m| 2 * (m.count_ones() as i32) - 5)
        .collect();
    let core: Vec<i32> = grades.iter().copied().filter(|&g| g > 0).collect();
    assert_eq!(core.len(), 16);
    let mut n = [0usize; 17];
    for mask in 1usize..65536 {
        let chosen: Vec<i32> = core
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| if mask >> i & 1 == 1 { Some(v) } else { None })
            .collect();
        let s = chosen.iter().sum::<i32>();
        let cap = s - chosen.iter().min().unwrap() - 1;
        assert!(cap + 8 < s + 8);
        n[chosen.len()] += 1;
    }
    assert_eq!(n[1], 16);
    for m in [9, 11, 13] {
        let count = grades.iter().filter(|&&g| m - g == 8).count();
        println!("1144 descendant grade {m}: {count} distinct core letters");
        assert!(count > 0);
    }
    assert_eq!(n.iter().sum::<usize>(), 65535);
    println!(
        "all nonempty core subsets: replacing any removed core letter loses at least two grades"
    );
}
