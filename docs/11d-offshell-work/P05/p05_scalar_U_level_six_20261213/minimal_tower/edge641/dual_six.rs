// Alternative split (4,5) Clifford frame from signed bit flips.
// All columns at weight (-1,-1,-1,-1), test rows in unsplit coordinates.
#![allow(dead_code)]
include!("algebra.inc");
fn basis() -> (Vec<G>, G) {
    let mut gs = vec![];
    for j in 0..4 {
        for s in 0..2 {
            gs.push(std::array::from_fn(|k| {
                ((k ^ (1 << j)) + 1) as i32
                    * sign(k as u32, j) as i32
                    * if s == 1 && k >> j & 1 == 1 { -1 } else { 1 }
            }));
        }
    }
    gs.push(std::array::from_fn(|k| {
        (k + 1) as i32 * (-1i32).pow(k.count_ones())
    }));
    let c = prod(&gs, 0xaa);
    for i in 0..16 {
        assert_eq!(im(c, i), 15 - i);
        assert_eq!(sg(c, i), sg(c, 15 - i));
    }
    for i in 0..9 {
        for j in 0..i {
            assert_eq!(mul(gs[i], gs[j]), mul(gs[j], gs[i]).map(|x| -x));
        }
        let a = mul(c, gs[i]);
        for j in 0..16 {
            assert_eq!(im(a, im(a, j)), j);
            assert_eq!(sg(a, im(a, j)), sg(a, j));
        }
    }
    (gs, c)
}
fn main() {
    let (gs, c) = basis();
    let p = 32003i64;
    // Contribution to a weight -1 column uses either two or three occupied slots for each bit.
    let mut index = Fmap::new();
    for j in 0..16usize {
        for m in (0u32..65536).filter(|m| m.count_ones() == 6) {
            if (0..4).all(|i| {
                ((j >> i) & 1)
                    + (0..16usize)
                        .filter(|&l| l >> i & 1 == 1 && m >> l & 1 == 1)
                        .count()
                    == 3
            }) {
                let n = index.len();
                index.insert((m, j), n);
            }
        }
    }
    assert_eq!(index.len(), 1200);
    for grades in [vec![2, 0], vec![2, 1], vec![3]] {
        let mut piv = vec![None::<Vec<i64>>; index.len()];
        let mut found = 0;
        let mut used = 0;
        'search: for a in (0u32..512)
            .rev()
            .filter(|x| grades.contains(&x.count_ones()))
        {
            let g = mul(c, prod(&gs, a));
            for w in (0u32..65536).rev().filter(|x| x.count_ones() == 5) {
                let mut col = vec![];
                for j in 0..16 {
                    let i = im(g, j);
                    if w >> i & 1 == 0 {
                        if let Some(&ix) = index.get(&(w | (1 << i), j)) {
                            let s = sg(g, j) * (-1i64).pow((w >> (i + 1)).count_ones());
                            col.push((ix, s));
                        }
                    }
                }
                if col.is_empty() {
                    continue;
                }
                used += 1;
                let mut row = vec![0; index.len()];
                for (j, b) in col {
                    row[j] = b;
                }
                for i in 0..row.len() {
                    let t = row[i] % p;
                    if t == 0 {
                        continue;
                    }
                    if let Some(v) = &piv[i] {
                        for (x, &y) in row[i + 1..].iter_mut().zip(&v[i + 1..]) {
                            *x -= t * y
                        }
                    } else {
                        let mut b = t;
                        let mut n = p - 2;
                        let mut u = 1;
                        while n != 0 {
                            if n & 1 == 1 {
                                u = u * b % p;
                            }
                            n >>= 1;
                            b = b * b % p;
                        }
                        assert_eq!((t * u).rem_euclid(p), 1);
                        for x in &mut row[i..] {
                            *x = (*x % p) * u % p;
                        }
                        piv[i] = Some(row);
                        found += 1;
                        if found == index.len() {
                            break 'search;
                        }
                        break;
                    }
                }
            }
        }
        println!("split Clifford negative weight grades {grades:?}: {found}/1200 mod {p}, {used} nonempty rows inspected");
        assert_eq!(found, 1200);
    }
}
