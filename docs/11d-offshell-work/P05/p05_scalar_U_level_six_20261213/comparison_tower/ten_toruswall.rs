// Integer controls for the central phase and the transverse polynomial tower.
fn main() {
    // Contraction i_e0 on a 3-form in dimension 11, tested as a coordinate map.
    let mut hits = [[0; 11]; 11];
    let mut all = 0;
    for i in 0..11 {
        for j in i + 1..11 {
            for k in j + 1..11 {
                all += 1;
                if i == 0 {
                    hits[j][k] += 1;
                }
            }
        }
    }
    assert_eq!(all, 165);
    let mut rank = 0;
    for j in 1..11 {
        for k in j + 1..11 {
            assert_eq!(hits[j][k], 1);
            rank += 1;
        }
    }
    println!(
        "3-form {} contraction rank {} kernel {}",
        all,
        rank,
        all - rank
    );
    // Tracefree symmetric square A A^t: all off-diagonals via (ij,kj);
    // diagonal differences from Eij and Ekj.
    let mut off = 0;
    let mut diag = 0;
    for i in 0..9 {
        for k in i + 1..9 {
            let j = (0..9).find(|&j| j != i && j != k).unwrap();
            for sign in [-1i32, 1] {
                let mut a = [[0; 9]; 9];
                a[i][j] = 1;
                a[j][i] = -1;
                a[k][j] = sign;
                a[j][k] = -sign;
                assert_eq!((0..9).map(|l| a[i][l] * a[k][l]).sum::<i32>(), sign);
            }
            off += 1;
            if k == 8 {
                let d: [i32; 9] = std::array::from_fn(|l| {
                    ((l == i || l == j) as i32) - ((l == k || l == j) as i32)
                });
                assert_eq!(d.iter().sum::<i32>(), 0);
                assert_eq!((d[i], d[k]), (1, -1));
                diag += 1;
            }
        }
    }
    assert_eq!(off + diag, 44);
    println!("quadratic rank {}+{}", off, diag);
    for d in 0..=16 {
        let mut a = 0i32;
        let mut b = 0i32;
        for n in 0u32..1 << d {
            match n.count_ones() % 4 {
                0 => a += 1,
                1 => b += 1,
                2 => a -= 1,
                _ => b -= 1,
            }
        }
        assert_eq!(a * a + b * b, 1 << d);
        let mut active = 0;
        for _ in 0..4 {
            if a == 0 {
                active += 1;
            }
            (a, b) = (-b, a);
        }
        assert_eq!(active, if d % 2 == 0 { 2 } else { 0 });
        println!("d={d} Fock=({a},{b}) imaginary twists={active}/4");
    }
    // D5 orientation phase on restriction of B5 Sym^k_0: sum D harmonics
    // at (-I), compared with a direct trace of the symmetric-power basis.
    fn ch(n: u64, k: u64) -> u64 {
        (1..=k).fold(1, |a, j| a * (n + j - 1) / j)
    }
    fn harm(n: u64, k: u64) -> i64 {
        (ch(n, k) - if k > 1 { ch(n, k - 2) } else { 0 }) as i64
    }
    for k in 0..=64 {
        let t = (0..=k)
            .map(|j| (-1i64).pow(j as u32) * harm(10, j))
            .sum::<i64>();
        // (1-t^2)/((1-t)(1+t)^10)=(1+t)^-9
        assert_eq!(t, (-1i64).pow(k as u32) * ch(9, k) as i64);
        assert_eq!((0..=k).map(|j| harm(10, j)).sum::<i64>(), harm(11, k));
    }
    println!("65 orientation traces agree");
    let z = [1i32, 2, 3, 4, 5];
    for parity in 0..2 {
        let v: Vec<_> = (0u32..32)
            .filter(|s| s.count_ones() % 2 == parity)
            .map(|s| {
                -z.iter()
                    .enumerate()
                    .map(|(i, x)| if (s >> i) & 1 == 0 { *x } else { -*x })
                    .sum::<i32>()
            })
            .collect();
        assert_eq!(v.len(), 16);
        let bound = *v.iter().max().unwrap();
        assert_eq!(bound, 13 + 2 * parity as i32);
        println!(
            "five-plane parity {parity} signatures {} mass bound {bound}",
            v.len()
        );
    }
}
