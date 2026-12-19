#![allow(dead_code)]
mod frame {
    include!("../p05_117_spinor1408_input_20261209/check.rs");
    fn scale(m: &M, k: i32) -> M {
        std::array::from_fn(|i| std::array::from_fn(|j| k * m[i][j]))
    }
    fn sum(a: &M, b: &M) -> M {
        std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j]))
    }
    fn half(a: &M) -> M {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                assert_eq!(a[i][j] % 2, 0);
                a[i][j] / 2
            })
        })
    }
    fn tr(a: &M) -> M {
        std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
    }
    fn id() -> M {
        std::array::from_fn(|i| std::array::from_fn(|j| i32::from(i == j)))
    }
    pub fn verify() {
        let raw = fs::read(std::env::args().nth(1).unwrap()).unwrap();
        assert_eq!(&raw[..8], b"SQPGATE1");
        let m: [M; 11] = std::array::from_fn(|a| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let p = 72 + 2 * (a * 1024 + i * 32 + j);
                    i32::from(i16::from_le_bytes([raw[p], raw[p + 1]])) * 2
                })
            })
        });
        let z = half(&m[0]);
        let mut screen = vec![z];
        for a in 2..=5 {
            for sign in [1, -1] {
                screen.push(half(&sum(&m[a], &scale(&m[D[a]], sign))));
            }
        }
        let n = sum(&m[1], &m[6]);
        let p = sum(&m[1], &scale(&m[6], -1));
        screen.push(n);
        if let Some(path) = std::env::args().nth(2) {
            let mut controls: BTreeMap<(usize, usize), M> = BTreeMap::new();
            for line in fs::read_to_string(path).unwrap().lines() {
                let x: Vec<i32> = line
                    .split_whitespace()
                    .map(|z| z.parse().unwrap())
                    .collect();
                assert_eq!(x.len(), 7);
                assert_eq!(2 * x[5] % x[6], 0);
                controls
                    .entry((x[0] as usize, x[1] as usize))
                    .or_insert([[0; 32]; 32])[x[3] as usize][x[4] as usize] += 2 * x[5] / x[6];
            }
            assert_eq!(controls.len(), 45);
            for ((a, b), x) in controls {
                assert_eq!(
                    x,
                    prod(&screen[b], &screen[a]),
                    "native control {:?}",
                    (a, b)
                );
            }
            println!("PASS native 45 marked generator tables at delta=1");
        }
        // For four mixed-sign planes the factor is 2cJ; product c^4=1.
        // For the (0,9) plane H5=J_(0,9)/(-2c), so 2cH5=-J_(0,9).
        let mut native = id();
        let mut geometric = id();
        for (a, b) in [(1, 2), (3, 4), (5, 6), (7, 8), (0, 9)] {
            let ab = prod(&screen[b], &screen[a]);
            let gt = prod(&tr(&screen[b]), &tr(&screen[a]));
            assert_eq!(gt, scale(&tr(&ab), -1));
            let (ab, gt) = if a == 0 {
                (scale(&half(&ab), -1), scale(&half(&gt), -1))
            } else {
                (ab, gt)
            };
            native = prod(&native, &ab);
            geometric = prod(&geometric, &gt);
        }
        let expected: M = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i < 16 && j == i + 16 {
                    1
                } else if i >= 16 && j + 16 == i {
                    -1
                } else {
                    0
                }
            })
        });
        assert_eq!(native, expected);
        assert_eq!(geometric, scale(&tr(&native), -1));
        assert_eq!(prod(&geometric, &geometric), scale(&id(), -1));
        let p_dual = tr(&p);
        assert_eq!(prod(&p_dual, &p_dual), scale(&id(), -4));
        println!(
            "native Z λ15 and λ31: {:?} {:?}",
            col(&native, 15).collect::<Vec<_>>(),
            col(&native, 31).collect::<Vec<_>>()
        );
        println!(
            "geometric Z λ15 and λ31: {:?} {:?}",
            col(&geometric, 15).collect::<Vec<_>>(),
            col(&geometric, 31).collect::<Vec<_>>()
        );
        println!(
            "geometric Γp λ15 and λ31: {:?} {:?}",
            col(&p_dual, 15).collect::<Vec<_>>(),
            col(&p_dual, 31).collect::<Vec<_>>()
        );
        let sign = if scale(&geometric, 2) == p_dual {
            1
        } else {
            -1
        };
        assert_eq!(scale(&geometric, 2 * sign), p_dual);
        println!("Exact all 32 labels: geometric Z = {sign} Γ(p)/2");
    }
}
fn main() {
    frame::verify();
}
