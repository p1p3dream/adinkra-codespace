fn main() {
    let creators: [usize; 8] = [0, 1, 2, 4, 8, 3, 5, 6];
    let h = [1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1];
    let q = |label: usize, x: usize| {
        let k = creators
            .iter()
            .position(|&j| j == label || j + label == 15)
            .unwrap();
        let y = x ^ (1 << k);
        let s = if (x & ((1 << k) - 1)).count_ones() % 2 == 0 {
            1
        } else {
            -1
        };
        let c = if label == creators[k] {
            if x < y {
                1
            } else {
                0
            }
        } else if x > y {
            2 * h[label]
        } else {
            0
        };
        (y, c * s)
    };
    let mut omitted = 0;
    let mut kept = 0;
    for mask in 0usize..256 {
        let mut vacuum = 1;
        for i in creators {
            let (m, u) = q(15 - i, mask);
            let (t, v) = q(i, m);
            assert_eq!(t, mask);
            assert_eq!(h[i], h[15 - i]);
            let n = u * v * h[i];
            assert!(n == 0 || n == 2);
            vacuum *= 1 - n / 2;
        }
        assert_eq!(vacuum, (mask == 0) as i32);
        if mask.count_ones() % 2 == 0 {
            if vacuum == 1 {
                kept += 1
            } else {
                omitted += 1
            }
        }
    }
    assert_eq!((kept, omitted), (1, 127));
    // Coevaluation support: left matrix unit e_xy selects input y and arbitrary output x.
    let mut removed = [0; 2];
    let mut quotient = [0; 2];
    for y in (0usize..256).filter(|y| y.count_ones() % 2 == 0) {
        for x in 0usize..256 {
            for a in 0usize..256 {
                let side = if y == 0 { &mut quotient } else { &mut removed };
                side[((a.count_ones() + x.count_ones()) % 2) as usize] += 1;
            }
        }
    }
    assert_eq!(removed, [4161536; 2]);
    assert_eq!(quotient, [32768; 2]);
    let n = quotient.iter().sum::<usize>();
    assert_eq!(n, 1 << 16);
    assert_eq!(n + removed.iter().sum::<usize>(), 8388608);
    println!("removed={removed:?} quotient={quotient:?} differential units={} simple normal factors=256 (given parent wave and invertible restriction)",n-256);
}
