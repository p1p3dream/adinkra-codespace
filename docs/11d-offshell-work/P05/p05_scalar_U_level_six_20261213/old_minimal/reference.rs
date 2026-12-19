// Reference on exterior words 1,c,d,cd. The reversing spin element is
// (-I,+I), so undotted creation changes sign, dotted contraction does not.
fn parity(i: usize) -> i32 {
    (-1i32).pow(i.count_ones())
}
fn wedge(i: usize, j: usize) -> i32 {
    if i ^ j != 3 {
        0
    } else if i == 2 {
        -1
    } else {
        1
    }
}
fn verify(z: [i32; 2], shift: i32) -> usize {
    let mut violations = 0;
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..2 {
                for del in [false, true] {
                    let b = 1 << k;
                    let op = |x: usize| {
                        if (x & b != 0) == del {
                            parity(x & (b - 1))
                        } else {
                            0
                        }
                    };
                    let twist = |x| if shift == 0 { 1 } else { parity(x) };
                    // Same weight on the two contractions, 1 or t. Compare its coefficient.
                    let lhs = twist(i) * wedge(i, j ^ b) * op(j);
                    let rhs = twist(i ^ b)
                        * wedge(i ^ b, j)
                        * op(i)
                        * z[usize::from(del)]
                        * parity(i ^ b)
                        * (-1i32).pow(shift as u32);
                    violations += usize::from(lhs != rhs);
                }
            }
        }
    }
    violations
}
fn main() {
    for shift in 0..=1 {
        assert_eq!(verify([-1, 1], shift), 0);
        assert!(verify([1, 1], shift) > 0);
        assert!(verify([-1, -1], shift) > 0);
    }
    for i in 0..4 {
        assert_eq!((0..4).map(|j| wedge(i, j).abs()).sum::<i32>(), 1)
    }
    println!("opposite spin lift (-I,+I): complementary unit Ward form, both shifts; wrong creation and contraction signs rejected");
}
