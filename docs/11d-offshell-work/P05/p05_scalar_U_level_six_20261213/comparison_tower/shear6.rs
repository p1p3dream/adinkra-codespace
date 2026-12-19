// Chevalley differential on the invariant V tensor exterior^3 V channel.
// c(x1..x5) = sum e_i tensor star(e_i wedge x1 wedge ... wedge x5).
fn star(head: u32, tail: u32) -> (usize, i32) {
    if head & tail != 0 {
        return (0, 0);
    }
    let m = head | tail;
    let mut a = 0;
    for i in 0..9 {
        if head >> i & 1 != 0 {
            a += (tail & ((1 << i) - 1)).count_ones();
        }
    }
    for i in 0..9 {
        if m >> i & 1 != 0 {
            a += ((!m) & ((1 << i) - 1)).count_ones();
        }
    }
    ((511 ^ m) as usize, 1 - 2 * (a % 2) as i32)
}
fn main() {
    let mut n = 0;
    let mut support = 0;
    for v in 0..512u32 {
        if v.count_ones() != 6 {
            continue;
        }
        let mut a = [0i32; 512];
        let mut wrong = [0i32; 512];
        for i in 0..9 {
            if v >> i & 1 == 0 {
                continue;
            }
            let term = 1 << i;
            let (z, p) = star(term, v ^ term);
            let s = 1 - 2 * ((v & (term - 1)).count_ones() % 2) as i32;
            a[z] += s * p;
            wrong[z] += p;
        }
        let (z, p) = star(0, v);
        assert_eq!(a[z], 6 * p);
        assert_ne!(wrong[z], a[z]);
        for j in 0..512 {
            assert_eq!(a[j], if j == z { 6 * p } else { 0 });
            n += 1;
            if a[j] != 0 {
                support += 1;
            }
        }
    }
    assert_eq!(support, 84);
    println!("84 inputs, {n} padded entries, {support} nonzero; normalized d(c)=6 star; sign omission rejected on all 84");
}
