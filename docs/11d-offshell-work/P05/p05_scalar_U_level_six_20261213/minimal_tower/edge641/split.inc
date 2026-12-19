fn restricted(gs: &[G], mask: u32, n: u32) -> Form {
    let mut m = Form::new();
    for b in (0u32..512).filter(|q| q.count_ones() == 2 && (q & mask).count_ones() == n) {
        let u = prod(gs, b);
        let v = mul(u, prod(gs, mask));
        for j in 0..16 {
            let i = im(u, j);
            if i >= j {
                continue;
            }
            for k in 0..16 {
                if i == k || j == k {
                    continue;
                }
                let r = (1 << i) | (1 << j);
                let h = (r | (1 << k)) * 16 + im(v, k) as u32;
                *m.entry(h).or_default() += sg(u, j) * sg(v, k) * sign(r, k);
            }
        }
    }
    m.retain(|_, x| *x != 0);
    m
}
