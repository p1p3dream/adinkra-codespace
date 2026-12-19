// At z = empty + first triple. Grade by the half-sum of last two coordinates.
#[allow(dead_code)]
mod literal {
    include!("symbol.rs");
    use super::bil;
    pub fn check() {
        let grade = |i: usize| match i {
            3 | 4 => 1,
            8 | 9 => -1,
            _ => 0,
        };
        let s = |m: usize| 1 - (m & 24).count_ones() as i32;
        let mut pars = vec![];
        let mut bos = vec![];
        let mut pf = [0; 5];
        let mut wf = [0; 5];
        for m in 0..32 {
            pf[(s(m) + 2) as usize] += 1;
        }
        for i in 0..11 {
            for m in 0..32 {
                wf[(grade(i) + s(m) + 2) as usize] += 1;
            }
            let mut r = [0; 352];
            set(&mut r, 0, 1, bil(i, None));
            pars.push((grade(i), r));
            for j in 0..=i {
                let mut r = [0; 352];
                set(&mut r, i, 1, bil(j, None));
                set(&mut r, j, 1, bil(i, None));
                bos.push((grade(i) + grade(j), r));
                if i == j {
                    continue;
                }
                let mut r = [0; 352];
                set(&mut r, 0, 1, bil(i, Some(j)));
                pars.push((grade(i) + grade(j), r));
                for k in 0..j {
                    let mut r = [0; 352];
                    set(&mut r, i, 1, bil(j, Some(k)));
                    set(&mut r, j, 1, bil(k, Some(i)));
                    set(&mut r, k, 1, bil(i, Some(j)));
                    bos.push((grade(i) + grade(j) + grade(k), r));
                }
            }
        }
        for (i, (mut h, rows)) in [(pf, pars), (wf, bos)].into_iter().enumerate() {
            let mut ranks = [0; 5];
            for (g, row) in &rows {
                h[(g + 2) as usize] += 1;
                for (a, &v) in row.iter().enumerate() {
                    if v != 0 {
                        assert_eq!(*g, 1 + s(a % 32) + if i == 1 { grade(a / 32) } else { 0 });
                    }
                }
            }
            for j in 1..5 {
                let block: Vec<_> = rows
                    .iter()
                    .filter(|(g, _)| *g + 2 == j as i32)
                    .map(|(_, v)| *v)
                    .collect();
                ranks[j] = rank(&block);
                h[j] -= ranks[j];
                h[j - 1] -= ranks[j];
            }
            if i == 0 {
                assert_eq!(ranks, [0, 0, 8, 16, 1]);
                assert_eq!(h, [1, 16, 24, 7, 0]);
            } else {
                assert_eq!(ranks, [0, 16, 67, 58, 10]);
                assert_eq!(h, [10, 63, 114, 78, 16]);
            }
            println!("block {i}, ranks {ranks:?}, homology -2..2 {h:?}");
        }
    }
}
#[allow(dead_code)]
mod model {
    include!("pure.rs");
    pub fn bil(i: usize, j: Option<usize>) -> Spin {
        let mut z = [0; 32];
        z[0] = 1;
        z[7] = 1;
        let v = match j {
            None => act(i, z),
            Some(j) => {
                let a = act(i, act(j, z));
                let b = act(j, act(i, z));
                std::array::from_fn(|k| a[k] - b[k])
            }
        };
        std::array::from_fn(|k| {
            let mut e = [0; 32];
            e[k] = 1;
            pairing(e, v)
        })
    }
}
use model::bil;
fn main() {
    literal::check();
}
