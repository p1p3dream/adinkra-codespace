#![allow(dead_code)]
mod frame {
    include!("../../../p05_117_spinor1408_input_20261209/check.rs");
    fn plus(a: &T, b: &T, c: i32) -> T {
        let mut o = a.clone();
        for (&k, &v) in b {
            add(&mut o, k, c * v);
        }
        o
    }
    fn scale(a: &T, s: i32) -> T {
        a.iter()
            .filter_map(|(&k, &v)| (s * v != 0).then_some((k, s * v)))
            .collect()
    }
    fn ip(t: &T, dot: fn(usize) -> i32) -> V {
        let mut z = V::new();
        for (&(a, b, j), &x) in t {
            add(&mut z, (b, j), dot(a) * x);
            add(&mut z, (a, j), -dot(b) * x);
        }
        z
    }
    fn gvec(gs: &[M; 11], t: &T, a: usize, b: usize, cb: i32) -> T {
        let mut z = T::new();
        for (&(i, j, s), &x) in t {
            for (m, c) in col(&gs[a], s).chain(col(&gs[b], s).map(|(m, c)| (m, c * cb))) {
                add(&mut z, (i, j, m), x * c);
            }
        }
        z
    }
    fn op(gs: &[M; 11], a: usize, b: usize, t: &T) -> T {
        assert!(a < b);
        let z = act_t(a, b, &spin(gs, a, b), t);
        z.into_iter()
            .map(|(k, c)| {
                assert_eq!(c % 2, 0);
                (k, c / 2)
            })
            .collect()
    }
    fn jn(gs: &[M; 11], a: usize, t: &T) -> T {
        let la = if a < 1 {
            op(gs, a, 1, t)
        } else {
            scale(&op(gs, 1, a, t), -1)
        };
        let lb = if a < 6 {
            op(gs, a, 6, t)
        } else {
            scale(&op(gs, 6, a, t), -1)
        };
        plus(&la, &lb, 2)
    }
    fn lift_n28(gs: &[M; 11], u: &V) -> T {
        let mut z = T::new();
        for (&(a, s), &x) in u {
            wedge(&mut z, 1, a, s, 7 * x);
            wedge(&mut z, 6, a, s, 14 * x);
            for b in E {
                for (r, c) in col(&gs[1], s).chain(col(&gs[6], s).map(|(j, c)| (j, 2 * c))) {
                    for (j, d) in col(&gs[D[b]], r) {
                        wedge(&mut z, b, a, j, -x * c * d);
                    }
                }
            }
        }
        z
    }
    fn compact_rank(gs: &[M; 11], root: T) -> usize {
        const P: i32 = 65521;
        fn rem(x: i64) -> i32 {
            x.rem_euclid(i64::from(P)) as i32
        }
        fn inv(x: i32) -> i32 {
            let (mut n, mut z, mut x) = (P - 2, 1, x);
            while n > 0 {
                if n % 2 == 1 {
                    z = rem(i64::from(z) * i64::from(x));
                }
                x = rem(i64::from(x) * i64::from(x));
                n /= 2;
            }
            z
        }
        let mut q = std::collections::VecDeque::from([root]);
        let mut piv = BTreeMap::<(usize, usize, usize), T>::new();
        while let Some(mut x) = q.pop_front() {
            x.retain(|_, c| {
                *c = rem(i64::from(*c));
                *c != 0
            });
            while let Some((&l, &y)) = x.first_key_value() {
                if let Some(v) = piv.get(&l) {
                    for (&i, &c) in v {
                        let v = rem(i64::from(x.get(&i).copied().unwrap_or(0))
                            - i64::from(c) * i64::from(y));
                        if v != 0 {
                            x.insert(i, v);
                        } else {
                            x.remove(&i);
                        }
                    }
                } else {
                    let s = inv(y);
                    for v in x.values_mut() {
                        *v = rem(i64::from(*v) * i64::from(s));
                    }
                    for (j, &a) in E.iter().enumerate() {
                        for &b in &E[j + 1..] {
                            q.push_back(op(gs, a, b, &x));
                        }
                    }
                    piv.insert(l, x);
                    break;
                }
            }
        }
        piv.len()
    }
    include!("../../compile.inc.rs");
    pub fn run() {
        use serde_json::{Value,json};
        use sha2::{Sha256,Digest};
        let a:Vec<_>=std::env::args().collect();assert_eq!(a.len(),3);
        let pin=|p:&str,h:&str|{let b=fs::read(p).unwrap();assert_eq!(format!("{:x}",Sha256::digest(&b)),h);b};
        let raw=pin(&a[1],"330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b");
        let t:Value=serde_json::from_slice(&pin(&a[2],"7bb4bb4a264597999a56524e0bb1ee63e213e92c7bf6c644717b80a4404363b1")).unwrap();
        let gs:[M;11]=std::array::from_fn(|g|std::array::from_fn(|i|std::array::from_fn(|j|{
            let p=72+2*(g*1024+j*32+i);
            i32::from(i16::from_le_bytes(raw[p..p+2].try_into().unwrap()))*if (1..=5).contains(&g){2}else{1}
        })));
        type F=Gm<(usize,usize)>;
        let vecs=[Gm::from([(0,1)]), Gm::from([(2,mi(2)),(7,1)]),Gm::from([(2,mi(2)),(7,-1)]),Gm::from([(3,mi(2)),(8,1)]),Gm::from([(3,mi(2)),(8,-1)]),Gm::from([(4,mi(2)),(9,1)]),Gm::from([(4,mi(2)),(9,-1)]),Gm::from([(5,mi(2)),(10,1)]),Gm::from([(5,mi(2)),(10,-1)])];
        let to_orth=|v:&Gm<usize>| {
            let mut w=Gm::new();
            for (&i,&x) in v{match i{
                0=>ma(&mut w,&unit(0,x),1),
                2..=5=>{ma(&mut w,&unit(2*i-3,x),1);ma(&mut w,&unit(2*i-2,x),1);}
                7..=10=>{ma(&mut w,&unit(2*i-13,x),mi(2));ma(&mut w,&unit(2*i-12,x),-mi(2));}
                _=>panic!("compact action has a noncompact vector slot")
            }}w
        };
        let pairs=(0..9).flat_map(|i|(i+1..9).map(move|j|(E[i],E[j]))).collect::<Vec<_>>();
        let mut echelon=BTreeMap::<(usize,usize),(F,Gm<usize>)>::new();let mut flat=vec![];
        for (k,&(i,j)) in pairs.iter().enumerate(){
            let mut x=F::new();for (u,r) in lift_compact(&gs,i,j).iter().enumerate(){for (&w,&z) in r{x.insert((u,w),z);}}
            flat.push(x.clone());
            let mut y=unit(k,1);
            loop{
                let (&k,&c)=x.first_key_value().expect("compact generator basis full");
                if let Some((d,v))=echelon.get(&k){ma(&mut x,d,-c);ma(&mut y,v,-c);}else{
                    let q=mi(c);for x in x.values_mut(){*x=mm(*x,q);}for y in y.values_mut(){*y=mm(*y,q);} echelon.insert(k,(x,y));break;
                }
            }
        }
        let sw=|i:usize|std::array::from_fn::<_,4,_>(|r|1-2*((i>>(3-r))&1)as i32);
        let mut roots=vec![];
        for r in 0..4{
            let mut moves=vec![Vec::<(usize,i32)>::new();16];
            for i in 0..16 {let mut x=sw(i);x[r]+=2;if r<3{x[r+1]-=2;}if let Some(j)=(0..16).find(|&j|sw(j)==x){moves[j].push((i,4));}}
            let tj:Vec<Vec<(usize,i32)>>=serde_json::from_value(t["actions"][13+r]["j"].clone()).unwrap();
            let mut tjt=vec![vec![];16];for (i,row) in tj.iter().enumerate(){for &(j,c) in row{tjt[j].push((i,mr(4*i64::from(c))));}} assert_eq!(moves,tjt,"creator labels are stored as pullbacks");
            let mut w=vec![Gm::<usize>::new();256];
            for (u,a) in w.iter_mut().enumerate(){
                for (i,m) in moves.iter().enumerate(){for &(j,c) in m{
                    assert_eq!(c,4);
                    let h=if (i&5).count_ones()%2==0{1}else{-1};
                    if let Some((v,x))=spin_left(15-i,u){if let Some((v,y))=spin_left(j,v){ma(a,&unit(v,h*x*y),1);}}
                }}
            }
            let tw:Vec<Vec<(usize,i32)>>=serde_json::from_value(t["actions"][13+r]["w"].clone()).unwrap();
            let match_scale=(1..=16).flat_map(|x|[x,-x]).find(|&s|tw.iter().zip(&w).all(|(u,v)|u.iter().map(|&(k,x)|(k,mr(i64::from(s*x)))).collect::<Gm<_>>()==*v)).unwrap();
            eprintln!("root {r} action_scale {match_scale}");
            let mut target=F::new();for (u,v) in w.iter().enumerate(){for (&i,&c) in v{target.insert((u,i),c);}}
            let mut x=target.clone();let mut y=Gm::new();
            while let Some((&j,&c))=x.first_key_value(){let (k,l)=&echelon[&j];ma(&mut x,k,-c);ma(&mut y,l,c);}
            let mut check=F::new();for (&i,&c) in &y{ma(&mut check,&flat[i],c);}assert_eq!(check,target);
            let rv=vecs.iter().map(|v|{
                let mut a=Gm::new();
                for (&i,&c) in &y {let (b,e)=pairs[i];for (&v,&q) in v{for (u,k) in rot(b,e,v){ma(&mut a,&unit(u,mm(c,q)),2*k);}}}
                to_orth(&a).into_iter().collect::<Vec<_>>()
            }).collect::<Vec<_>>();
            roots.push(json!({"root":r,"creator":moves,"active":w.iter().map(|u|u.iter().map(|(&x,&y)|(x,y)).collect::<Vec<_>>()).collect::<Vec<_>>(),"derivative":rv,"geometric_pairs_2L":y.iter().map(|(&i,&c)|(pairs[i],c)).collect::<Vec<_>>(),"active_256_comparison":"passed","ward_creator_comparison":"passed"}));
        }
        println!("{}",json!({"schema":"p05-compact-formal-transport-root-v1","prime":65521,"root_scale":4,"frame":"epsilon,ordered creator mask,w, derivative -1 or oriented orthogonal e0..e8","roots":roots,"physical_reads":0}));
    }
}
fn main() {
    frame::run()
}
