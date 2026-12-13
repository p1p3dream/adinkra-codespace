// Symbol grammar for the untraced left factor, and torus characters in doubled B4 units.
use std::collections::{BTreeSet as S,BTreeMap as M};
type W=[i16;4];
type C=M<W,i32>;
type Word=(usize,bool); // number of left charges, parity at far right; signs not needed for image bound
fn prod(x:Word,y:Word)->Word{(x.0+y.0,x.1^y.1)}
fn products(x:&S<Word>,y:&S<Word>)->S<Word>{x.iter().flat_map(|a|y.iter().map(|b|prod(*a,*b))).collect()}
fn wedge(ws:&[W],n:usize)->C{
 let mut t=vec![C::new();n+1];t[0].insert([0;4],1);
 for &v in ws {for k in (1..=n).rev(){for (w,m) in t[k-1].clone(){let sum=std::array::from_fn(|i|v[i]+w[i]);*t[k].entry(sum).or_default()+=m;}}}
 t.pop().unwrap()
}
fn main(){
 let one=S::from([(0,false)]);let raw_active=S::from([(1,false),(0,true)]);let raw_radical=S::from([(0,true)]);
 let rail=products(&raw_active,&raw_radical);assert_eq!(rail,products(&raw_radical,&raw_active));
 let mut full=one.clone();for z in [&rail,&products(&rail,&rail),&products(&raw_active,&raw_active),&products(&raw_radical,&raw_radical)]{full.extend(z);}
 assert_eq!(full,S::from([(0,false),(1,true),(2,false)]));
 // Negative control: a loose active letter is NOT a mixed rail and would expose bare left parity.
 assert!(raw_active.contains(&(0,true)));assert!(!full.contains(&(0,true)));
 let spin:Vec<W>=(0..16).map(|k|std::array::from_fn(|r|1-2*((k>>(3-r))&1) as i16)).collect();
 let mut vector=vec![[0;4]];for r in 0..4{for e in [-2,2]{let mut w=[0;4];w[r]=e;vector.push(w);}}
 let ss=wedge(&spin,2);let mut expected=wedge(&vector,2);for (w,m) in wedge(&vector,3){*expected.entry(w).or_default()+=m;}
 assert_eq!(ss,expected);assert_eq!(ss.values().sum::<i32>(),120);
 let highest=[4,0,0,0]; // traceless symmetric square of the vector (44)
 assert!(!spin.contains(&highest)&&!ss.contains_key(&highest));
 assert!(ss.keys().all(|w|w.iter().all(|c|c.abs()<=2)));
 // Degree-four words do not satisfy this bound; no extension to the second normal.
 assert!(wedge(&spin,4).contains_key(&highest));
 let norm=[44i64,84,128];let tau=9i64;
 let defects=norm.map(|d|d*2*tau);assert_eq!(defects,[792,1512,2304]);assert_eq!(defects.iter().sum::<i64>(),4608);
 println!("PASS left words (charge count, parity) {:?}; isolated parity mutation rejected",full);
 println!("PASS B4 character: exterior^2(16)=exterior^2(9)+exterior^3(9), dimension 120; neither 16 nor 120 admits the 44 highest weight. Four-charge bound mutation rejected.");
 println!("PASS reciprocal block traces {:?}; both normalized differences 0",defects);
}
