// The normalized outer 120-Hodge coefficient is the wedge and Hodge signs times metric(t).
fn outer(tab:&Value, u:&[u16])->Value {
 let sign=|a:u16,b:u16| -> i64 {let p:u32=(0..10).filter(|j|b&(1<<j)!=0).map(|j|(a>>(j+1)).count_ones()).sum();if p%2==0{1}else{-1}};
 let mut map=BTreeMap::new();for a in 0u16..1024 {if a.count_ones()!=3{continue;}for &t in u{if a&t==0 {let w=a|t;let c=1023^w;let metric:i64=(0..10).filter(|i|t&(1<<i)!=0).map(|i|MET[i]).product();let v=sign(a,t)*sign(w,c)*metric;assert!(map.insert((a,c),v.rem_euclid(P)).is_none());}}}
 let arch:Vec<(u16,u16,i64)>=serde_json::from_value(tab["outer"].clone()).unwrap();assert_eq!(map.len(),arch.len());for &(a,b,v) in &arch{assert_eq!(map.remove(&(a,b)),Some(v));}
 let (mut con,mut vecrows)=(0,0);
 for i in 0..9 {assert_eq!((tab["eta"][i].as_i64().unwrap()*16*MET[i]).rem_euclid(P),1); for(k,s)in tab["contr"][i.to_string()].as_object().unwrap(){let b:u16=k.parse().unwrap();let a=if b&(1<<i)!=0{vec![(b^(1<<i),MET[i]*if (b&((1<<i)-1)).count_ones()%2==0{1}else{-1})]}else{vec![]};let z:Vec<(u16,i64)>=serde_json::from_value(s.clone()).unwrap();assert_eq!(a,z);con+=1;}for(k,s)in tab["vec"][i.to_string()].as_object().unwrap(){let b:u16=k.parse().unwrap();let a:Vec<_>=act(b,i,9).into_iter().map(|(y,v)|(y,v.rem_euclid(P))).collect();let z:Vec<(u16,i64)>=serde_json::from_value(s.clone()).unwrap();assert_eq!(z,a);vecrows+=1;}}
 json!({"hodge_coefficients":arch.len(),"signed_contraction_columns":con,"noncompact_vector_action_columns":vecrows,"inverse_metric_weights":9})
}
