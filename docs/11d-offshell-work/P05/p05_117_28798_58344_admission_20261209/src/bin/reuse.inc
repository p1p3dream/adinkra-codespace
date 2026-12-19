{
let compatible=[54,320,770,210,1386,4410].contains(&kind);
if compatible{
 let dataset="p05_117_7150_15400_hom_frame_20261209/7150";
 let root=std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).parent().unwrap().join(dataset);
 let parent=fs::read_to_string(root.join(format!("j{degree}-index.jsonl"))).unwrap();
 let leaf=format!("j{degree}-g{gp}-s{kind}.json");
 let pin=parent.lines().map(|l|serde_json::from_str::<Value>(l).unwrap()).find(|v|v["file"]==leaf).unwrap();
 let prior=std::env::var("P05_PRIOR7150").unwrap();
 let bytes=fs::read(std::path::Path::new(&prior).join(&leaf)).unwrap();assert_eq!(pin["sha"],h(&bytes));
 let mut old:Value=serde_json::from_slice(&bytes).unwrap();assert_eq!(old["highest_weight"],json!(w));assert_eq!(old["literal_creator_slots"],json!(ids));assert_eq!(old["expected_nullity"],expected);assert_eq!(old["geometry"],gp);assert_eq!(old["degree"],degree);assert_eq!(old["prime"],PP);
 assert_eq!(old["maps"].as_array().unwrap().len(),expected);for(i,map) in old["maps"].as_array().unwrap().iter().enumerate(){assert_eq!(map["map_id"],format!("j{degree}-g{gp}-s{kind}-k{i}"));}
 if !dry{old["reuse_parent_sha"]=pin["sha"].clone();old["reuse_parent_character_sha"]=old["character_sha"].clone();old["character_sha"]=json!(ch);old["schema"]=json!("p05-new-tower-highest-v1");
 let b=serde_json::to_vec(&old).unwrap();let outfile=out.join(&leaf);assert!(!outfile.exists());fs::write(outfile,&b).unwrap();let mut record=pin;record["reused_sha"]=record["sha"].clone();record["sha"]=json!(h(&b));println!("{record}");records.push(record);}continue;
}
}
