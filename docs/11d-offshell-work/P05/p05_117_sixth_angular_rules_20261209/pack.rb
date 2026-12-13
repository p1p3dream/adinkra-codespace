read=lambda{|f|File.readlines(f).map{|l|l.split.map(&:to_i)}}
old=read.call('n0.tsv').select{|r|[0,1,124].include?(r[11])}.to_h{|r|[r[0,9],r[11]]}
k={}; [10,8,6,4].each_with_index{|d,n|read.call("out#{d}.tsv").each{|r|h=k[r[0,9]]||={};raise if h[n];h[n]=r[9,2]}}
cost=->(v){[v.count{|x|x!=0},v.map(&:abs).max,v.map(&:abs).sum,v]}
ids=old.dup;k.keys.sort_by(&cost).each{|v|ids[v]||=216+ids.length-old.length}
File.open('K-roster.tsv','w'){|f|k.keys.sort_by{|v|ids[v]}.each{|v|q=v.zip([1,-2,2,-2,2,-2,2,-2,2]).sum{|x,y|x*x*y};f.puts([ids[v],*v,q,k[v].keys.sum{|n|1<<n}].join("\t"))}}
File.open('K-weights.tsv','w'){|f|k.keys.sort_by{|v|ids[v]}.each{|v|k[v].each{|n,(a,b)|f.puts [ids[v],n,a,b].join("\t")}}}
s=read.call("out12.tsv").sort_by{|r| [r[0,9]==[1,0,0,0,0,0,0,0,0] ? 0 : 1,cost.call(r[0,9])]}
File.write("S-grid.tsv",s.map{|r|r[0,9].join("\t")+"\n"}.join)
File.write("S-weights.tsv",s.each_with_index.map{|r,i|[i,r[9],r[10]].join("\t")+"\n"}.join)
puts "K total #{k.length}, normal slices #{k.values.map(&:length).sum}; S total #{s.length}"
