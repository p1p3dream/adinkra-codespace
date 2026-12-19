import ast,sys
for f in sys.argv[1:]:
    s=open(f).read().splitlines()
    p=int(s[0].split()[0].split('=')[-1])
    a=[ast.literal_eval(line[line.index('['):]) for line in s[1:]]
    assert len(a)==22 and all(len(r)==22 for r in a)
    d=1
    for j in range(len(a)):
        k=next(k for k in range(j,len(a)) if a[k][j])
        if k!=j: a[k],a[j]=a[j],a[k];d=-d
        v=a[j][j];d=d*v%p
        for k in range(j+1,len(a)):
            e=a[k][j]*pow(v,-1,p)%p
            a[k]=[(x-e*y)%p for x,y in zip(a[k],a[j])]
    assert d
    print(f,p,d)
