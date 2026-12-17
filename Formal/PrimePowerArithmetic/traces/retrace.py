"""Find explicit chains in declared Lean values. Filters only remove paths. No claim of necessity."""
import csv, collections, sys, re, json, pathlib
roots={'AbcInequalityRationalsProved':'w072955','ExtendedRiemannHypothesisProvedB':'w493061','SkolemProblemProved':'w106464','ZilberPinkConjectureProvedC':'w078528'}
goals={
"modular":"w451035","signed":"w186463","unrestricted":"w724855.v233276","respects":"v412880.v974137","plane":"w873584","application":"w303269.w549186","liouville":"w039973.liouville","object":"v174784.v452872","gaussian":"v827334.normal","local_family":"v827334.Δ","prime":"w988133.prime","budget":"w988133.star","binary_eq":"v359527.w845403","pair_formula":"w083745.w773961","valuation":"v359527.v349236.w391798","places":"v746865.pl","reduction":"v746865.red","integer_action":"v746865.w282760","all_primes":"v746865.w626813"}
def analyze(name):
    pat=re.compile(rb'(?:^|\.)(?:w|v)[0-9]{6}(?:$|\.)')
    graph={}
    for line in open(name+'.edges','rb'):
        decl,_,rest=line.rstrip(b'\n').partition(b'\t')
        if not pat.search(decl): continue
        key=decl.decode()
        assert key not in graph
        graph[key]=[el.decode() for el in rest.split(b'\t') if pat.search(el)]
    root=roots[name]+'.w765667'
    assert root in graph
    q=collections.deque([root])
    parents={root:None}
    while q:
        u=q.popleft()
        for v in graph.get(u,[]):
            if v not in parents: parents[v]=u;q.append(v)
    results={}
    for desc,ident in goals.items():
        v='w357961.'+ident
        path=[]
        if v in parents:
            while v:
                path.append(v)
                v=parents[v]
            path=path[::-1]
            for a,b in zip(path,path[1:]): assert b in graph[a]
        results[desc]=path
    print(name,','.join(str(len(v)-1) for v in results.values()),flush=True)
    pathlib.Path(name+'.witnesses.json').write_text(json.dumps(results,indent=1,ensure_ascii=False)+'\n')
    return results
if __name__=="__main__":
    with open('paths.csv','w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['proof',*goals])
        for name in roots:
            res=analyze(name)
            w.writerow([name]+[len(p)-1 for p in res.values()])
