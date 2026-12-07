"""SAT and weighted MaxSAT constraints for phase-free stabilizers."""
from itertools import combinations
import re
from .codes import bits, pauli, weight


def formula(n,k,d,errors=None,seed=(),mandatory=(),flagged=None,anchor_identity=True,canonical=True,erasure_events=None):
    r=n-k
    g=[[f'g_{i}_{j}' for j in range(2*n)] for i in range(r)]
    lines=['(set-option :produce-models true)']
    def op(name,items,empty):
        items=list(items)
        if not items: return empty
        if len(items)==1: return items[0]
        return f'({name} {" ".join(items)})'
    def AND(items): return op('and',items,'true')
    def OR(items): return op('or',items,'false')
    def XOR(items): return op('xor',items,'false')
    def neg(x): return f'(not {x})'
    def assert_(x): lines.append(f'(assert {x})')
    for row in g:
        for name in row: lines.append(f'(declare-const {name} Bool)')
    if canonical:
        # Unique row-reduced basis for each phase-free stabilizer group.
        pivots=[[AND([row[j],*(neg(v) for v in row[:j])]) for j in range(2*n)] for row in g]
        for i,row in enumerate(pivots):
            assert_(OR(row))
            for j,pivot in enumerate(row):
                for h in range(r):
                    if h!=i: assert_(f'(=> {pivot} {neg(g[h][j])})')
                if i+1<r: assert_(f'(=> {pivot} {OR(pivots[i+1][j+1:])})')
    spans=[[XOR(g[i][j] for i in range(r) if mask>>i&1) for j in range(2*n)] for mask in range(1<<r)]
    def membership(e):
        return OR(AND(v if e>>j&1 else neg(v) for j,v in enumerate(row)) for row in spans)
    def detectable(e):
        return OR(XOR([row[j+n] for j in range(n) if e>>j&1]+[row[j] for j in range(n) if e>>(j+n)&1]) for row in g)
    defined=set()
    def safe(e):
        name=f'safe_{e}'
        if e not in defined:
            lines.append(f'(define-fun {name} () Bool {OR([membership(e),detectable(e)])})')
            defined.add(e)
        return name
    for a,b in combinations(g,2):
        assert_(neg(XOR([AND([a[j],b[j+n]]) for j in range(n)]+[AND([a[j+n],b[j]]) for j in range(n)])))
    for row in spans[1:]: assert_(OR(row))
    for e in range(1,4**n):
        if weight(e,n)<d: assert_(safe(e))
    for word in seed: assert_(membership(bits(word)))
    mandatory=set(mandatory)|({'I'*n} if anchor_identity else set())
    words=list(dict.fromkeys([*sorted(mandatory),*(errors or {})]))
    for w in words: lines.append(f'(declare-const keep_{w} Bool)')
    for w in mandatory: assert_(f'keep_{w}')
    for a,b in combinations(words,2):
        constraint=safe(bits(a)^bits(b))
        assert_(f'(=> (and keep_{a} keep_{b}) {constraint})')
    if errors is not None:
        for w,p in errors.items():
            if p>0: lines.append(f'(assert-soft keep_{w} :weight {int(p)})')
    if flagged:
        for flag, weights in sorted(flagged.items()):
            names = {w:f'flag_{flag}_{w}' for w in weights}
            for w, name in names.items():
                lines.append(f'(declare-const {name} Bool)')
                if weights[w]>0: lines.append(f'(assert-soft {name} :weight {int(weights[w])})')
            for a,b in combinations(names,2):
                assert_(f'(=> (and {names[a]} {names[b]}) {safe(bits(a)^bits(b))})')
    for mask,w in (erasure_events or {}).items():
        name=f'erasure_{mask}'
        lines.append(f'(declare-const {name} Bool)')
        allowed=mask|(mask<<n)
        assert_(f'(=> {name} {AND(safe(e) for e in range(1,4**n) if not e&~allowed)})')
        if w>0: lines.append(f'(assert-soft {name} :weight {int(w)})')
    return '\n'.join(lines),g,words


def _native_z3(source,timeout_ms):
    # Fallback for environments with the shared library but no Python binding.
    import ctypes as c
    import ctypes.util
    name=ctypes.util.find_library('z3')
    if not name: raise ImportError('Install z3-solver')
    lib=c.CDLL(name); P=c.c_void_p; S=c.c_char_p; U=c.c_uint
    def bind(name,args,ret):
        f=getattr(lib,name); f.argtypes=args; f.restype=ret; return f
    cfg=bind('Z3_mk_config',[],P)(); ctx=bind('Z3_mk_context',[P],P)(cfg)
    bind('Z3_del_config',[P],None)(cfg)
    opt=bind('Z3_mk_optimize',[P],P)(ctx)
    bind('Z3_optimize_inc_ref',[P,P],None)(ctx,opt)
    try:
        bind('Z3_optimize_from_string',[P,P,S],None)(ctx,opt,(f'(set-option :timeout {timeout_ms})\n'+source).encode())
        status=bind('Z3_optimize_check',[P,P,U,P],c.c_int)(ctx,opt,0,None)
        if status!=1: return {-1:'unsat',0:'unknown'}.get(status,'unknown'),{}
        model=bind('Z3_optimize_get_model',[P,P],P)(ctx,opt)
        txt=bind('Z3_model_to_string',[P,P],S)(ctx,model).decode()
        values={k:v=='true' for k,v in re.findall(r'(\w+)\s*->\s*(true|false)',txt)}
        return 'sat',values
    finally:
        bind('Z3_optimize_dec_ref',[P,P],None)(ctx,opt)
        bind('Z3_del_context',[P],None)(ctx)


def solve(n,k,d,errors=None,seed=(),mandatory=(),timeout_ms=30000,flagged=None,anchor_identity=True,canonical=True,erasure_events=None):
    source,g,words=formula(n,k,d,errors,seed,mandatory,flagged,anchor_identity,canonical,erasure_events)
    try:
        import z3
    except ImportError:
        status,values=_native_z3(source,timeout_ms)
    else:
        opt=z3.Optimize(); opt.set(timeout=timeout_ms); opt.from_string(source)
        status=str(opt.check()); values={}
        if status=='sat':
            model=opt.model()
            for name in [x for row in g for x in row]+[f'keep_{w}' for w in words]+[f'flag_{f}_{w}' for f,ws in (flagged or {}).items() for w in ws]+[f'erasure_{m}' for m in (erasure_events or {})]:
                values[name]=z3.is_true(model.eval(z3.Bool(name),model_completion=True))
    if status!='sat': return status,None,None
    if any(name not in values for row in g for name in row): raise RuntimeError('Incomplete solver model')
    basis=[sum(int(values[v])<<j for j,v in enumerate(row)) for row in g]
    chosen=[w for w in words if values.get(f'keep_{w}',False)]
    if flagged is not None or erasure_events is not None:
        chosen={0:chosen, **{f:[w for w in ws if values.get(f'flag_{f}_{w}',False)] for f,ws in (flagged or {}).items()}}
        if erasure_events is not None:
            chosen['erasures']=[m for m in erasure_events if values.get(f'erasure_{m}',False)]
    return status,[pauli(e,n) for e in basis],chosen
