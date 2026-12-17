"""Independent integer/Boolean checks for the manuscript's finite cases.
No manuscript content is sent to any external service.
"""
from __future__ import annotations
import itertools, json, math, time
from pathlib import Path
import numpy as np

def prime(n: int) -> bool:
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n)+1))

def fields(lo: int=19, hi: int=178):
    out=[]
    for p in range(5,hi+1):
        if not prime(p): continue
        q=p;s=1
        while q<=hi:
            if q>=lo:out.append((q,p,s))
            q*=p;s+=1
    return sorted(out)

def field_digits(q: int, p: int, s: int):
    if q != p**s or not prime(p): raise ValueError('Invalid field')
    if s>3: raise ValueError('This independent checker only supports degrees 1,2,3')
    digits=[tuple((x//p**i)%p for i in range(s)) for x in range(q)]
    modulus=None
    if s>1:
        # For degree 2 or 3, no root is equivalent to irreducibility.
        for cs in itertools.product(range(p),repeat=s):
            if cs[0] and all((sum(cs[j]*pow(a,j,p) for j in range(s))+pow(a,s,p))%p for a in range(p)):
                modulus=cs+(1,);break
        assert modulus is not None
    def mul(a,b):
        if s==1:return a*b%p
        c=[0]*(2*s-1)
        for i in range(s):
            for j in range(s):c[i+j]=(c[i+j]+digits[a][i]*digits[b][j])%p
        for i in range(2*s-2,s-1,-1):
            for j in range(s):c[i-s+j]=(c[i-s+j]-c[i]*modulus[j])%p
        return sum(c[i]*p**i for i in range(s))
    sq=[mul(x,x) for x in range(q)]
    cube=[mul(sq[x],x) for x in range(q)]
    # Check the field property for the explicit multiplication implementation.
    for x in range(1,q):
        z=1
        for _ in range(q-1):z=mul(z,x)
        assert z==1, (q,x,'Fermat check')
    return digits,sq,cube,modulus

def dp(q: int,p: int,s: int,kmax: int,kmin: int=6):
    start=time.monotonic()
    ds,sq,cu,modulus=field_digits(q,p,s)
    shape=(p,)*(3*s);axes=tuple(range(3*s))
    states=[None]*(kmax+1)
    full=[False]*(kmax+1)
    states[0]=np.zeros(shape,dtype=np.bool_);states[0][(0,)*(3*s)]=True
    for seen,x in enumerate(range(q),1):
        shift=ds[x]+ds[sq[x]]+ds[cu[x]]
        for k in range(min(seen,kmax),0,-1):
            if full[k]:continue
            if full[k-1]:
                full[k]=True;states[k]=None;continue
            src=states[k-1]
            if src is None:continue
            rotated=np.roll(src,shift,axis=axes)
            if states[k] is None:states[k]=rotated
            else:states[k]|=rotated
            if k>=kmin and np.all(states[k]):
                full[k]=True;states[k]=None
        if all(full[kmin:]):break
    counts=[q**3 if full[k] else int(np.count_nonzero(states[k])) if states[k] is not None else 0 for k in range(kmax+1)]
    out={'q':q,'p':p,'degree':s,'modulus_low_to_high':modulus,'kmin':kmin,'kmax':kmax,'processed_elements':seen,'counts':counts,'target':q**3,'seconds':round(time.monotonic()-start,3)}
    return out

def small_enumerations():
    out=[]
    for q,k,m in [(13,4,2),(13,5,2),(13,6,2),(11,4,2),(17,3,2),(17,6,3),(19,5,3)]:
        counts={}
        for I in itertools.combinations(range(q),k):
            b=tuple(sum(pow(x,j,q) for x in I)%q for j in range(1,m+1))
            counts[b]=counts.get(b,0)+1
        out.append({'q':q,'k':k,'m':m,'covered_targets':len(counts),'target_count':q**m,'zero_target_count':counts.get((0,)*m,0),'min_count_including_missing':min(counts.values()) if len(counts)==q**m else 0})
    return out

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='Independent exact finite-field moment coverage checker.')
    parser.add_argument('--output', type=Path, default=Path('audit_results'))
    parser.add_argument('--q', type=int, nargs='+', help='Optional subset of field orders; default: all 38 fields.')
    args = parser.parse_args()
    fs = fields()
    if args.q:
        invalid = set(args.q) - {x[0] for x in fs}
        if invalid:
            parser.error('Field orders outside the required range: ' + str(sorted(invalid)))
        fs = [x for x in fs if x[0] in args.q]
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output/'small_enumerations.json').write_text(json.dumps(small_enumerations(), indent=2))
    pair_count = sum(q//2-5 for q,p,s in fs)
    print('Fields:', len(fs), 'Required (q,k) pairs:', pair_count, flush=True)
    failed = []
    with (args.output/'all_fields.jsonl').open('w') as out:
        for q,p,s in fs:
            result = dp(q,p,s,q//2)
            out.write(json.dumps(result)+'\n'); out.flush()
            missing = [k for k in range(6,q//2+1) if result['counts'][k] != q**3]
            failed.extend((q,k) for k in missing)
            print('q=', q, 'k=6..', q//2, 'failed k=', missing, flush=True)
    if failed:
        raise SystemExit('FAILED: '+str(failed))
    print('PASS:', len(fs), 'fields;', pair_count, 'pairs', flush=True)
