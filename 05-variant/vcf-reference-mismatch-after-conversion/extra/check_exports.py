"""Study-specific supplement. Requires only a fresh work/ from build_study.py and Python 3.10+.
Read-only on work/. Writes new fixtures only into a fresh output directory. No service calls.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import csv

def require(test, message):
    if not test:
        raise ValueError(message)

def save(path, rows):
    with path.open("x", newline="", encoding="utf-8") as file:
        writer=csv.writer(file,delimiter="\t",lineterminator="\n")
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    out=args.output
    raw=(args.work/"original.vcf").read_bytes()
    require(sha256(raw).hexdigest()=="703032debd6b5ab52ffef46f71a14d13badb93aff7aa2e79d6b7158af6bb0ca9","expected original projection")
    fasta=(args.work/"reference.fa").read_bytes()
    require(sha256(fasta).hexdigest()=="6abfba8b7d2176a6ea3d7d1a05d3d125a1940d492d7ec4c0eba4c71f1b29dde1","expected original masked FASTA")
    seq=fasta.split(b"\n",1)[1].replace(b"\n",b"").decode("ascii")
    lines=raw.decode("ascii").splitlines()
    header=[x for x in lines if x.startswith("#")]
    rows=[x.split("\t") for x in lines if not x.startswith("#")]
    n=len(rows)
    keys=[x[2] for x in rows]
    positions=[int(x[1]) for x in rows]
    def compatible(i,move):
        p=positions[i]+move
        require(1<p<len(seq) and set(seq[p-2:p+1])<=set("ACGT"),"unresolved context")
        return tuple(d for d in (-1,0,1) if seq[p-1+d]==rows[i][3])
    def global_offsets(pairs):
        good={-1,0,1}
        for i,d in pairs:
            good.intersection_update(compatible(i,d))
        return tuple(sorted(good))
    def fmt(values):
        return "{" + ",".join("0" if v==0 else f"{v:+d}" for v in values)+"}"
    require(n==len(set(keys))==186 and all(0 in compatible(i,0) for i in range(n)),"original")
    require(keys[0]=="src001" and compatible(0,0)==(0,) and keys[-1]=="src221" and 0 in compatible(n-1,-1),"endpoint argument")
    require(min(y-x for x,y in zip(positions,positions[1:]))>=2,"order could change at a join")
    out.mkdir(exist_ok=False,parents=True)
    results=[["file","submitted","matched","moved_submitted","missing","matched_moved","compatible_global_offsets","bytes","vcf_sha256"]]
    def emit(label,pairs):
        require(len(set(i for i,d in pairs))==len(pairs),"duplicate ID")
        vcf=[];tsv=[["key","contig","pos1","ref","alt"]]
        for i,d in pairs:
            c,_,k,a,b,*rest=rows[i]
            p=str(positions[i]+d)
            vcf.append("\t".join([c,p,k,a,b,*rest]));tsv.append([k,c,p,a,b])
        require(all(int(l[2])<int(r[2]) for l,r in zip(tsv[1:],tsv[2:])),"order")
        blob=("\n".join(header+vcf)+"\n").encode("ascii")
        (out/(label+".vcf")).write_bytes(blob)
        save(out/(label+".tsv"),tsv)
        keep=[(i,d) for i,d in pairs if 0 in compatible(i,d)]
        record=[label,len(pairs),len(keep),sum(d!=0 for i,d in pairs),n-len(pairs),sum(d!=0 for i,d in keep),fmt(global_offsets(pairs)),len(blob),sha256(blob).hexdigest()]
        results.append(record)
        return keep,blob
    # A simple coordinate boundary in original one-based space, unrelated to REF sequence.
    # The lower block is correct. Only the second block imports BED start as VCF POS.
    boundary=10050000
    joined=[(i,0 if p<=boundary else -1) for i,p in enumerate(positions)]
    prefix=[z for z in joined if z[1]==0]
    suffix=[z for z in joined if z[1]!=0]
    kept,_=emit("joined",joined)
    emit("joined_retained",kept)
    require([len(prefix),len(suffix),len(kept),sum(d!=0 for i,d in kept)]==[106,80,125,19],"split")
    require([global_offsets(t) for t in (prefix,suffix,joined,kept,[x for x in kept if x[1]!=0])]==[(0,),(1,),(),(0,),(0,1)],"shared offset test")
    # What if an analyst has the rows in order but lost the boundary between two imports?
    # Allow a prefix requiring 0 and a suffix requiring +1, including an empty suffix.
    # Consider only reference evidence and that model. The keys here are opaque identifiers.
    boundaries=[["view","observed_rows","last_forced_prefix","first_forced_suffix","min_prefix","max_prefix","prefix_choices","worst_binary_probes","true_prefix"]]
    for view,pairs in [("all",joined),("retained",kept)]:
        opts=[set(compatible(i,d)) & {0,1} for i,d in pairs]
        require(all(opts),"no compatible label for a row")
        lo=max([i for i,s in enumerate(opts,1) if s=={0}] or [0])
        hi=min([i-1 for i,s in enumerate(opts,1) if s=={1}] or [len(pairs)])
        candidates=[k for k in range(len(pairs)+1) if all(int(i>=k) in value for i,value in enumerate(opts))]
        require(candidates==list(range(lo,hi+1)) and lo==106 and hi==(108 if view=="all" else 125),"boundary interval")
        # Each idealized trusted source query distinguishes among candidates using a yes/no answer.
        def depth(a,b,truth):
            if a==b:
                require(a==truth,"wrong answer")
                return 0
            probe=(a+b+1)//2
            if probe<=truth:
                return 1+depth(probe,b,truth)
            return 1+depth(a,probe-1,truth)
        worst=max(depth(lo,hi,k) for k in candidates)
        require(worst==(len(candidates)-1).bit_length(),"binary comparison bound")
        boundaries.append([view,len(pairs),lo,hi+1 if hi<len(pairs) else "none",lo,hi,len(candidates),worst,len(prefix)])
    save(out/"boundaries.tsv",boundaries)
    require([keys[k] for k in [105,106,107,108]]==["src129","src130","src131","src132"],"worked keys")
    require([0 in compatible(i,d) for i,d in joined[105:109]]==[True,True,True,False],"first two affected rows")
    # Change exactly one ASCII byte in the complete sites-only VCF. Preserve every other byte.
    one=[(i,-1 if key=="src002" else 0) for i,key in enumerate(keys)]
    good,blob=emit("one_byte",one)
    require(len(blob)==len(raw) and sum(a!=b for a,b in zip(raw,blob))==1 and len(good)==n and global_offsets(one)==(0,),"one byte")
    # A family of possible split points on this one sorted file, not an independent sample.
    cuts=[["prefix_rows","last_original_pos1","suffix_rows","misplaced_retained","excluded","retained","offsets_pre","offsets_post"]]
    for k in range(1,n):
        before=[(i,0 if i<k else -1) for i in range(n)]
        after=[(i,d) for i,d in before if 0 in compatible(i,d)]
        t=sum(d!=0 for i,d in after)
        require(t>=1 and global_offsets(after)==(0,),"endpoint invariant")
        cuts.append([k,positions[k-1],n-k,t,n-len(after),len(after),fmt(global_offsets(before)),fmt(global_offsets(after))])
    require(sum(x[4]>0 for x in cuts[1:])==184,"split losses")
    save(out/"case_summary.tsv",results)
    save(out/"all_joins.tsv",cuts)
    # Per-row ambiguity, as distinct from a single offset shared by the whole file.
    categories=[["shift","sole_correcting_direction","two_correcting_directions","matches_input_and_correction_only","all_three_match","alt_on_mismatch","tie_and_alt"]]
    for move,target in ((-1,[118,27,28,13,35,7]),(1,[115,28,29,14,52,11])):
        counts=[0]*6
        for i,p in enumerate(positions):
            ok=compatible(i,move)
            require(-move in ok,"source must agree")
            if 0 in ok:
                counts[2+(len(ok)==3)]+=1
            else:
                tie=len(ok)==2
                counts[int(tie)]+=1
                if seq[p+move-1]==rows[i][4]:
                    counts[4]+=1
                    counts[5]+=int(tie)
        require(counts==target,"per-row counts")
        categories.append([move,*counts])
    save(out/"row_offsets.tsv",categories)
    print((out/"case_summary.tsv").read_text(),end="")
    print("185 possible internal splits checked. Of these, 184 excluded at least one row.")
    print("These are designed checks on one file. No Lixiviant execution is implied.")

if __name__=="__main__":
    main()
