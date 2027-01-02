"""Pinned public fixture -> study tables and matched sites-only inputs. Does not submit jobs."""
import argparse,csv,gzip,hashlib,json
from pathlib import Path
from collections import Counter
import urllib.request
from check_compact import compact, require
from trace_snvs import HEADER,compare,read_table

HERE=Path(__file__).resolve().parent
def sha(data):
    return hashlib.sha256(data).hexdigest()
def write_table(path,header,rows):
    with path.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
def json_file(path,obj):
    path.write_bytes((json.dumps(obj,indent=2,sort_keys=True)+"\n").encode())

def acquire(folder,fetch):
    if fetch:
        folder.mkdir(exist_ok=True,parents=True)
    result={}
    for item in csv.DictReader((HERE/"SOURCES.csv").read_text().splitlines()):
        name=item["local_name"]
        require(name in ("ref.fa.gz","ref.vcf.gz") and item["pinned_url"].startswith("https://raw.githubusercontent.com/google/deepvariant/"),"unexpected source")
        path=folder/name
        if not path.exists() and fetch:
            with urllib.request.urlopen(item["pinned_url"],timeout=90) as u:
                data=u.read()
            require(sha(data)==item["sha256"],"unexpected download "+name)
            with path.open("xb") as f:
                f.write(data)
        data=path.read_bytes()
        require(sha(data)==item["sha256"],"unexpected cached bytes "+name)
        result[name]=gzip.decompress(data)
    return result

def build(raw,out):
    windows=compact()
    fasta=raw["ref.fa.gz"]
    require(len(fasta)==64075950 and sha(fasta)=="6abfba8b7d2176a6ea3d7d1a05d3d125a1940d492d7ec4c0eba4c71f1b29dde1","FASTA bytes")
    first,rest=fasta.split(b"\n",1)
    require(first==b">20" and b">" not in rest,"contig")
    seq=rest.replace(b"\n",b"").decode("ascii")
    require(len(seq)==63025520 and seq.count("N")==62925380 and set(seq[9999840:10099980])==set("ACGT"),"mask")
    require(sha(seq.encode())=="c749110f05671dca127923836e26d15cb7041090a1d6554865573b14c1d3b552","contig bytes")
    lines=raw["ref.vcf.gz"].decode("utf-8").splitlines()
    require(lines[0]=="##fileformat=VCFv4.1" and "##contig=<ID=chr20,length=63025520,assembly=b37>" in lines and "##reference=human_g1k_v37.fasta" in lines,"VCF header")
    source=[]; keep=[]; rebuilt=[]
    for i,line in enumerate((x for x in lines if not x.startswith("#")),1):
        chrom,pos,_,a,b,_,flt,*_=line.split("\t")
        p=int(pos)
        require(chrom=="chr20" and flt=="PASS" and seq[p-1:p-1+len(a)]==a and set(a)<=set("ACGT"),f"source span {i}")
        key=f"src{i:03d}"
        if "," in b:
            kind="multi_ALT"
        elif len(a)>1 or len(b)>1:
            kind="biallelic_non_SNV"
        else:
            require(a!=b and b in "ACGT" and len(b)==1,"SNV")
            region=seq[p-3:p+2]
            require(len(region)==5 and set(region)<=set("ACGT"),"neighbourhood")
            kind="selected"
            keep.append((key,p,a,b,region))
            rebuilt.append((i,p,a,*region[1:4]))
        source.append((key,i,chrom,pos,a,b,flt,kind))
    require(len(source)==len({r[3] for r in source})==221 and Counter(r[-1] for r in source)=={"selected":186,"multi_ALT":1,"biallelic_non_SNV":34},"partition")
    require(rebuilt==windows,"three-base windows or row order")
    out.mkdir(parents=True,exist_ok=False)
    (out/"reference.fa").write_bytes(fasta)
    write_table(out/"source_ledger.tsv",["key","row1","chrom","pos1","ref","alt","source_filter","scope"],source)
    profile={"assembly":"b37-chr20-masked-test","profile_id":"s2-deepvariant-masked-20-v1","taxon_id":9606,
        "fasta_sha256":sha(fasta),"contigs":{"20":{"aliases":[],"length":len(seq),"sha256":sha(seq.encode())}}}
    json_file(out/"request.candidate.json",{"schema":"lixiviant.variant.request.v1","operation":"validate","mode":"fail_closed","reference_profile":profile})
    # Coordinates remain global, the fixture-only alias is made explicit in the sidecar.
    bed=[(k,"20",p-1,p,a,b) for k,p,a,b,_ in keep]
    write_table(out/"bed_intervals.tsv",["key","contig","start0","end0","ref","alt"],bed)
    readback=list(csv.DictReader((out/"bed_intervals.tsv").read_text().splitlines(),delimiter="\t"))
    require([(r["key"],int(r["start0"])+1,int(r["end0"]),r["ref"],r["alt"]) for r in readback]==[(k,p,p,a,b) for k,p,a,b,_ in keep],"bed round-trip")
    header="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    cases={}
    def emit(label,rows):
        require(len(rows)==len({r[0] for r in rows}) and all(x[2]<y[2] for x,y in zip(rows,rows[1:])),"key/order "+label)
        contig=rows[0][1]
        h=["##fileformat=VCFv4.2","##reference=reference.fa",f"##contig=<ID={contig},length={len(seq)}>",header]
        body=[f"{c}\t{p}\t{k}\t{a}\t{b}\t.\t.\t." for k,c,p,a,b in rows]
        vcf=out/(label+".vcf")
        vcf.write_bytes(("\n".join(h+body)+"\n").encode())
        write_table(out/(label+".tsv"),HEADER,rows)
        back=[l.split("\t") for l in vcf.read_text().splitlines() if not l.startswith("#")]
        require([(r[2],r[0],int(r[1]),r[3],r[4]) for r in back]==rows and all(r[5:]==["."]*3 for r in back),"projection "+label)
        cases[label]=rows
    orig=[(k,"20",p,a,b) for k,p,a,b,_ in keep]
    emit("original",orig)
    emit("left",[(r["key"],"20",int(r["start0"]),r["ref"],r["alt"]) for r in readback])
    emit("right",[(k,c,p+1,a,b) for k,c,p,a,b in orig])
    emit("alias_unmapped",[(k,"chr20",p,a,b) for k,c,p,a,b in orig])
    emit("alias_mapped",[(k,{"chr20":"20"}[c],p,a,b) for k,c,p,a,b in cases["alias_unmapped"]])
    emit("restored",[(r["key"],"20",int(r["start0"])+1,r["ref"],r["alt"]) for r in readback])
    for name in ("alias_mapped","restored"):
        require((out/f"{name}.vcf").read_bytes()==(out/"original.vcf").read_bytes(),"round-trip "+name)
    emit("mixed_selected",[(k,"20",p+(-1 if t[1]==a else 1 if t[3]==a else 0),a,b) for k,p,a,b,t in keep])
    for name in ("left","right"):
        emit(name+"_retained",[r for r in cases[name] if seq[r[2]-1]==r[3]])
    trials=[]; summary=[]
    expected={"original":(186,186,0),"left":(186,41,186),"right":(186,43,186),"mixed_selected":(186,186,77),
              "left_retained":(41,41,41),"right_retained":(43,43,43),"alias_mapped":(186,186,0),"restored":(186,186,0)}
    for case,rs in cases.items():
        if case=="alias_unmapped":
            continue # unknown contig, no per-base lookup
        passes=moved=ties=alt_matches=0
        by_key={r[0]:r for r in rs}
        for key,p,a,b,window in keep:
            if key not in by_key:
                continue
            _,c,q,x,y=by_key[key]
            require((c,x,y)==("20",a,b) and abs(p-q)<=1,"retained allele")
            seen=seq[q-1]
            ok=seen==a
            ties+=int(not ok and seq[q-2]==seq[q]==a)
            alt_matches+=int(seen==b)
            passes+=int(ok); moved+=int(p!=q)
            trials.append((case,key,p,q,q-p,a,b,window,seen,int(ok),int(seen==b),int(seq[q-2]==a),int(seq[q]==a)))
        require((len(rs),passes,moved)==expected[case],"trial "+case)
        if case in ("left","right"):
            require((ties,alt_matches)=={"left":(27,35),"right":(28,52)}[case],"ambiguity")
        trace=Counter(r[1] for r in compare(read_table(out/"original.tsv"),read_table(out/f"{case}.tsv")))
        require(trace["pos1"]==moved and trace["missing"]==186-len(rs),"source reconciliation")
        summary.append((case,len(rs),passes,len(rs)-passes,moved,186-len(rs),ties,alt_matches))
    write_table(out/"decisions.tsv",["case","key","original_pos1","trial_pos1","delta","ref","alt","original_5mer","trial_base","ref_equal","alt_equal","prev_ref_equal","next_ref_equal"],trials)
    write_table(out/"summary.tsv",["case","submitted","ref_matches","mismatches","moved","missing","mismatches_tied","mismatches_equal_alt"],summary)
    json_file(out/"file_hashes.json",{f.name:sha(f.read_bytes()) for f in sorted(out.iterdir()) if f.is_file()})
    print((out/"summary.tsv").read_text(),end="")
    print("Built local inputs. Custom request is a candidate only. No API job was run.")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache",type=Path,default=Path("cache"))
    ap.add_argument("--fetch",action="store_true",help="download only missing source pins to cache")
    ap.add_argument("--out",type=Path,default=Path("work"))
    args=ap.parse_args()
    build(acquire(args.cache,args.fetch),args.out)
