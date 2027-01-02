"""Run offline on a clean extraction. Optional --work and --baseline verify the full rerun."""
import argparse,hashlib,json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
from check_compact import compact,require

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--work",type=Path)
p.add_argument("--baseline",type=Path)
args=p.parse_args()

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def run_test():
    path=here/"SHA256SUMS.txt"
    count=0
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        h,name=line.split("  ",1)
        require(digest(here/name)==h,"kit changed: "+name)
        count+=1
    print("Kit checksums:",count)
    compact()
    with TemporaryDirectory() as tmp:
        d=Path(tmp)
        h="key\tcontig\tpos1\tref\talt\n"
        v="S1\t20\t21\tA\tC\n"
        w="S2\t20\t22\tA\tT\n"
        u="S3\t20\t22\tA\tC\n"
        def case(name,before,after,code,out="",overwrite=False):
            a=d/"a.tsv";b=d/"b.tsv";c=d/(name+".tsv")
            a.write_bytes(before.encode());b.write_bytes(after.encode())
            if overwrite:
                c.write_text("protect")
            cp=subprocess.run([sys.executable,"-B",str(here/"trace_snvs.py"),str(a),str(b),str(c)],capture_output=True,text=True)
            require(cp.returncode==code and cp.stdout.strip()==out,name+" "+cp.stdout+" "+cp.stderr)
            require(a.read_bytes()==before.encode() and b.read_bytes()==after.encode(),"modified inputs")
            if overwrite:
                require(c.read_text()=="protect","overwritten report")
            elif code==2:
                require(not c.exists(),"unexpected report")
            else:
                require(c.exists(),"missing report")
        case("demo",(here/"demo/before.tsv").read_text(),(here/"demo/after.tsv").read_text(),1,"missing=1  pos1=1")
        case("reorder",h+v+w,h+w+v,0,"unchanged=2")
        case("same_position",h+w+u,h+u+w,0,"unchanged=2")
        case("substitution",h+v+w,h+v+u,1,"missing=1  unchanged=1  unexpected=1")
        case("all_missing",h+v,h,1,"missing=1")
        case("unchanged_count",h+v,h+v.replace("21","20"),1,"pos1=1")
        case("renamed",h+v,h+v.replace("20","chr20"),1,"contig=1")
        case("alleles",h+v,h+v.replace("A\tC","T\tG"),1,"ref+alt=1")
        case("empty",h,h+v,2)
        case("duplicate",h+v,h+v+v,2)
        case("missing_key",h+v,h+v.replace("S1","."),2)
        case("bad_pos",h+v,h+v.replace("21","0"),2)
        case("bad_header",h+v,"",2)
        case("not_snv",h+v,h+v.replace("C","CA"),2)
        case("masked",h+v,h+v.replace("C","N"),2)
        case("multi",h+v,h+v.replace("C","C,T"),2)
        case("overwrite",h+v,h+v,2,overwrite=True)
        print("17 local source comparison cases passed")
    hashes=json.loads((here/"expected/file_hashes.json").read_text(encoding="utf-8"))
    if args.work:
        for k,h in hashes.items():
            require(digest(args.work/k)==h,"derived bytes differ: "+k)
        require(json.loads((args.work/"file_hashes.json").read_text(encoding="utf-8"))==hashes,"input hash table")
        print("Rebuilt hashes:",len(hashes))
    if args.baseline:
        for file in ("comparison.tsv","versions.tsv"):
            require((args.baseline/file).read_bytes()==(here/"expected"/file).read_bytes(),"comparison or version drift: "+file)
        print("Matched reference tool versions and nine comparisons including EBI")
if __name__=="__main__":
    run_test()
