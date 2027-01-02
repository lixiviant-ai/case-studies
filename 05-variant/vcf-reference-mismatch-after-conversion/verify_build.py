"""Optional compact independent check of the generated SNV projections, using FASTA line arithmetic."""
from pathlib import Path
import sys,csv
from check_compact import require
root=Path(sys.argv[1])
def read_vcf(name):
    with (root/(name+".vcf")).open() as f:
        lines=[line.rstrip("\n").split("\t") for line in f if not line.startswith("#")]
    require(len({x[2] for x in lines})==len(lines),"duplicate key")
    return lines

with (root/"source_ledger.tsv").open() as f:
    ledger={x["key"]:x for x in csv.DictReader(f,delimiter="\t") if x["scope"]=="selected"}
require(len(ledger)==186,"membership")
with (root/"reference.fa").open("rb") as f:
    require(f.readline()==b">20\n","FASTA ID")
    start=f.tell()
    width=len(f.readline())
    require(width==61,"wrapped FASTA")
    def base(pos):
        row,col=divmod(pos-1,width-1)
        f.seek(start+row*width+col)
        b=f.read(1).decode()
        require(b in {"A","C","G","T"},"unknown base")
        return b
    def compatible(p,a):
        return {j for j in [p-1,p,p+1] if base(j)==a}
    arms=["original","restored","alias_mapped","left","right","mixed_selected","left_retained","right_retained"]
    for arm in arms:
        rows=read_vcf(arm)
        expected=[]
        for key,s in ledger.items():
            p=int(s["pos1"]); a=s["ref"]
            q=p+int(arm.startswith("right"))-int(arm.startswith("left"))
            if arm=="mixed_selected":
                q=min(compatible(p,a)-{p} or {p})
            if arm.endswith("_retained") and base(q)!=a:
                continue
            expected.append(["20",str(q),key,a,s["alt"],".",".","."])
        require(rows==expected,"unexplained output in "+arm)
        print(f"{arm}  {sum(base(int(x[1]))==x[3] for x in rows)}/{len(rows)}")
    # The single prescribed transformation applies to every retained row.
    for arm,target in (("original",{0}),("left",{1}),("right",{-1}),("left_retained",{0,1}),("right_retained",{-1,0}),("mixed_selected",{0})):
        rows=read_vcf(arm)
        offsets={d for d in (-1,0,1) if all(base(int(r[1])+d)==r[3] for r in rows)}
        require(offsets==target,"unexpected common offset "+arm)
        print(arm,"shared offsets that match every submitted REF",sorted(offsets))
