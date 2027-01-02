"""Run after check_exports.py, on Linux with the documented four executables.
python -B extra/verify_extra.py work new-cases review-logs
All output goes into the new log directory. Source bytes stay unchanged.
"""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess

def check(value, message):
    if not value:
        raise ValueError(message)

def body(path):
    return [s for s in path.read_text().splitlines() if s and not s.startswith("#")]

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work",type=Path)
    ap.add_argument("cases",type=Path)
    ap.add_argument("logs",type=Path)
    cfg=ap.parse_args()
    logs=cfg.logs.resolve()
    logs.mkdir(exist_ok=False,parents=True)
    known=Path(__file__).resolve().parent
    for name in ["case_summary.tsv","row_offsets.tsv","all_joins.tsv","boundaries.tsv"]:
        check((known/name).read_bytes()==(cfg.cases/name).read_bytes(),"changed "+name)
    def call(tag,argv,code=0):
        cp=subprocess.run(argv,cwd=logs,capture_output=True)
        (logs/(tag+".out")).write_bytes(cp.stdout)
        (logs/(tag+".err")).write_bytes(cp.stderr)
        check(cp.returncode==code,f"{tag} unexpected exit {cp.returncode}")
        return cp.stdout.decode("utf-8","replace"),cp.stderr.decode("utf-8","replace")
    for exe,label in (("samtools","1.21"),("bcftools","1.24"),("vcf_validator","0.11.0"),("vcf_assembly_checker","0.11.0")):
        text="".join(call(exe,[exe,"--version"]))
        check(text.splitlines()[0].split()[-1]==label,"version "+exe)
    ref=cfg.work/"reference.fa"
    check(sha256(ref.read_bytes()).hexdigest()=="6abfba8b7d2176a6ea3d7d1a05d3d125a1940d492d7ec4c0eba4c71f1b29dde1","reference")
    shutil.copyfile(ref,logs/"reference.fa")
    call("faidx",["samtools","faidx","reference.fa"])
    data=[["case","rows","strict_exit","warning_exit","warning_mismatches","ebi_format_exit","ebi_assembly_exit","matches"]]
    with (known/"case_summary.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            stem=r["file"]
            vcf=stem+".vcf"
            path=cfg.cases/vcf
            check(sha256(path.read_bytes()).hexdigest()==r["vcf_sha256"],"trial bytes")
            shutil.copyfile(path,logs/vcf)
            tested=body(path)
            expected=body(cfg.cases/"joined_retained.vcf") if stem=="joined" else tested
            nbad=len(tested)-len(expected)
            index=[x.split("\t") for x in tested]
            regions=[f"{c}:{p}-{p}" for c,p,*_ in index]
            (logs/(stem+".regions")).write_text("\n".join(regions)+"\n")
            lookup,_=call(stem+".lookup",["samtools","faidx","-r",stem+".regions","reference.fa"])
            lines=lookup.splitlines()
            check(lines[::2]==[">"+x for x in regions] and len(lines)==2*len(tested),"samtools regions")
            predicted=[x for x,b in zip(tested,lines[1::2]) if x.split("\t")[3]==b]
            check(predicted==expected,"samtools membership")
            rejected=[(c,p,a,b) for (c,p,k,a,*rest),b in zip(index,lines[1::2]) if a!=b]
            rc=255 if nbad else 0
            _,err=call(stem+".strict",["bcftools","norm","-c","e","-f","reference.fa","-Ov","-o",stem+".strict.vcf",vcf],rc)
            if nbad:
                check("20:10052687" in err and "mismatch" in err.lower(),"first failure")
            _,warn=call(stem+".warn",["bcftools","norm","-c","w","-f","reference.fa","-Ov","-o",stem+".warn.vcf",vcf])
            check([tuple(x.split("\t")[1:]) for x in warn.splitlines() if x.startswith("REF_MISMATCH\t")]==rejected,"warning identities")
            check(body(logs/(stem+".warn.vcf"))==tested,"warn tuples")
            call(stem+".format",["vcf_validator","-i",vcf,"-r","summary","-o","."])
            ex=int(bool(nbad))
            call(stem+".assembly",["vcf_assembly_checker","-i",vcf,"-f","reference.fa","-r","summary,valid","-o","."],ex)
            report,=logs.glob(vcf+".valid_assembly_report.*.txt")
            check(body(report)==expected,"assembly membership")
            data.append([stem,len(tested),rc,0,nbad,0,ex,len(expected)])
    with (logs/"matched_tools.tsv").open("w",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(data)
    print((logs/"matched_tools.tsv").read_text(),end="")
if __name__=="__main__":
    main()
