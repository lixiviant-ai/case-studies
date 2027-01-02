"""Match rows, not just totals. Tested on the versions in README. Run on a fresh study build."""
import argparse,csv,json,subprocess,os
from pathlib import Path
from build_study import sha,write_table,require

def data(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def records(path):
    return [s.split("\t") for s in path.read_text().splitlines() if s and s[0]!="#"]
def unique_report(path,pattern):
    files=list(path.glob(pattern))
    require(len(files)==1,pattern)
    return files[0]
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--ebi",action="store_true",help="also run both EBIvariation executables")
    p.add_argument("--out",type=Path,default=Path("baseline"))
    opts=p.parse_args()
    root=opts.work.resolve(); log=opts.out.resolve()
    hashes=json.loads((root/"file_hashes.json").read_text())
    for name,h in hashes.items():
        require(sha((root/name).read_bytes())==h,"file changed: "+name)
    require(not (root/"reference.fa.fai").exists(),"use a fresh build for a fresh index")
    log.mkdir(exist_ok=False,parents=True)
    calls=[]
    def run(tag,cmd):
        cp=subprocess.run(cmd,cwd=root,env={**os.environ,"LC_ALL":"C"},capture_output=True)
        for label,blob in (("out",cp.stdout),("err",cp.stderr)):
            (log/(tag+"."+label)).write_bytes(blob)
        calls.append([tag,cp.returncode,json.dumps(cmd)])
        with (log/"commands.tsv").open("a",newline="",encoding="utf-8") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n")
            if len(calls)==1: writer.writerow(["run","exit","argv"])
            writer.writerow(calls[-1])
        return cp.returncode,(cp.stdout+cp.stderr).decode("utf-8",errors="replace")
    versions=[]
    for tool in ["bcftools","samtools"]+(["vcf_validator","vcf_assembly_checker"] if opts.ebi else []):
        rc,msg=run(tool,[tool,"--version"])
        require(rc==0,tool)
        first_line=msg.splitlines()[0]
        if tool=="vcf_assembly_checker":
            first_line=f"{tool} {first_line.split()[-1]}"
        versions.append((tool,first_line))
    write_table(log/"versions.tsv",["tool","version"],versions)
    print(versions)
    rc,_=run("index",["samtools","faidx","reference.fa"])
    require(rc==0 and (root/"reference.fa.fai").read_text().split()[:2]==["20","63025520"],"faidx")
    rc,bed=run("export",["bcftools","query","-f",r"%CHROM\t%POS0\t%END\t%ID\n","original.vcf"])
    require(rc==0 and bed.splitlines()==["\t".join(r[k] for k in ("contig","start0","end0","key")) for r in data(root/"bed_intervals.tsv")],"BED export")
    checks=data(root/"decisions.tsv")
    results=[]
    for label in ["original","left","right","left_retained","right_retained","restored","mixed_selected","alias_mapped","alias_unmapped"]:
        file=label+".vcf"
        source=records(root/file)
        rows=[x for x in checks if x["case"]==label]
        unknown=label=="alias_unmapped"
        if not unknown:
            require([(r[2],r[1],r[3],r[4]) for r in source]==[(r["key"],r["trial_pos1"],r["ref"],r["alt"]) for r in rows],"source ID join")
            locations=[f"20:{r[1]}-{r[1]}" for r in source]
            regions=log/(label+".regions")
            regions.write_text("\n".join(locations)+"\n")
            rc,s=run(label+".lookup",["samtools","faidx","-r",str(regions),"reference.fa"])
            require(rc==0 and s.splitlines()==[z for h,r in zip(locations,rows) for z in (">"+h,r["trial_base"])],"samtools lookup")
        good=[r for r,t in zip(source,rows) if t["ref_equal"]=="1"]
        bad=[t for t in rows if t["ref_equal"]=="0"]
        def norm(mode,src,tag):
            dest=log/(label+"."+tag+".vcf")
            code,txt=run(label+"."+tag,["bcftools","norm","-f","reference.fa","-c",mode,"-Ov","-o",str(dest),src])
            return code,txt,dest
        strict,s,sv=norm("e",file,"strict")
        warn,w,wv=norm("w",file,"warn")
        if unknown:
            require(strict!=0 and warn!=0 and "chr20" in s and "chr20" in w,"unmapped contig")
        else:
            if bad:
                require(strict!=0 and "mismatch" in s.lower() and ("20:"+bad[0]["trial_pos1"]) in s,"strict failure")
            else:
                require(strict==0 and records(sv)==source,"strict pass")
            require(warn==0 and records(wv)==source,"warning input preservation")
            mismatch=[l.split("\t")[1:] for l in w.splitlines() if l.startswith("REF_MISMATCH\t")]
            require(mismatch==[["20",r["trial_pos1"],r["ref"],r["trial_base"]] for r in bad],"REF_MISMATCH details in "+label)
        if bad:
            rc,_,drop=norm("x",file,"exclude_demo")
            require(rc==0 and records(drop)==good==records(root/(label+"_retained.vcf")),"exclusion membership")
            rc,_,recheck=norm("e",str(drop),"excluded_strict")
            require(rc==0 and records(recheck)==good,"retained check")
        fmt=assembly=matches="not_run"
        if opts.ebi:
            fmt,f=run(label+".format",["vcf_validator","-i",file,"-r","summary,text","-o",str(log)])
            require(fmt==0 and "input file is valid" in f and "warning" not in unique_report(log,file+".errors.*.txt").read_text().lower(),"format "+label)
            assembly,text=run(label+".assembly",["vcf_assembly_checker","-i",file,"-f","reference.fa","-r","summary,text,valid","-o",str(log)])
            valid=records(unique_report(log,file+".valid_assembly_report.*.txt"))
            messages=unique_report(log,file+".text_assembly_report.*.txt").read_text().splitlines()
            require(valid==good and bool(assembly)==bool(unknown or bad),"EBI valid rows")
            if unknown:
                require(len(messages)==len(source) and all("not present" in z for z in messages),"unknown contig")
                matches="unresolved"
            else:
                require(f"Number of matches: {len(good)}/{len(source)}" in text and len(messages)==len(bad),"EBI totals")
                for msg,x in zip(messages,bad):
                    require(f"position {x['trial_pos1']}," in msg and f"allele '{x['ref']}'" in msg and f"expected '{x['trial_base']}'" in msg,"EBI mismatch")
                matches=len(valid)
        results.append((label,len(source),strict,warn,"unresolved" if unknown else len(bad),fmt,assembly,matches))
    write_table(log/"comparison.tsv",["case","input_rows","bcf_strict_exit","bcf_warn_exit","bcf_warn_mismatches","ebi_format_exit","ebi_assembly_exit","ebi_matches"],results)
    print((log/"comparison.tsv").read_text())
    print("All enabled row checks passed. Expected nonzero tool exits are included.")
if __name__=="__main__":
    main()
