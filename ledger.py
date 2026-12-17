"""Lossless job-log storage: regenerate ordered roots, never infer any count.

The expanded log must match the original SHA-256. The independent
path-join comparison checks all roots, including those regenerated here.
"""
from pathlib import Path
from hashlib import sha256
import lzma, subprocess

def digest(path):
    h=sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def pack(ledger,short):
    with ledger.open("rb") as src,lzma.open(short,"wb",preset=3) as dst:
        for b in src:
            if b.startswith(b"job "):
                fields=b.split(None,6)
                dst.write(b" ".join(fields[3:6])+b"\n")
            elif not b.startswith((b"p ",b"polygons ")):
                dst.write(b)

def source(census):
    text=census.read_text()
    if text.count("struct Hit {")!=1:raise ValueError("source")
    return text.split("struct Hit {")[0]+r"""
// Input on stdin: same matrices and coordinate order as the direct run.
// The short file contains three integers per job; other records are literal.
#include <fstream>
#include <string>
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::ifstream src(argv[1]);
    if(!src)return 2;
    init();
    if(n==46080&&period==240){lo=4;hi=7;}
    else if(n==23040&&period==120){lo=3;hi=6;}
    else abort();
    generate();
    std::string line;
    for(int g=lo;g<=hi;g++){
        for(int i=0;i<int(seeds[g].size());i++){
            if(!getline(src,line))abort();
            printf("job %d %d %s",g,i,line.c_str());
            for(int j=0;j<g;j++)printf(" %d",seeds[g][i].v[j]);
            puts("");
        }
        if(!getline(src,line)||!line.starts_with("done "))abort();
        puts(line.c_str());
    }
    while(getline(src,line))puts(line.c_str());
    if(!src.eof())abort();
}
"""

def expand(short,src,exe,ledger,expected):
    import shutil
    plain=ledger.with_suffix(".counts")
    with lzma.open(short) as inp,plain.open("wb") as f:
        shutil.copyfileobj(inp,f)
    with src.open("rb") as f,ledger.open("wb") as out:
        subprocess.run([str(exe.resolve()),str(plain)],stdin=f,stdout=out,check=True)
    if digest(ledger)!=expected:raise ValueError("expanded log digest differs")
    plain.unlink()
