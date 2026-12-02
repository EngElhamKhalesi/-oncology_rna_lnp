"""Sequence descriptors and simple heuristic secondary-structure risk."""
import re
RNA_MW = {"A":329.2,"U":306.2,"G":345.2,"C":305.2}
DNA_MW = {"A":313.2,"T":304.2,"U":304.2,"G":329.2,"C":289.2}
COMP = {"A":"U","U":"A","G":"C","C":"G","T":"A"}

def normalize(seq):
    s=re.sub(r"\s+", "", seq.upper())
    if not s or any(b not in "AUGCT" for b in s): raise ValueError("Sequence must contain only A/U/G/C/T")
    return s
def gc_percent(seq):
    s=normalize(seq); return 100*(s.count("G")+s.count("C"))/len(s)
def molecular_weight(seq, dna=False):
    s=normalize(seq); table=DNA_MW if dna else RNA_MW
    return sum(table[b] for b in s)-61.96
def tm_wallace(seq, offset=0.0):
    s=normalize(seq); return 64.9+41*(s.count("G")+s.count("C")-16.4)/len(s)+offset
def reverse_complement(seq):
    s=normalize(seq); return "".join(COMP["T" if b=="U" else b] for b in reversed(s))
def max_self_complement_run(seq):
    s=normalize(seq); best=0
    # longest contiguous antiparallel complementary segment; approximate intramolecular pairing potential
    for i in range(len(s)):
        run=0
        for j in range(min(i+1,len(s)-i)):
            a=s[i-j]; b=s[i+j]
            if COMP.get("T" if a=="U" else a)==b: run+=1; best=max(best,run)
            else: break
    return best
def hairpin_risk(seq):
    run=max_self_complement_run(seq)
    return ("low" if run<4 else "moderate" if run<6 else "high", run)
def has_tlr_motif(seq): return "UGUGU" in normalize(seq).replace("T","U")
