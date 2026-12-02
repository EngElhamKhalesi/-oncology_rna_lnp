"""Load sequence definitions and assemble machine-readable prediction report."""
import json
from pathlib import Path
from .sequences import gc_percent,molecular_weight,tm_wallace,hairpin_risk,has_tlr_motif
from .allele import evaluate_kras,DEFAULT_ASO
from .lnp import calculate_lnp
DEFAULT_SEQUENCES=[{"target":"HER2","type":"siRNA duplex (19 nt + dTdT)","sequence":"GCAGAAUGCCAGGUUCUGU","dna":False,"tm_applicable":True,"reported_gc_pct":52.8,"reported_tm_c":65.6,"reported_mw_g_mol":12700},{"target":"BIRC5","type":"siRNA duplex (19 nt + dTdT)","sequence":"GGACCACCGCAUCUCUACA","dna":False,"tm_applicable":True,"reported_gc_pct":57.9,"reported_tm_c":69.7,"reported_mw_g_mol":13330},{"target":"KRAS G12D","type":"ASO gapmer","sequence":DEFAULT_ASO,"dna":True,"tm_applicable":False,"reported_gc_pct":46.7,"reported_mw_g_mol":4472},{"target":"CTNNB1","type":"Cas13d gRNA","sequence":"GAAGUGAAUGCUGCUGCUGUGUGAAUU","dna":False,"tm_applicable":False,"reported_gc_pct":41.4,"reported_mw_g_mol":9304}]
def run(input_path=None):
    data=json.loads(Path(input_path).read_text(encoding='utf-8')) if input_path else {}
    seqs=data.get('sequences',DEFAULT_SEQUENCES); results=[]
    for x in seqs:
        seq=x['sequence']; risk,run=hairpin_risk(seq)
        results.append({"target":x['target'],"type":x.get('type','oligo'),"sequence":seq,"length":len(seq),"gc_pct":round(gc_percent(seq),1),"tm_c":round(tm_wallace(seq),1) if x.get('tm_applicable',False) else None,"molecular_weight_g_mol":round(molecular_weight(seq,x.get('dna',False)),1),"hairpin_risk_heuristic":risk,"max_self_complement_run":run,"tlr7_8_ugugu_flag":has_tlr_motif(seq),"reference_gc_pct":x.get('reported_gc_pct'),"reference_tm_c":x.get('reported_tm_c'),"reference_mw_g_mol":x.get('reported_mw_g_mol')})
    return {"title":"Oncology RNA/LNP design calculation summary","status":"computational research summary; not validated for clinical or experimental use","sequences":results,"kras_allele_analysis":evaluate_kras(data.get('kras_aso',DEFAULT_ASO)),"lnp":calculate_lnp(**data.get('lnp',{})),"limitations":["Tm and hairpin are simplified sequence heuristics; no nearest-neighbor thermodynamics or folding engine is used.","Allele check tests short codon-complement motifs and does not model binding affinity or full transcript variation.","Reference calibration values are supplied as reference fields; they are not inferred from the raw equations.","LNP N/P and encapsulation are design inputs/reference estimates; this tool does not predict biological performance."]}
