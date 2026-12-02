"""KRAS G12D local context and simple allele-discrimination check."""
from .sequences import normalize, reverse_complement
MUTANT_CONTEXT="AAAGUGGUGCAAUGAGUGG"
WILDTYPE_CONTEXT="AAAGGGGUGCAAUGAGUGG"
DEFAULT_ASO="UUUCACCACGUCAAC"  # reference reports this strand as 3′→5′
def evaluate_kras(aso=DEFAULT_ASO):
    s=normalize(aso).replace("T","U")
    # Check mutant codon complement and WT codon complement in the written oligo.
    mutant_comp=reverse_complement("GUG")
    wt_comp=reverse_complement("GGG")
    return {"aso_as_provided":s,"aso_reverse":s[::-1],"mutant_codon_complement":mutant_comp,
      "mutant_match":mutant_comp in s,"wt_codon_complement":wt_comp,"wt_complement_absent":wt_comp not in s,
      "pass": mutant_comp in s and wt_comp not in s,
      "mutant_context":MUTANT_CONTEXT,"wildtype_context":WILDTYPE_CONTEXT,
      "note":"Heuristic motif check only; does not establish experimental allele selectivity."}
