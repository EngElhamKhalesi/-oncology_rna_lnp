"""Command line interface."""
import argparse,csv,json
from pathlib import Path
from .pipeline import run
def main():
 p=argparse.ArgumentParser(description="Calculate sequence descriptors, KRAS allele checks, and reference LNP stoichiometry.")
 p.add_argument("--input",help="Optional JSON input with sequences, kras_aso, and lnp settings")
 p.add_argument("--output-dir",default="results",help="Directory for report files")
 a=p.parse_args(); result=run(a.input); out=Path(a.output_dir); out.mkdir(parents=True,exist_ok=True)
 (out/"summary.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
 with (out/"sequence_report.csv").open("w",newline="",encoding="utf-8") as f:
  w=csv.DictWriter(f,fieldnames=result['sequences'][0].keys()); w.writeheader(); w.writerows(result['sequences'])
 with (out/"summary.md").open("w",encoding="utf-8") as f:
  f.write("# Oncology RNA/LNP calculation summary\n\n> "+result['status']+"\n\n")
  f.write("## Oligonucleotide descriptors\n\n| Target | Length | GC % | Tm °C | MW g/mol | Hairpin heuristic | TLR motif |\n|---|---:|---:|---:|---:|---|---|\n")
  for x in result['sequences']: f.write(f"| {x['target']} | {x['length']} | {x['gc_pct']} | {x['tm_c'] if x['tm_c'] is not None else 'n/a'} | {x['molecular_weight_g_mol']} | {x['hairpin_risk_heuristic']} ({x['max_self_complement_run']}) | {'flag' if x['tlr7_8_ugugu_flag'] else 'none'} |\n")
  k=result['kras_allele_analysis']; l=result['lnp']
  f.write(f"\n## KRAS G12D allele motif check\n\nResult: **{'PASS' if k['pass'] else 'FAIL'}** (heuristic).\n\n## LNP reference design\n\nDiameter {l['diameter_nm']} nm; raw sphere mass {l['raw_particle_mass_fg']:.3f} fg; reference calibrated mass {l['calibrated_particle_mass_fg']} fg; payload {l['payload_wt_pct']} wt%; raw mass-derived duplex estimate {l['raw_duplexes_per_particle']:.3g}; calibrated reference target {l['calibrated_duplexes_per_particle']}; N/P {l['np_ratio']}.\n\n## Limitations\n\n"+"\n".join("- "+x for x in result['limitations'])+"\n")
 print(f"Wrote {out/'summary.md'}, {out/'summary.json'}, and {out/'sequence_report.csv'}")
if __name__=='__main__': main()
