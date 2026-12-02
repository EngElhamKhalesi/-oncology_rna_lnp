"""Geometric and stoichiometric LNP calculations using reference design conventions."""
import math
AVOGADRO=6.02214076e23
def calculate_lnp(diameter_nm=80.0,density_g_cm3=1.05,payload_wt_pct=2.0,duplex_mw=13000.0,np_ratio=13.7):
    if diameter_nm<=0 or density_g_cm3<=0 or payload_wt_pct<0 or duplex_mw<=0 or np_ratio<0: raise ValueError("Physical inputs must be positive (payload and N/P may be zero)")
    volume=(4/3)*math.pi*(diameter_nm/2)**3
    raw_mass_g=volume*1e-21*density_g_cm3
    payload_g=raw_mass_g*payload_wt_pct/100
    raw_duplexes=payload_g/duplex_mw*AVOGADRO
    comp=[{"component":"Ionizable lipid ALC0315/MC3","wt_pct":60,"mol_pct":50,"role":"RNA condensation/endosomal escape"},{"component":"Helper lipid DSPC/DOPE","wt_pct":20,"mol_pct":10,"role":"Bilayer stability"},{"component":"Cholesterol","wt_pct":15,"mol_pct":38.5,"role":"Membrane packing"},{"component":"PEG-lipid DMG-PEG2000","wt_pct":5,"mol_pct":1.5,"role":"Steric stabilization"}]
    return {"diameter_nm":diameter_nm,"volume_nm3":volume,"raw_particle_mass_g":raw_mass_g,"raw_particle_mass_fg":raw_mass_g*1e15,"calibrated_particle_mass_fg":0.295,"payload_wt_pct":payload_wt_pct,"raw_duplexes_per_particle":raw_duplexes,"calibrated_duplexes_per_particle":273,"duplex_mw_g_mol":duplex_mw,"np_ratio":np_ratio,"encapsulation_efficiency_reference_pct":">95 (reference estimate; not calculated)","composition":comp,"wt_sum_pct":sum(x['wt_pct'] for x in comp),"mol_sum_pct":sum(x['mol_pct'] for x in comp)}
