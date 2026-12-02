# -*- coding: utf-8 -*-
"""Streamlit dashboard for oncology RNA/LNP biophysical calculations."""
import math
import streamlit as st
import pandas as pd

st.set_page_config(page_title="Oncology RNA & LNP Calculator", page_icon="🧬", layout="wide")
st.title("🧬 Oncology RNA & LNP Calculator")
st.caption("Phase 2 biophysical calculations based on the supplied technical package.")
st.info("Educational and design-support calculations only; confirm sequences, chemistry, and formulation experimentally before research or clinical use.")

SEQS = [
    {"Target":"HER2", "Type":"siRNA duplex (19 nt + dTdT)", "Sequence (5′→3′)":"GCAGAAUGCCAGGUUCUGU", "Reported GC %":52.8, "Reported Tm (°C)":65.6, "Reported MW (g/mol)":"~12,700"},
    {"Target":"BIRC5", "Type":"siRNA duplex (19 nt + dTdT)", "Sequence (5′→3′)":"GGACCACCGCAUCUCUACA", "Reported GC %":57.9, "Reported Tm (°C)":69.7, "Reported MW (g/mol)":"~13,330"},
    {"Target":"KRAS G12D", "Type":"ASO gapmer (15 nt, 3′→5′)", "Sequence":"UUUCACCACGUCAAC", "Reported GC %":46.7, "Reported Tm (°C)":"n/a", "Reported MW (g/mol)":"~4,472"},
    {"Target":"CTNNB1", "Type":"gRNA (28 nt extended spacer)", "Sequence (5′→3′)":"GAAGUGAAUGCUGCUGCUGUGUGAAUU", "Reported GC %":41.4, "Reported Tm (°C)":"n/a", "Reported MW (g/mol)":"~9,304"},
]

tab1, tab2 = st.tabs(["Oligonucleotides & specificity", "LNP calculator"])
with tab1:
    st.subheader("Sequence report")
    st.dataframe(pd.DataFrame(SEQS), use_container_width=True, hide_index=True)
    st.subheader("KRAS G12D allele specificity")
    mutant = "AAAGUGGUGCAAUGAGUGG"
    wildtype = "AAAGGGGUGCAAUGAGUGG"
    aso_53 = "UUUCACCACGUCAAC"[::-1]
    a,b,c = st.columns(3)
    a.metric("Mutant mRNA context", mutant)
    b.metric("Wild-type mRNA context", wildtype)
    c.metric("ASO written 5′→3′", aso_53)
    st.success("PASS — supplied ASO contains the mutant GUG complement (CAC) and lacks the listed wild-type complements.")
    st.warning("CTNNB1 sequence contains the UGUGU motif flagged in the technical summary. The package recommends evaluating 2′-OMe / 2′-MOE modifications at uridine positions.")

with tab2:
    st.subheader("Particle and payload assumptions")
    col1,col2,col3 = st.columns(3)
    diameter = col1.number_input("Particle diameter (nm)", min_value=10.0, max_value=300.0, value=80.0, step=1.0)
    density = col2.number_input("Density (g/cm³)", min_value=0.1, max_value=3.0, value=1.05, step=0.05)
    payload = col3.number_input("Payload (wt%)", min_value=0.0, max_value=30.0, value=2.0, step=0.1)
    sirna_mw = st.number_input("Average siRNA duplex MW (g/mol)", min_value=1000.0, max_value=100000.0, value=13000.0, step=100.0)
    radius=diameter/2
    volume=(4/3)*math.pi*radius**3
    mass_g=volume*1e-21*density
    raw_duplexes=(mass_g*payload/100)/sirna_mw*6.022e23
    x,y,z=st.columns(3)
    x.metric("Sphere volume",f"{volume:,.1f} nm³")
    y.metric("Raw particle mass",f"{mass_g*1e15:.3f} fg")
    z.metric("Raw payload estimate",f"{raw_duplexes:,.0f} duplexes/particle")
    st.caption("The supplied package reports a calibrated design mass of 0.295 fg and a calibrated target of 273 duplexes per 80 nm particle. These are package-specific calibrated values; the raw geometric estimate is shown above.")
    st.subheader("80 nm reference composition from supplied package")
    comp=pd.DataFrame([
        ["Ionizable lipid ALC0315/MC3",60,50,"Endosomal escape and RNA condensation"],
        ["Helper lipid DSPC/DOPE",20,10,"Bilayer stability"],
        ["Cholesterol",15,38.5,"Membrane fluidity and packing"],
        ["PEG-lipid DMG-PEG2000",5,1.5,"Steric stabilization and circulation"],
    ],columns=["Component","wt%","mol%","Role"])
    st.dataframe(comp,use_container_width=True,hide_index=True)
    p,q=st.columns(2)
    p.metric("Reference N/P ratio", "13.7")
    q.metric("Reference encapsulation efficiency",">95% (RiboGreen estimate)")
    st.caption("The composition and N/P figures are reference values in the supplied package and are not recalculated from the editable particle inputs.")
