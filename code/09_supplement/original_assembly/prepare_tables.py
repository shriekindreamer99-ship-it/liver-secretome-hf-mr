"""Assemble immutable research results into the supplemental table deliverables."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import math
import re
import sys

DEST = Path(__file__).resolve().parents[2]
ROOT = DEST.parents[3]
OUT = ROOT / "outputs"
WORK = ROOT / "work"
SCRATCH = Path(sys.argv[1])
A = "outputs/final_postfreeze/"
B = "outputs/final_addendum/"
C = "outputs/final_two/"
O = "outputs/observational_comparison/"
F = "outputs/manuscript/main_figures_v10/data/"
LOG = "outputs/deviation_log.md"
UNCERTAIN = "Blank means unavailable, not reported, or not applicable as indicated by the row status. A numeric zero is an archived value. Infinite log P and other nonnumeric source flags remain text."
P = "Prespecified analysis (including dated pre-analysis amendments)."
E = "Post-freeze exploratory analysis."
DATA = []
SUMMARY = []
SOURCES = []
BLUEPRINT = {}
NA = "—"


def read(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def text_value(v):
    return str(v if v is not None else NA).replace("|", r"\|").replace("\n", " ")


def mtable(columns, rows):
    return "\n".join(["| " + " | ".join(map(text_value, columns)) + " |",
                      "| " + " | ".join(["---"] * len(columns)) + " |",
                      *("| " + " | ".join(map(text_value, row)) + " |" for row in rows)])


def docs(paths):
    return " · ".join(f"[{Path(path).name}](<{ROOT / path}>)" for path in paths)


def summary(n, title, status, unit, missing, sources, columns=None, rows=None, extra=""):
    BLUEPRINT[n] = title, "PDF section"
    for path in sources:
        SOURCES.append((f"S{n}", "Summary", path))
    body = mtable(columns, rows) if columns else extra
    notes = extra if columns else ""
    SUMMARY.append(f"## Table S{n}. {title}\n\n**Analysis status.** {status}\n\n{body}\n\n"
                   f"**Fields and units.** {unit}\n\n**Missingness.** {missing}\n\n"
                   + (notes + "\n\n" if notes else "") + f"**Source files.** {docs(sources)}\n")


def block(title, path, rows=None):
    paths = [path] if isinstance(path, str) else path
    rows = read(paths[0]) if rows is None else list(rows)
    assert rows, title
    return dict(title=title, sources=paths, rows=rows)


def arr(n, short, title, status, unit, blocks, missing=UNCERTAIN):
    BLUEPRINT[n] = title, f"Workbook · S{n} {short}"
    for b in blocks:
        for path in b["sources"]:
            SOURCES.append((f"S{n}", b["title"], path))
    DATA.append(dict(id=f"S{n}", name=f"S{n} {short}", title=title, status=status,
                     units=unit, missing=missing, blocks=blocks))


release = [
 ("HPA", "v26.0", "Candidate and expression annotations", "Human tissue and cell atlas", "Release gene boundaries", "HPA release files and source study (Uhlén et al., 2019)"),
 ("deCODE", "SomaScan v4 ST01/ST02 and relevant regional releases", "Circulating pQTL", "Icelandic discovery study, 35,559 overall", "GRCh38", "Published tables and release-specific archive request (Ferkingstad et al., 2021)"),
 ("UKB-PPP", "Olink Explore 3072 EUR ST3/ST9 plus selected full cis assays", "Circulating pQTL", "34,557 European participants in discovery", "GRCh38", "Published tables and controlled archive routes where applicable (Sun et al., 2023)"),
 ("GTEx", "v8 Liver and Heart Left Ventricle", "Liver eQTL and F1 direction check, bulk expression for T1", "Liver eQTL n=208, use tissue-specific sample sizes", "GRCh38", "GTEx and EMBL-EBI eQTL releases (GTEx Consortium, 2020)"),
 ("1000 Genomes", "NYGC 30×, 20220422_3202", "LD, frequencies and display LD", "503 EUR", "GRCh38", "IGSR 30× release (Byrska-Bishop et al., 2022)"),
 ("MRI liver fat", "Haas GCST90029073", "Gate exposure, exploratory given overlap", "UK Biobank imaging, 32,974", "GRCh37 source", "GWAS Catalog / study release (Haas et al., 2021)"),
 ("NAFLD", "FinnGen R13 NAFLD", "Backup gate exposure", "3,943 cases, 496,243 controls", "GRCh38", "FinnGen R13 release manifest (Kurki et al., 2023, cohort paper)"),
 ("LV mass", "GCST90797578", "Primary and gate outcome", "EUR UKB CMR, 56,204 registered, 56,210 in queried harmonized rows", "GRCh38 harmonized", "GWAS Catalog (Nicholls et al., 2026)"),
 ("Overall HF", "HERMES2 Pheno1 EUR FORMAT-METAL", "Primary HF outcome", "139,533 cases, 1,568,809 controls", "GRCh37", "Cardiovascular Disease Knowledge Portal (Henry et al., 2025)"),
 ("Strict HF", "FinnGen R12 I9_HEARTFAIL", "Concordance and alternate coverage", "37,653 cases, 462,695 controls", "GRCh38", "FinnGen R12 manifest (Kurki et al., 2023, cohort paper)"),
 ("Incident HF protein associations", "Shah Source Data, Supplemental Figure 4 and Figure 2a and 2b sheets", "Observational comparison", "ARIC visit 3, ARIC visit 5, HUNT 3", "Not applicable", "Publication Source Data (Shah et al., 2024)"),
 ("Pan-UKB biomarkers", "EUR both sexes IRNT, 30640/30780/30870", "APOH lipid colocalization and biological comparators", "ApoB n=399,003, LDL-C n=400,223, triglycerides n=400,639", "GRCh37 source, harmonized regions in GRCh38 where used", "Pan-UKB (Karczewski et al., 2025)"),
 ("Broadaway liver eQTL", "Zenodo v2 marginal and isolated conditional archives", "Post-freeze liver colocalization", "Four EUR cohorts, up to 1,183", "GRCh37 source", "Zenodo 20433104 (Broadaway et al., 2024)"),
 ("Published HF references", "Main Table 2 and SD6, SD9 and SD10", "Direction and calibration comparators", "Fenland proteomics and HERMES/MVP sources", "As reported", "Study supplement (Rasooly et al., 2023)"),
 ("Serum iron", "Bell et al. published EUR GWAS", "Availability check for HAMP", "163,511, no usable local exact outcome result", "GRCh38", "Study release (Bell et al., 2021)"),
 ("LVEF and GLS", "GCST90435261 and GCST90435266", "Inputs audited, no archived outcome estimates in this study", "36,083 and 35,052", "GRCh37", "GWAS Catalog and local checksum audit"),
 ("Hypertensive heart disease", "FinnGen R12 I9_HYPTENSHD", "Metadata audited, no archived outcome estimates in this study", "11,728 cases, 345,634 controls", "GRCh38", "FinnGen R12 manifest"),
]
summary(1,"Data Sources, Versions, Sample Sizes, and Access Conditions","Documentation reflects main, exploratory and audited-only uses.",
        "Study or release is the input identifier. N is the source study count unless the cell specifies a variant-specific count. Build denotes source or harmonized genome assembly.",
        "Variant-specific sample sizes and restricted archive access vary by assay.",
        [A+"a3_data_sources.csv","outputs/outcome_audit.md","outputs/p3_assay_manifest.csv","outputs/observational_data_availability.md"],
        ["Dataset","Release","Use","Study or analysis population","Coordinates","Access or citation"],release)

timeline = [
 ("Dec 2","Candidate lock and GTEx fallback eligibility","Before Stage 1 estimates","Prespecified","141 candidates. The original C3 plan called for separate outcome MR for the five eQTL-only genes."),
 ("Dec 2","Liver-fat gate and P2b backup rule","Before gate results","Pre-analysis amendment","Overlap and tool-strength rules recorded before B1."),
 ("Dec 2","Liver-fat gate results and mediation decision","After gate results, before Stage 1","Prespecified decision applied","Both IVW estimates missed the gate. Mediation and F2 exited the scope. F1 was retained."),
 ("Dec 2","P8 assignments and fixed screening families","Before Stage 1 estimates","Pre-analysis amendment","117 primary, five eQTL-only, 117 BH hypotheses per primary outcome."),
 ("Dec 2–3","Single-lead screen, FinnGen concordance and Stage 2 entry","Rules before Stage 1 estimates","Prespecified with documented amendments","Stage 2 entry included FDR hits and eligible anchors. Final complete-cis follow-up was scoped to eligible assays and HP."),
 ("Dec 3","Saturated deCODE P tie order in Stage 2","After initial regional calculations, before final Stage 2 outputs","Within-analysis deviation","Wald F ranks saturated ties. Stage 1 input stayed fixed."),
 ("Dec 3","APOH lipid colocalization","After Stage 2 APOH signal, protocol before added lipid results","Pre-freeze exploratory","Pairwise Pan-UKB analysis was added."),
 ("Dec 3","Complete H0–H4 and four-way reporting","Base shared threshold before Stage 2. Additional labels after results","Pre-freeze exploratory presentation","Retained all posteriors and added the weak-regional group for interpretation."),
 ("Dec 3","Main result freeze and evidence tiers","Tier combination after Stage 2 results","Frozen result and post-result tier rules","Components were defined earlier. Combination into tiers occurred at freeze."),
 ("Dec 3","Whole-pool MDE and T1 RNA grading","After main freeze. Rules before each supplement's results","Post-freeze exploratory","Initial 117-protein detectability and 16-gene descriptive expression."),
 ("Dec 3","Proxy coverage and estimates, HAMP/CP alternate outcome","After main freeze. Rules before corresponding results","Post-freeze exploratory","No replacement of original untestable rows."),
 ("Dec 3","Broadaway availability and marginal comparison","After main freeze. Rules before marginal results","Post-freeze exploratory","APOH untestable. MST1 marginal prepared separately from conditional follow-up."),
 ("Dec 4","CI scenarios, cardiac prior sensitivities and coverage ledger","After main freeze. Rules before this round","Post-freeze exploratory","Full fixed-denominator precision, 54 stored posteriors, five shared-prior levels and funnel audit."),
 ("Dec 4","HF calibration and biological comparators","After main freeze. Lists and rules before calibration or reference estimates","Post-freeze exploratory","Five out-of-pool proteins. Two full follow-ups. Four lipid pairs and an unavailable HAMP–iron pair."),
 ("Dec 4","MST1 marginal prior sensitivity and isolated eQTL signals","After marginal findings. Rules before sensitivity or conditional results","Post-freeze exploratory","Five priors on marginal data and three isolated signals per assay at the baseline prior."),
 ("Dec 4","Coverage of three previously strong HF references","After main freeze. Rules before reference estimates","Post-freeze exploratory","Frozen leads, alternatives, Fenland variants and proxies preserved as separate records."),
 ("Dec 5","APOH display exports and posterior display labels","After estimates","Display only","LD display, six deCODE underflow display values, and weak regional evidence display label."),
 ("Dec 5","Observational feasibility and locked classification","Feasibility without reference to genetic estimates. Classification rules before pairs","Post-freeze exploratory","Shah data selected with a threshold of 59/98. Comparison rule checksum recorded before pairing."),
 ("Dec 6","C3 reporting deviation","Retrospective archive audit","Reporting amendment","The five instruments were archived and their outcome MR was not pursued. No traceable output is available."),
]
summary(2,"Analysis Timeline, Prespecification, and Deviations","Chronological documentation.",
        "Dates are local to Asia/Shanghai in 2026. Timing is relative to the relevant results and distinguishes earlier main results from later exploratory results.",
        "No date was inferred for an undocumented computation.",
        ["outputs/run_log.md",LOG,"outputs/analysis_freeze.md",B+"analysis_freeze.md",C+"analysis_freeze.md","work/observational_comparison/rule_lock_sha256.txt"],
        ["Date","Decision or analysis","Timing relative to results","Analysis status","Scope"],timeline)

strobe_path = "outputs/manuscript/STROBE-MR_checklist.md"
strobe = []
for line in (ROOT/strobe_path).read_text().splitlines():
    m = re.match(r"\| (\d+\S*) \| (.+?) \| (.+) \|$",line)
    if m:
        k,what,status=m.groups()
        fixes = {
            "1": "The supplied title identifies MR. The abstract Methods names the two-stage cis-MR study. Main title and Abstract.",
            "2": "Main Introduction gives biological background and rationale for MR.",
            "3": "Main Introduction and Methods define the objectives and IV assumptions. Supplemental Methods S1 and Table S2 distinguish prospective and exploratory work.",
            "4e": "Main Methods, Ethics gives the current statement. Author confirmation of the institutional determination is pending.",
            "5": "Main Methods, Study Design states relevance, independence and exclusion restriction. Supplemental Methods S3–S4 give harmonization and sensitivity-method assumptions.",
            "6a": "Main Methods, Outcomes and Statistical Analysis state the effect scales. Supplemental Methods S3 reconciles HERMES2 relative-risk terminology with the release field label.",
            "6c": "Main Methods and Supplemental Methods S2–S4 identify the Wald, IVW and robustness estimators, with the covariance and uncertainty rules. Source-cohort covariates remain in the primary releases.",
            "13c": "The revised manuscript and supplement do not report a directional or bidirectional MR for the primary screen. Earlier separate results remain outside this package.",
            "9a": "Main Statistical Analysis and Supplemental Methods S2–S4 identify software and settings. Historical environment records remain to be confirmed.",
            "9b": "Main Methods states that the dated local records are not a formal preregistration. Supplemental Methods S1 and Table S2 give the chronology.",
            "19": "Main Data Availability, Table S1 and the source index describe the files. Release URL, DOI and access conditions are pending.",
        }
        status=fixes.get(k,re.sub(r"\s*\[([^\]]+)\]\([^)]+\)","",status).strip(" ·"))
        if not k.isdigit() and k not in fixes:
            status = re.sub(r"\bDocumented\.\*\*|\bDrafted\.\*\*", "", status).strip()
        status = status.replace("**", "")
        strobe.append((k,what,status,"Pending pagination"))
summary(3,"STROBE-MR Reporting Checklist","Reporting checklist adapted from Skrivankova et al. (2021) and the existing project checklist.",
        "Item is the STROBE-MR identifier. Location gives the current textual anchor. Page numbers refer to the eventual typeset manuscript.",
        "Pending pagination indicates that the text has no final page coordinate.",
        [strobe_path,"outputs/manuscript/results_3.4-3.6.md"],
        ["Item","Reporting element","Current location or action","Page"],strobe)

overlap = [
 ("UKB-PPP","LV mass, HERMES2 HF, Haas MRI liver fat and Pan-UKB lipids","Possible partial","UK Biobank is a shared source. Exact participant intersections are unavailable."),
 ("deCODE","HERMES2 HF and Bell serum iron","Possible partial","Both include Icelandic data. Exact participant intersections are unavailable."),
 ("deCODE","UKB LV mass, FinnGen R12 HF and Pan-UKB lipids","No common documented source cohort","Icelandic, UK and Finnish source studies as applicable."),
 ("UKB-PPP","FinnGen R12 HF","No common documented source cohort","UK Biobank and Finnish source studies."),
 ("Haas MRI liver fat","LV mass","Possible partial","Both include UK Biobank imaging."),
 ("FinnGen R13 NAFLD","LV mass","No common documented source cohort","FinnGen and UK Biobank."),
 ("HERMES2 HF","FinnGen R12 HF","Possible partial","HERMES2 includes FinnGen R3. The R3/R12 intersection is unavailable."),
 ("HERMES2 HF","Shah ARIC visit 3 and visit 5","Possible partial","ARIC contributed to HERMES2. CHS is also an HERMES2 cohort, but is not a Shah source in this comparison."),
 ("HERMES2 HF","Shah HUNT 3","No common documented source cohort","HUNT 3 was not found in the HERMES2 EUR HF cohort list."),
 ("GTEx tissue releases","GTEx liver and left ventricle","Possible partial","Shared donors are possible across tissues."),
 ("Published HF references","Current HERMES2 HF or FinnGen comparison","Possible partial","Older HERMES data and contemporary HF releases can share participant sources."),
]
summary(4,"Cohort Participation and Sample Overlap","Provenance audit across prespecified and exploratory analyses.",
        "Overlap is a cohort-level category. Individual counts are reported only where documented. Detailed pair-level archive includes additional audited inputs.",
        "An unavailable intersection is unknown. It is not assigned zero.",
        [A+"a3_overlap_pair_details.csv","outputs/sample_overlap.md","outputs/observational_data_availability.md","work/observational_precheck/metadata/hermes_tables.xlsx"],
        ["Source A","Source B","Overlap status","Basis"],overlap)

fallback = [r for r in read("outputs/iv_eqtl_fallback.csv") if r["pool_assessment"]=="eqtl_only_confirmed"]
assert {r['gene'] for r in fallback}=={"APOC4","LIPC","MASP2","ORM2","PROZ"}
locked_hash=hashlib.sha256((OUT/"list_locked.csv").read_bytes()).hexdigest()
summary(5,"Locked Candidate List and Instrument Pool Assignments",P+" The C3 deviation is recorded December 6.",
        "Counts are genes. The five named rows show their archived GTEx liver sentinel rsIDs. See Table S10 for every candidate and the instrument fields.",
        "The five eQTL-only genes have no traceable outcome MR output and were not analyzed further. They are not counted as negative.",
        ["outputs/list_locked.csv",A+"a3_funnel_all_141.csv","outputs/iv_eqtl_fallback.csv","outputs/analysis_freeze_sha256.txt",LOG],
        ["Record","Count","Pool or sentinel"],
        [("Starting list",141,"All anchored and objective candidates"),("Main cis-pQTL pool",117,"112 confirmed initially plus five P8 additions"),
         ("Liver-eQTL-only pool",5,"Separate tool records"),("Excluded",19,"No qualifying tool under the locked rules"),
         *[(r["gene"],1,r["lead_snp"]) for r in fallback]],
        f"**Locked list SHA-256.** `{locked_hash}`.")

def fnum(value, digits=6):
    return f"{float(value):.{digits}g}" if value not in (None,"","NA","NaN") else NA

gate = read("outputs/gate_univariable.csv")
gate_rows=[
 ("MRI liver fat" if "haas" in r["exposure"].lower() else "FinnGen R13 NAFLD",r["method"],r["k"],
  *(fnum(r[k]) for k in ["beta","ci_low","ci_high","p","joint_F_EUR"]),r["status"])
 for r in gate]
summary(6,"Liver-Fat Gate for Left Ventricular Mass","Prespecified gate. Haas was exploratory because imaging overlap could not be excluded.",
        "β and CI are in inverse-normal LV mass SD per unit of the source exposure. Haas uses inverse-normal MRI liver fat and FinnGen uses NAFLD log odds. k is number of analyzed instruments, P is nominal and F is the EUR joint first-stage statistic.",
        "Wald estimates are not applicable to the multi-SNP sets.",
        ["outputs/gate_univariable.csv","outputs/gate_instruments.csv","outputs/gate_summary.md"],
        ["Exposure","Estimator","k","β","95% CI low","95% CI high","P","Joint F","Model status"],gate_rows,
        "Both IVW results missed the gate. The nominal weighted-median results are retained. The backup met the minimum instrument and strength requirements.")

model_names={"fixed":"Fixed-effect meta-analysis","hunt3":"HUNT 3","aric_v3":"ARIC visit 3","aric_v5":"ARIC visit 5","random":"Random-effects meta-analysis"}
obs=read(O+"category_counts.csv")
ogroup={}
for r in obs:
    key=(r["observation_model"],r["classification"])
    ogroup.setdefault(key,{})[r["category"]]=r
obs_rows=[]
for model in model_names:
    for rule in ("main","strict_A"):
        d=ogroup[model,rule]
        one=next(iter(d.values()))
        strict={k:int(v["count"]) for k,v in d.items() if "strict" in k and "unmet" in k}
        obs_rows.append((model_names[model],rule,one["paired_denominator"],one["observationally_associated_denominator"],
                         *(d.get(k,{}).get("count","0") for k in ("A","A_prime_subset","B","C","C_plus_subset")),
                         sum(strict.values()),d["observation_threshold_unmet"]["count"],d["D"]["count"]))
summary(7,"Observational–Genetic Compatibility and Sensitivity Analyses",E+" The five-model comparison was locked before pairing.",
        "Counts are proteins using each model's Bonferroni P < 0.05. A′ is nested in A and C+ is nested in C. Strict unresolved means primary A failing the stricter benchmark. The full pool size is 117.",
        "D denotes an unpairable protein. Below threshold denotes a paired protein without an observational association under the published criterion.",
        [O+"category_counts.csv",O+"sensitivity_transitions.csv",O+"supplement_protein_comparison.csv","outputs/observational_comparison_rules.md"],
        ["Observational model","Rule","Paired n","Associated n","A","of A, A′","B","C","of C, C+","Strict unresolved","Below threshold","D"],obs_rows,
        "All sensitivity analyses use the same 89 testable pairs. HUNT 3 contributed two associated proteins (C9 and SERPINA1), both class A.")

tier=read("outputs/evidence_tiers.csv")
tier_rows=[]
for letter,description in zip("ABCD",["Stage 1 HF hit, shared locus and same-assay concordance","Stage 1 hit and shared locus, without tier 1 criteria","Stage 1 hit without qualifying colocalization","Anchors with MDE reporting"]):
    genes=[r["gene"] for r in tier if r["tier"]==letter]
    tier_rows.append((1+"ABCD".index(letter),description,len(genes),", ".join(genes)))
summary(8,"Evidence Tiers and Prespecified Anchors","Tier combinations assigned after Stage 2 at the December 3 freeze. Anchor selection was prespecified.",
        "Counts are genes. Roman tier names 1–4 correspond to archived codes A–D. Concordance uses the same assay in the r² < 0.1 analysis.",
        "An anchor with an unavailable outcome estimate can still have a planning MDE. The empirical MDE and uncertainty remain unavailable for that outcome.",
        ["outputs/evidence_tiers.csv","outputs/evidence_ladder.csv","outputs/mde_table.csv","outputs/c2_finngen_consistency.csv"],
        ["Tier","Evidence","Count","Genes"],tier_rows,
        "APOH satisfies tier 1 through UKB-PPP. HP has a separate exclusion sensitivity in Table S15. HAMP and CP alternate-outcome results are in Table S14.")

apoh = read("outputs/c2_apoh_ivw.csv")+read("outputs/c2_apoh_robust.csv")
cons={(r["platform"],r["model"]):r["consistency"] for r in read("outputs/c2_finngen_consistency.csv") if r["gene"]=="APOH"}
apoh_rows=[]
for r in apoh:
    key=r["outcome"]
    vals=[float(r[x]) for x in ("beta","ci_low","ci_high")]
    display=vals if key=="lv_mass" else [math.exp(v) for v in vals]
    model = "r² < 0.1" if r["model"]=="broad" else "r² < 0.001"
    matcher=cons.get((r["platform"],r["model"]),NA) if r["method"] in ("IVW","generalized_IVW") and key=="finngen" else NA
    apoh_rows.append([r["platform"].replace("UKB_PPP","UKB-PPP"), model, r["method"].replace("_"," "), r["k"],
                      {"lv_mass":"LV mass β (SD)","hermes":"HERMES2 RR","finngen":"FinnGen OR"}[key],
                      f"{display[0]:.5g} ({display[1]:.5g}–{display[2]:.5g})", fnum(r["p"]), matcher])
summary(9,"APOH Estimates Across Assays, Outcomes, Instrument Sets, and Estimators",P,
        "k is the count of retained instruments, and P is nominal. Effect and 95% CI are per one genetically predicted protein SD. HF coefficients and CI endpoints have been exponentiated for table display only.",
        "A dash under concordance means the rule applies to a paired IVW comparison, not that individual robust-estimator row.",
        ["outputs/c2_apoh_ivw.csv","outputs/c2_apoh_robust.csv","outputs/c2_finngen_consistency.csv","outputs/c2_apoh_mst1_strict.csv"],
        ["Platform","LD set","Estimator","k","Outcome and scale","Effect (95% CI)","P","FinnGen concordance"],apoh_rows)

arr(10,"Candidates","Locked candidates and liver-eQTL fallback instruments","Prespecified eligibility, archive funnel assembled after freeze.",
    "Gene identifiers and source tags are text. Lead eQTL β and SE are per effect allele on the GTEx v8 expression scale. Counts and F are unitless.",
    [block("All 141 assignments",A+"a3_funnel_all_141.csv"),block("Five eQTL-only tools","outputs/iv_eqtl_fallback.csv",[{**r,"outcome_mr_status":"No traceable outcome MR output. Not analyzed further."} for r in fallback]),block("Twelve P8 reviews","outputs/p8_pool_assignment.csv")])
arr(11,"Lead and harmonization","Frozen lead variants, harmonization, and pQTL assay availability",P,
    "Variant positions are 1-based in the named assembly. pQTL, liver-fat and outcome coefficients are per stated effect allele. Frequencies are 0–1 and P values are probabilities.",
    [block("Lead variants","outputs/c1_stage1_leads.csv"),block("Outcome harmonization","outputs/c1_stage1_harmonization.csv"),
     block("Assay instrument availability","outputs/iv_availability_v2.csv"),block("Lead variant annotation and assay risk","outputs/p7_lead_variant_audit.csv"),
     block("Liver-fat gate instruments and outcome harmonization","outputs/gate_instruments.csv")])
arr(12,"Stage 1 Wald and FinnGen","Complete Stage 1 Wald estimates and FinnGen concordance",P,
    "MR β, SE and CIs are per 1 SD of genetically predicted protein. LV mass is outcome SD. HF β is on the log relative-effect scale for HERMES2 and log-odds for FinnGen. Source FDR and Bonferroni flags are unchanged.",
    [block("117 proteins and both primary outcomes","outputs/mr_main_results.csv"),block("FinnGen concordance and coefficients","outputs/mr_hf_nonUKB.csv"),block("Stage 2 entry","outputs/c1_stage2_entry.csv")])
arr(13,"Detectability and CIs","Detectability, confidence-interval scenarios, and anchor planning estimates",E+" The anchor planning analysis was prespecified.",
    "MDE is per 1 SD protein at α=0.05 and power=0.80. LV mass values are outcome SD. HF log-scale values may be exponentiated, with OR-named fields retained as in the archive. Whole-pool fractions use 117.",
    [block("234 stage-1 effect intervals and categories",A+"a1_effect_ci_117.csv"),block("Observed and standardized MDE","outputs/mde_frozen117_standardized.csv"),
     block("Scenario counts",A+"a1_scenario_counts.csv"),block("MDE empirical cumulative distribution",A+"a1_mde_cumulative.csv"),block("Anchor planning and observed MDEs","outputs/mde_table.csv")])
arr(14,"Proxy and alternate outcome","Proxy coverage, proxy estimates, and alternate HF outcome for HAMP and CP",E,
    "r² is a Pearson dosage correlation squared. β, CI and MDE use the reported LV mass SD or HF log scale per 1 SD protein. LD projection flags distinguish approximated exposure associations.",
    [block("All 27 proxy coverage searches","outputs/proxy_coverage_postfreeze.csv"),block("Seven repaired pairs","outputs/postfreeze_proxy_wald_mde.csv"),block("HAMP and CP in FinnGen R12","outputs/hamp_cp_finngen_r12_alternative_coverage.csv")])
instr_names=[f"work/c2/{g}_instruments.csv" for g in ("agt","apoa2","apoh","c2","hp","itih1","itih3","leap2","lpa","mst1","npw","selenop")]
instr=[{"gene":Path(p).name.split("_")[0].upper(),**r} for p in instr_names for r in read(p)]
arr(15,"Stage 2 MR and instruments","Complete Stage 2 MR, robust results, instrument records, and HP sensitivity",P+" HP is a prespecified assay sensitivity.",
    "β and CI are in outcome SD or HF log scale per protein SD. Per-allele instrument effects are given in bx/by. F and Q are unitless. Integer index identifies the LD matrix order within the assay, model and outcome.",
    [block("Multivariant estimates","outputs/c2_multisnp_results.csv"),block("Robust estimators","outputs/c2_robust_results.csv"),block("HP lead exclusion","outputs/c2_hp_ivw.csv"),
     block("Available instruments by assay","outputs/c2_cis_iv_availability.csv"),block("Assay-specific HF concordance","outputs/c2_finngen_consistency.csv"),
     block("APOH and MST1 strict estimates","outputs/c2_apoh_mst1_strict.csv"),block("Variant-level instrument ledger",instr_names,instr)])
current=read(F+"Fig4/data/coloc_classes_54_relabelled.csv")
frozen=read("outputs/c2_coloc_54_posteriors.csv")
by_key={(r["gene"],r["platform"],r["outcome"]):r for r in current}
def display_class(r):
    a=by_key[r["gene"],r["platform"],r["outcome"]]
    if a["grouping"]=="仅蛋白侧信号":
        return "Protein side only" if a["top_single_hypothesis"]=="H1" else "Weak regional evidence"
    return {"共享":"Shared","不同变异":"Distinct","后验分散":"Indeterminate"}[a["grouping"]]
posteriors=[{**r,"display_class":display_class(r)} for r in frozen]
arr(16,"Cardiac colocalization","All 54 cardiac colocalization tests",P+" The weak-region grouping was added before freeze. The 13/3 display split followed the freeze.",
    "H0–H4 are probabilities (0–1). H0 neither, H1 protein only, H2 outcome only, H3 distinct variants and H4 shared variant. Center is GRCh38 bp. Zeros can reflect numerical underflow.",
    [block("Original posterior rows plus archived display labels",["outputs/c2_coloc_54_posteriors.csv",F+"Fig4/data/coloc_classes_54_relabelled.csv"],posteriors)])
arr(17,"Cardiac prior sensitivity","Five p12 values for APOH and MST1 cardiac colocalization",E,
    "Priors and posterior probabilities use 0–1 units. Effective priors are retained after any software cap. Each row is protein × assay × outcome × shared prior.",
    [block("60 prior and assay combinations",A+"a2_mst1_apoh_p12_sensitivity.csv")])
arr(18,"APOH lipid colocalization","APOH, HF and Pan-UKB lipid pairwise colocalization","Pre-freeze exploratory addition after the APOH signal.",
    "H0–H4 and SNP-level H4 posteriors are probabilities (0–1). Coordinates are GRCh38. N denotes sample or unique matched variant counts as named.",
    [block("Nine lipid comparisons","outputs/apoh_hf_lipid_coloc.csv")])
covpath=C+"hf_instrument_coverage_all.csv"
coverage_fields="gene role platform assay rsid chr38 pos38 ea oa evidence r2 signed_r outcome mapping status outcome_rows_at_position outcome_published_pair_present exact_rsid_at_position rsid_check".split()
coverage=[{k:r[k] for k in coverage_fields} for r in read(covpath)]
arr(19,"Three published HF signals","Coverage of APOH, APOC3 and ITIH4 in two HF datasets",E+" Published estimates included for context.",
    "Published effects are ORs. Project HERMES2 effect ratio follows the RR reporting convention, with source OR column names retained. FinnGen effect ratios are ORs. Per-variant coverage is not effect replication.",
    [block("Reference coverage and published effects",C+"hf_positive_reference_coverage.csv"),
     block("Selected estimates by instrument role",C+"hf_positive_reference_effects.csv"),
     block("7210 variant-outcome coverage records",covpath,coverage),
     block("Fenland variant identity checks",C+"published_fenland_variant_coverage.csv"),block("Published Fenland colocalization models",C+"published_fenland_sd6_coloc.csv")])
precal=read(A+"b4_hf_pipeline_calibration.csv")
after={r["gene"]:r for r in read(B+"dll1_enpep_stage2_calibration.csv")}
cal=[{**r,"final_regional_test_performed":r["gene"] in after,"final_tested_below_recovery_threshold":r["gene"] in after,
      "final_regional_test_not_performed":r["gene"] not in after,"final_coloc_PP_H4":after.get(r["gene"],{}).get("pp_h4",""),
      "final_recovery_status":"Tested, recovery threshold unmet" if r["gene"] in after else "Regional test not performed"} for r in precal]
arr(20,"Out-of-pool HF calibration","Five out-of-pool HF workflow calibration proteins",E,
    "Stage 1 effect and CI are on the HF log scale or exponentiated archived scale. Recovery required Stage 1 direction and nominal significance plus PP.H4 > 0.8.",
    [block("Five-protein summary",[A+"b4_hf_pipeline_calibration.csv",B+"dll1_enpep_stage2_calibration.csv"],cal),
     block("DLL1 and ENPEP final regional follow-up",B+"dll1_enpep_stage2_calibration.csv"),
     *[block(label,B+file) for label,file in (("DLL1 full colocalization","c2_dll1_coloc.csv"),("ENPEP full colocalization","c2_enpep_coloc.csv"),
     ("DLL1 IVW","c2_dll1_ivw.csv"),("ENPEP IVW or Wald","c2_enpep_ivw.csv"),("DLL1 robust estimators","c2_dll1_robust.csv"))]])
arr(21,"Lipid and iron comparators","Biological reference pairs for plasma lipids and serum iron",E,
    "Pan-UKB outcomes are inverse-normal phenotype SD per 1 SD of genetically predicted protein. P is nominal. Dataset coverage and analysis status are separate.",
    [block("Final four lipid pairs and HAMP–iron availability",B+"pan_lipid_reference_results.csv"),block("Initial availability audit",A+"b5_biological_reference_5.csv")])
arr(22,"Tissue expression","Liver and cardiac expression, cell types, ratios, and RNA grades",E,
    "GTEx bulk values are TPM, HPA bulk values nTPM, HPA single-cell values as released (nCPM in archived fields). TPM ratios use the named cardiac tissue denominator.",
    [block("Bulk and cell-type summaries","outputs/t1_tissue_expression_16.csv"),block("Cell-type entries","outputs/t1_celltype_expression_16.csv"),block("GTEx TPM ratios and grades","outputs/t1_tissue_TPM_ratios.csv")])
arr(23,"GTEx liver and ventricle","GTEx liver colocalization and liver–left ventricle direction checks",P+" F1 is a descriptive direction check.",
    "H0–H4 are probabilities (0–1). eQTL effects and SE are per stated allele on source GTEx scales. Left ventricular availability is included for every audited row.",
    [block("18 liver colocalizations","outputs/c2_liver_coloc.csv"),block("GTEx locus audit","outputs/c2_liver_eqtl_audit.csv"),block("F1 same-allele directions","outputs/eqtl_liver_vs_LV.csv")])
arr(24,"Broadaway liver eQTL","Broadaway marginal liver eQTLs, five priors, and three isolated MST1 signals",E,
    "H0–H4 and p12 are on the 0–1 scale. GRCh37 and GRCh38 are identified by field names. APOH ineligible rows and every MST1 conditional result are retained.",
    [block("Marginal eligibility and baseline results","outputs/t2_broadaway_apoh_mst1_coloc.csv"),block("Five prior levels per platform",B+"mst1_t2_p12_sensitivity.csv"),block("Six isolated-signal colocalizations",C+"mst1_isolated_conditional_coloc.csv")])
arr(25,"Observational and genetic","Protein-level observational and genetic estimates and eligibility",E,
    "HR and genetic RR are exponentiated per distinct source-specific SDs. OR-named genetic columns store the original HERMES2 output. Log and ratio columns are differentiated in the dictionary. P values are published Shah Bonferroni values.",
    [block("All 117 proteins and five statistical models",O+"supplement_protein_comparison.csv"),block("Observational aptamer mapping","outputs/protein_mapping.csv"),
     block("Dataset-level coverage","outputs/coverage_summary.csv"),block("Class D counts",O+"category_D_reasons.csv")])
arr(26,"Compatibility transitions","Observational model transitions and strict sensitivity counts",E,
    "Counts are proteins. The identical set of 89 paired proteins is used for cross-model matrices. Pool fractions expressed as 0–1 fractions in source columns.",
    [block("Four transition matrices",O+"sensitivity_transitions.csv"),block("Counts with 89, 117 and associated-model denominators",O+"category_counts.csv")])

def describe(name, context):
    """Return an interpretable dictionary entry without changing source columns."""
    n=name.lower().replace(".","_")
    original = n
    contextual = {
        "analysis_status":("Analysis timing or archival status as recorded.","Label"),
        "gene":("HGNC gene symbol used in the analysis.","Identifier"),
        "ensembl_id":("Ensembl gene identifier.","Identifier"),
        "assay":("Protein assay or probe identifier for the named study release.","Identifier"),
        "platform":("Protein measurement platform or study.","Label"),
        "lead_snp":("Frozen lead SNP from the relevant analysis.","rsID or variant key"),
        "rsid":("dbSNP reference SNP identifier.","Identifier"),
        "finngen_in_hermes_95_ci":("FinnGen point estimate is in the HERMES2 95% CI.","Boolean"),
        "final_regional_test_performed":("Archived regional test exists for this protein.","Boolean"),
        "final_tested_below_recovery_threshold":("Regional result exists and the prespecified recovery rule is unmet.","Boolean"),
        "final_regional_test_not_performed":("No archived regional follow-up test was made.","Boolean"),
        "final_recovery_status":("Outcome of availability and recovery review.","Label"),
        "display_class":("Display grouping transcribed from the frozen-rule assignments and v10 split.","Label"),
        "beta":("Estimated association coefficient for this row.","See worksheet outcome units"),
        "bx":("Exposure association coefficient per named effect allele.","Exposure scale per allele"),
        "sx":("Standard error of the exposure association coefficient.","Same units as bx"),
        "by":("Outcome coefficient aligned to the named exposure allele.","Outcome scale per allele"),
        "sy":("Standard error of the outcome association.","Same units as by"),
        "eaf":("Effect-allele frequency.","Fraction (0–1)"),
        "maf":("Minor-allele frequency.","Fraction (0–1)"),
        "ea":("Effect allele on the specified build/strand.","Base or allele string"),
        "oa":("Other allele on the specified build/strand.","Base or allele string"),
        "q_df":("Degrees of freedom for Cochran's Q.","Count"),
        "q":("Cochran's Q heterogeneity statistic.","Unitless"),
        "phi":("Multiplicative dispersion factor for IVW variance.","Unitless"),
        "power":("Target power for the two-sided MDE calculation.","Probability (0–1)"),
        "alpha":("Two-sided significance level used for detection power.","Probability (0–1)"),
        "k":("Number of retained variants in the reported estimator.","Count"),
        "k_frozen":("Number of selected variants before outcome harmonization.","Count"),
        "index":("Position of the variant in the instrument and LD-matrix order.","Index"),
        "source":("Recorded release, accession, or source identifier.","Text"),
        "reason":("Source reason for missingness, exclusion or eligibility state.","Text"),
        "status":("Analysis, harmonization or availability outcome for the row.","Source status"),
    }
    if n in contextual:
        return contextual[n]
    hypotheses={"0":"Neither trait","1":"First trait only","2":"Second trait only","3":"Distinct causal variants","4":"Shared causal variant"}
    pp=re.fullmatch(r"pp_h([0-4])",n)
    if pp:
        return (f"Posterior for H{pp[1]} ({hypotheses[pp[1]]}) for this pair.", "Probability (0–1)")
    for prefix,model in model_names.items():
        if n.startswith(prefix+"_"):
            suffix=n[len(prefix)+1:]
            defs={"hr":("Reported incident-HF hazard ratio.","HR per cohort-standardized protein SD"),
                  "ci_low":("Lower endpoint of the observational 95% CI.","HR scale"),
                  "ci_high":("Upper endpoint of the observational 95% CI.","HR scale"),
                  "bonferroni_p":("Published Bonferroni-adjusted association P.","Probability (0–1)"),
                  "associated":("Observationally associated under the published adjustment and cutoff.","Boolean"),
                  "source_row":("Physical row in the observational source worksheet.","Index"),
                  "seqid":("Matched observational SomaScan probe ID.","Identifier"),
                  "category":("Primary observed–genetic compatibility category.","Category"),
                  "strict_category":("Compatibility category under the strict benchmark.","Category"),
                  "a_prime":("Nested opposite-direction A′ flag.","Boolean"),
                  "strict_a_prime":("Nested opposite-direction A′ flag under strict rule.","Boolean"),
                  "c_plus":("Nested larger-effect C+ flag.","Boolean"),
                  "log_hr":("Natural logarithm of the reported HR.","Log HR"),
                  "log_ci_low":("Log-scale lower observational 95% CI endpoint.","Log HR"),
                  "log_ci_high":("Log-scale upper observational 95% CI endpoint.","Log HR")}
            if suffix in defs:
                d,u=defs[suffix]
                return (f"{d} {model}.",u)
    label=re.sub(r"_+"," ",original).strip().capitalize()
    if any(k in n for k in ("_rsid","ensembl","seqid","assay","uni_prot","uniprot","_snp","_variant")) and not any(k in n for k in ("n_snp","_snps","_p","_count","_rows","eligible","shared","within")):
        return (label+".", "Identifier or variant key")
    if "neg_log10" in n or "mlog10" in n or "p_x_log10" in n:
        return (label+" as provided in the source.", "−log₁₀(P)")
    if "p12_" in n or "p1_" in n or "p2_" in n:
        return (label+" prior in the colocalization model.", "Probability (0–1)")
    if n.endswith(("_fdr","_p","_pval","_qval")) or n in {"p","pval","fdr"}:
        return (label+" for the specified association or test.", "Probability (0–1)")
    if "pp_h" in n or "pph" in n or "posterior" in n and n.endswith(("_pp","probability")):
        return (label+" for the specified analysis and hypothesis.", "Probability (0–1)")
    if n.endswith("_ntpm") or n.endswith("_tpm") or n.endswith("_ncpm"):
        return (label+" in the named tissue, cell type or source.", n.split("_")[-1].replace("ntpm","nTPM").replace("ncpm","nCPM").replace("tpm","TPM"))
    if "tpm_ratio" in n or n.endswith("_ratio"):
        return (label+" using the numerator and denominator in the field name.", "Ratio")
    if n.startswith("n_") or n in {"n","count","rank"} or n.endswith(("_n","_count","_rows","_snps","_denominator","_cases","_k")):
        return (label+" for the population or variant set specified in the field.", "Count or rank")
    if "grch" in n and any(x in n for x in ("center","pos","start","end")) or n.startswith(("pos","radius")):
        return (label+" in the specified genome assembly.", "Base pairs")
    if n.endswith(("_se","_beta","_b","_ci_low","_ci_high")) or n in {"se","ci_low","ci_high","intercept"} or "mde" in n:
        return (label+" for the named stage, phenotype or model.", "See worksheet outcome units")
    if "frequency" in n or "_eaf" in n or "_maf" in n or "fraction" in n or n.startswith("cdf"):
        return (label+" for the indicated set.", "Fraction (0–1)")
    if n.endswith("_or") or n.endswith(("_or_low","_or_high")) or n in {"or","or_low","or_high"}:
        return (label+" on the archived exponentiated scale.", "Effect ratio")
    if n.startswith("r2") or n.endswith("_r2"):
        return (label+" for linkage disequilibrium or explained variance as named.", "Fraction (0–1)")
    if n.endswith("_f") or n in {"f","first_stage_f"}:
        return (label+" instrument strength statistic.", "Unitless")
    return (label+" as recorded for the indicated unit of observation.", "Source label or flag")

# Export flat source blocks and translations of machine labels only where displayed.
id_words=re.compile(r"(gene|seqid|assay|snp|rsid|allele|version|identifier|accession|signal|id$|sha256|md5|chrom|^chr|field$)",re.I)
num_words=re.compile(r"(^n_|_n$|pvalue|pval|pp_h|z_|power|frac|rank|pct|beta|^bx$|^by$|^sx$|^sy$|^k$|^f$|pos|window|_ci_|^se$|_se$|^index$|count|mde|threshold|^or$|^rr$|_or$|_or_|^q$|p12|p1_effective|p2_effective|sample_size|radius|_p$|_fdr$)",re.I)
numeric=re.compile(r"^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?\d+)?$")
status_text={"冻结后补充":"Post-freeze exploratory","不同变异":"Distinct variants","后验未定":"Indeterminate","后验分散":"Indeterminate","共享":"Shared","仅蛋白侧信号":"Protein side only","数据不可用,不做":"Data unavailable, not analyzed","未找回":"Recovery threshold unmet"}
def shape(panel):
    rows=panel.pop("rows")
    headers=list(rows[0])
    units=[]; values=[]
    for k in headers:
        present=[r.get(k,"") for r in rows if r.get(k,"") not in ("","NA","NaN")]
        allow_numeric=all(numeric.fullmatch(str(v)) for v in present) and present and (not id_words.search(k) or num_words.search(k))
        decimals = any("." in str(v) or "e" in str(v).lower() for v in present) if allow_numeric else False
        units.append("float" if decimals else "int" if allow_numeric else "text")
    for r in rows:
        line=[]
        for k,kind in zip(headers,units):
            v=r.get(k,"")
            if v is None or v=="" or v in ("NA","NaN"):
                line.append(None)
            elif kind=="int":
                line.append(int(v))
            elif kind=="float":
                line.append(float(v))
            elif v in ("TRUE","True","FALSE","False") and not id_words.search(k):
                line.append(v.upper()=="TRUE")
            else:
                line.append(status_text.get(v,v))
        values.append(line)
    panel.update(headers=headers, types=units, values=values)


dictionary=[]
for sheet in DATA:
    for panel in sheet["blocks"]:
        shape(panel)
        for key in panel["headers"]:
            definition,unit=describe(key,sheet["name"])
            dictionary.append([sheet["id"],panel["title"],key,definition,unit])

for _,_,p in SOURCES:
    assert (ROOT/p).is_file(),p
body="# Supplemental Tables for the PDF\n\nTables S1–S9 follow their first citations in the main manuscript. Tables S10–S26 are in Supplemental Data.xlsx. Each table is linked to the underlying archive. Final page references will be added at layout.\n\n"
(DEST/"supplemental_tables.md").write_text(body+"\n".join(SUMMARY),encoding="utf-8")
(SCRATCH/"workbook-input.json").write_text(json.dumps({"sheets":DATA,"dictionary":dictionary,"blueprint":BLUEPRINT},ensure_ascii=False),encoding="utf-8")
archive=DEST/"archive"
with (archive/"source_file_index.csv").open("w",encoding="utf-8-sig",newline="") as f:
    writer=csv.writer(f)
    writer.writerow(["Table","Panel","Project-relative path","SHA-256","Access and purpose"])
    for key,panel,p in SOURCES:
        with (ROOT/p).open("rb") as f: h=hashlib.file_digest(f,"sha256").hexdigest()
        writer.writerow([key,panel,p,h,"Local source and archived output. Confirm source redistribution terms before release."])
print(f"Prepared {len(SUMMARY)} summary tables and {len(DATA)} detailed tables with {len(dictionary)} panel-field definitions.")

