"""Render the advisor report from the archived fit-level summaries and PNGs. Standard library only."""
import base64
import csv
import html
import math
import re
import sys
from pathlib import Path

study = Path(sys.argv[1]).resolve()
output = Path(sys.argv[2]).resolve()
prefix = "synthetic_simulation/"
def read(rel):
    with (study / rel).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))
rows = read("tables/fit_summary.csv")
groups = read("tables/matched_components.csv")
mcmc = read("tables/mcmc_two_chain.csv")
timing = read("tables/timing.csv")
contrasts = read("tables/vs_main.csv")
design = read("design/conditions.csv")
gate = read("rs/gate_prior_tbl.csv")
path = ["B12","B20","B40","B60","B100","B120","B240"]
main = {(x["condition"],x["model"]):x for x in rows if x["variant"]=="main"}
def picked(ids, variants=None, methods=("Native","RS")):
    return [x for id_ in ids for v in (variants or ["main"]) for m in methods for x in rows
            if (x["condition"],x["model"],x["variant"])==(id_,m,v)]
def fval(value,d=3):
    try:
        f=float(value)
        return f"{f:.{d}f}" if math.isfinite(f) else "—"
    except (TypeError,ValueError):
        return value or "—"
def val(id_,m,k,d=3):
    return fval(main[id_,m][k],d)
def esc(x): return html.escape(str(x))
def filelink(rel,title):
    return f'<a href="{prefix}{esc(rel)}">{esc(title)}</a>'
parts=[]
def raw(x): parts.append(x)
def p(s): raw(f"<p>{s}</p>")
def h(s): raw(f"<h3>{esc(s)}</h3>")
def section(n,name):
    raw(f'<section id="s{n}"><span class="eyebrow">Section {n}</span><h2>{esc(name)}</h2>')
def end(): raw("</section>")
def figure(rel,caption):
    file=study/rel
    data=base64.b64encode(file.read_bytes()).decode()
    raw(f'<figure><img src="data:image/png;base64,{data}" alt="{esc(caption)}" loading="lazy"><figcaption>{esc(caption)}</figcaption></figure>')
def table(values, cols, title=None):
    if not values: raise ValueError(f"Empty table: {title}")
    if title: raw(f'<p class="tabletitle">{esc(title)}</p>')
    raw('<div class="scroll"><table><thead><tr>'+''.join(f'<th>{esc(label)}</th>' for _,label,*_ in cols)+'</tr></thead><tbody>')
    for x in values:
        cells=[]
        for key,_,*digits in cols:
            v=x.get(key,""); v=fval(v,digits[0]) if digits else (v if v not in ("","NA",None) else "—")
            cells.append("<td>"+esc(v)+"</td>")
        raw("<tr>"+"".join(cells)+"</tr>")
    raw("</tbody></table></div>")
def fold(title):
    raw(f"<details><summary>{esc(title)}</summary>")
def unfold(): raw("</details>")
def note(key): p(observations[key])
def references(*pairs): p(" · ".join(filelink(*pair) for pair in pairs))
css = """
:root{--ink:#172b31;--accent:#096660;--paper:#fff;--line:#cedbd5;--soft:#eff6f1}*{box-sizing:border-box}body{margin:0;background:#f3f5f1;color:var(--ink);font:16px/1.55 'Segoe UI',Arial,sans-serif}header{padding:3rem max(5vw,calc((100vw - 1140px)/2)) 2.2rem;background:#123f40;color:white}header h1{font-family:Georgia,serif;font-weight:500;font-size:clamp(2.3rem,5vw,4rem);line-height:1.05;max-width:960px;margin:.7rem 0 1rem}header p{max-width:850px;color:#d9e8df}.eyebrow{font-size:.77rem;font-weight:700;letter-spacing:.13em;text-transform:uppercase;color:#39665d}header .eyebrow{color:#bbdcd0}main, nav{max-width:1180px;margin:auto}main{padding:1rem 1.8rem 3rem;background:var(--paper)}nav{padding:1.05rem 1.8rem;background:#e4eee8;display:flex;flex-wrap:wrap;gap:.25rem 1.15rem;font-size:.86rem}section{padding:2rem 0 .7rem;border-top:1px solid var(--line);scroll-margin-top:1rem}a{color:#075c59;text-decoration-thickness:1px;text-underline-offset:3px}h2,h3{color:#214948;font-family:Georgia,serif}h2{font-weight:500;font-size:2rem;margin:0 0 .65rem}h3{font-size:1.25rem;margin:1.6rem 0 .45rem}p{max-width:98ch;margin:.5rem 0 1rem}.lead{border-left:4px solid #499783;background:var(--soft);padding:1.1rem 1.4rem;margin:1.15rem 0 1.65rem}.lead p:last-child{margin-bottom:.2rem}figure{margin:1.3rem 0 1.55rem;max-width:1050px}figure img{display:block;max-width:100%;height:auto;max-height:960px}figcaption{max-width:100ch;color:#405e60;font-size:.88rem;margin-top:.4rem}.scroll{max-width:100%;overflow:auto;margin:.65rem 0 1.05rem}table{border-collapse:collapse;font-size:.86rem;line-height:1.3;font-variant-numeric:tabular-nums;width:max-content;min-width:55%}th,td{padding:.45rem .63rem;border-bottom:1px solid #dde5df;text-align:right;vertical-align:top;white-space:nowrap}td:first-child,th:first-child{text-align:left}th{color:#194744;background:#e8f1ec;font-weight:650;white-space:normal}tbody tr:nth-child(even){background:#f7f9f6}.tabletitle{font-weight:650;margin:1rem 0 .25rem}summary{cursor:pointer;color:var(--accent);font-weight:600}details{padding:.8rem .95rem;margin:.8rem 0;background:#f6f9f6;border:1px solid var(--line)}code{font-size:.88em}footer{padding:1.5rem 0;color:#506766;font-size:.86rem}@media(max-width:650px){main,nav{padding-left:1rem;padding-right:1rem}header{padding:1.8rem 1rem}table{min-width:100%}}@media print{body{background:white}main{padding:0}nav{display:none}figure,table{break-inside:avoid}header{background:white;color:#143637;padding:1rem 0}header p,header .eyebrow{color:#36585a}section{break-before:auto}.scroll{overflow:visible}details{display:block}}
"""
import json
observations=json.loads((study/"report"/"observations.json").read_text(encoding="utf-8-sig"))
figures=json.loads((study/"report"/"figure_index.json").read_text(encoding="utf-8-sig"))
def plot(key,cap): figure(figures[key],cap)
sections=["Simulation design","Core Candidate B","Why sparsity","Support geometry and difficulty","Prior sensitivity","Computational and inferential diagnostics","Composite difficult condition"]
cid=("condition","Condition"); mod=("model","Method"); variant=("variant","Fit"); A=("train_ARI","Train ARI",3); ta=("test_ARI","Test ARI",3); score=("test_logpred_mean","Test log score / obs.",2); G=("G_reported","G"); q=("q","Matched q"); F=("F1","Support F1",3); cf=("full_cov_error","Full covariance error",3); sc=("signal_cov_error","Signal block error",3); ne=("nuisance_energy","Null energy share",3)
raw('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>RS-IMIFA Synthetic Simulation and Diagnostic Report</title><style>'+css+'</style></head><body>')
raw('<header><span class="eyebrow">Research discussion · 10 December 2026</span><h1>RS-IMIFA Synthetic Simulation and Diagnostic Report</h1><p>Cluster-specific loading-row selection in covariance-driven mixtures. One observed data realization per condition, with a common held-out design.</p></header>')
raw('<nav aria-label="Sections">'+''.join(f'<a href="#s{i}">{i}. {esc(v)}</a>' for i,v in enumerate(sections,1))+'</nav><main>')
raw('<div class="lead">');note("takeaway");note("limitation");raw("</div>")
section(1,sections[0])
p("Given class g, X is Gaussian with zero mean and covariance Σ<sub>g</sub> = Λ<sub>g</sub>Λ<sub>g</sub>ᵀ + diag(ψ<sub>g</sub>). All three calibrated designs have six active rows per class, each with norm 4. The two nonzero factor eigenvalues are 48 and 48, the total factor energy is 96, and each residual variance is 1. Differences in covariance supply the clustering information.")
figure("design/truth_support_ABC.png","The three calibrated support designs. A shares all six rows, B combines shared and class-specific rows, and C uses disjoint rows. Their original widths are 6, 12 and 18.")
p("B is primary because its common V1–V3 and its private triplets V4–V6, V7–V9 and V10–V12 test both forms of recovery within the same fit. A has no negative support cells. C has no common rows. Comparing A, B and C also changes p and the loading directions.")
figure("design/truth_B_loadings.png","Candidate B generating loadings. Axes use the generator’s factor orientation. Fitted loading recovery below uses the rotation-invariant Gram matrix.")
figure("design/truth_B_covariance.png","Candidate B generating covariances on a common color scale. Conditional means are zero in all groups.")
p("The data seed is 3101 and the split seed is 81703. Each condition has 150 observations stratified 80/20 within each true class. Training/test counts are 40/10 per balanced class, 60/40/20 and 15/10/5 under moderate imbalance, and 80/32/8 and 20/8/2 under severe imbalance. Fitters receive unlabeled training measurements in the generating units. Test membership and true support enter only the evaluation. The historical arrays at p = 12, 20, 60 and 240 match the current X, labels, loadings and covariances exactly. Their historical fits used a different training set.")
p("Native uses the original IMIFA 2.2.0 package with method IMIFA, hierarchical clustering and initial G = 5. Its starting factor limit is min(⌈log p⌉, ⌈log 120⌉), giving 3/3/4/5/5/5/5 along the seven primary dimensions. RS uses projected hierarchical clustering, pooled spectral initialization and working K = 8 (5 at p = 6). Both fit a learned Pitman–Yor mixture with initial strength .5, initial discount .1, a Beta(1,1) discount prior and maximum 80 components. Both strength hyperparameter settings are shape 2 and rate 4. With positive discount d the native prior applies the gamma density to α+d (α > −d); RS applies it to positive α. Each chain uses 1,200 iterations, discards 400, and retains 200 draws after thinning by four. Primary fit seed is 700. Each model uses its own priors and initialization.")
p("The neuronized gate gives each cluster a probability that an entire loading row is active. Within active rows the multiplicative gamma process (MGP) regularizes factor columns. The same fitted covariance can change through row activity, column shrinkage or uniqueness. Comparisons of the two full methods therefore cannot attribute all differences to the gate alone.")
references(("design/conditions.csv","Condition registry"),("design/split_manifest.csv","Sample-level splits"),("design/B_nested_prefix.csv","Nested-prefix checks"),("design/true_energy_and_rank.csv","Truth, energy and rank"),("design/oracle_by_split.csv","Known-parameter oracle"))
end()
section(2,sections[1]);note("baseline")
table(picked(["B12"]),[mod,G,("sizes","Training cluster sizes"),q,A,ta,score,cf])
plot("contingency","Clean B. Each cell counts training observations. Rows index true groups, columns index the fitted groups. Partition scores are invariant to their numbering.")
p("For support and covariance, we maximize total overlap in a one-to-one assignment using training memberships. Unrepresented true groups receive zero support predictions. Primary support F1 also counts selected rows in additional occupied groups as false positives. The matched-grid F1 excludes those extra groups. Calibration averages equally over the p × 3 true-group cells, with missing groups assigned PIP zero. Full denominators, estimated overlap and per-group scores accompany the report.")
table(picked(["B12"],methods=["RS"]),[mod,F,("TPR","TPR",3),("FPR","FPR",3),("Brier","Brier",4),("relative_Brier","Relative Brier",4),("AUROC","AUROC",3),("AUPRC","Average precision",3),("common_F1","Common F1",3),("private_F1","Private F1",3)])
p("Calls use PIP ≥ .5 throughout. Relative Brier divides the observed error by π(1−π), the Brier score for predicting the true global prevalence in all cells. Average precision is computed at distinct score thresholds with ties grouped. AUROC and average precision are omitted when only one truth class of support cells is present. Native IMIFA has continuous loading shrinkage and no posterior inclusion indicator. Its selection and calibration entries are undefined. The matched B PIPs appear together with A and C in Section 4.")
p("The held-out score is the log posterior predictive density per observation in nats, conditioning on draws with the modal occupied G. Within each retained draw the occupied mixture weights are renormalized, and densities are averaged over draws before taking logs. Held-out classification maximizes the corresponding posterior predictive component mass. For components, the RS posterior uses its modal-G Dahl reference and native uses the package MAP reference. The full-dimensional log score is comparable between methods within the same condition.")
references(("tables/train_contingency.csv","All contingencies"),("tables/heldout_scores.csv","Per-observation predictions"),("tables/pip_cells.csv","Matched PIPs"),("tables/matched_components.csv","Component matches and errors"))
end()
section(3,sections[2])
p("Each step appends independent standard-normal columns with zero loading and mean in every true group. Earlier columns, row order, labels and split remain identical. At the true parameters those columns contribute exactly zero to every pairwise log likelihood ratio. The oracle train and test ARIs are 1 at every width.")
plot("why_ari","Training partition recovery along the nested path. Points are observed fits on a shared realization. Connecting lines identify the method.")
plot("why_f1","Cluster-specific support recovery along the same path. The fitted groups and their selected rows both enter the primary F1.")
plot("why_energy","Share of fitted factor energy on the appended global-null rows. At p = 12 the null set is empty and its share is zero by construction.")
note("why");note("mechanism")
table(picked(path),[cid,mod,G,("sizes","Training sizes"),A,ta,("test_groups","Test groups"),score,F,("matched_grid_F1","Matched F1",3),ne])
p("Three equally good overlap matches at B120 give RS F1 between .605 and .791, and signal-block error between .552 and .972. Main tables use a deterministic fitted-label tie break independent of parameter estimates. Maximal overlap divided by training size measures assignment agreement; covariance coverage instead measures the weight of true groups with any positive-overlap match.")
references(("tables/match_ties.csv","All equally good training-overlap matches"))
fold("Covariance by block, all seven dimensions")
table(picked(path),[cid,mod,cf,sc,("cross_scaled","S–U scaled",3),("cross_RMS","S–U RMS",3),("null_cov_error","U–U relative",3),("coverage","Truth mass matched",2),("common_gram_error","Loading Gram error",3)])
p("S is the union of truly active rows and U the globally null rows. S–S, U–U and full errors are relative Frobenius errors, averaged across matched classes with true class weights. A missing match is excluded from this covariance average and reported as lost coverage. The true S–U block is identically zero, so relative error would divide by zero. We give RMS and ||error||<sub>F</sub> / √(||Σ*<sub>SS</sub>||<sub>F</sub> ||Σ*<sub>UU</sub>||<sub>F</sub>). An empty block is undefined.")
unfold()
p("The null-energy share sums fitted posterior mean loading-row squared norms over U, divides by total loading energy and weights fitted components by reported training occupancy before taking the ratio. The class-inactive energy share in the downloadable table also covers rows active exclusively in other classes. The fitted Gram error uses E[ΛΛᵀ] and does not require aligning factor axes.")
end()

section(4,sections[3]);h("Shared, partially overlapping and disjoint support")
plot("pip","Matched RS posterior inclusion probabilities. The known support is shown for comparison. PIP = 0.5 is the common decision threshold.")
plot("geo","Common and private support recovery. A class-inactive row can be active in a different group. Absent truth categories are undefined.")
table(picked(["A","B12","C"]),[cid,mod,G,A,ta,F,("common_F1","Common F1",3),("private_F1","Private F1",3),("FPR","Inactive-cell FPR",3),("null_FPR","Global-null FPR",3)])
p("Common-row recovery compares the true shared set to the intersection of the three matched estimated sets. Private recovery requires activity in exactly one matched class and in the correct class. A, B12 and C have no globally null rows, so global-null FPR is undefined in all three. At p > 12 the appended rows supply a genuine negative control.")
h("Changing one difficulty factor at a time");note("difficulty")
plot("private","Private energy and residual variance each change on their own. The residual-noise axis reports true signal variance fraction tr(ΛΛᵀ) / tr(Σ).")
plot("imb","Changing population sizes. Smallest-class ARI is the binary adjusted Rand index for that true class against its training-matched fitted class. An unrepresented class receives zero.")
plot("q","Fitted factor counts by true class. Heterogeneous ground truth is 1/2/3; total loading energy remains 96 in each class.")
plot("energy","Fitted loading energy across the one-factor changes. At p = 12 global-null energy is exactly zero by design. Class-inactive rows and private rows still distinguish where fitted variance goes.")
p("The six active variables admit 21 distinct covariance entries. For q = 1, 2, 3 the Jacobian at the heterogeneous truth has rank 12, 17, 21, matching the free parameters after factor rotations. The q = 3 class uses every degree of freedom. Its positive factor eigenvalues are 35.18, 34.92 and 25.90. Local identifiability here leaves substantial finite-sample uncertainty.")
ids=["B12","private075","private050","private025","snr2","snr4","imb75","imb100","hetero"]
fold("All single-axis fits, including held-out prediction and loading energy")
table(picked(ids),[cid,mod,("signal_fraction","True signal fraction",3),G,A,ta,score,F,("private_F1","Private F1",3),("private_energy","Fitted private energy",2),("inactive_energy_fraction","Class-inactive share",3),ne,sc,q])
unfold()
table([x for x in groups if x["condition"] in ["imb75","imb100","hetero"] and x["variant"]=="main"],[cid,mod,("truth_g","True group"),("train_n","True n"),("matched_n","Fitted n"),("overlap","Overlap"),("group_binary_ARI","Group vs rest ARI",3),F,("truth_q","True q"),("qhat","Fitted q"),("rank95","95% Gram rank"),("participation_rank","Participation rank",2)],"Which groups survive imbalance and unequal rank?")
p("The reported native q is the modal aligned package factor count. RS reports the modal per-draw effective dimension. The method takes squared singular values of uniqueness-whitened loadings above 1.5 and retains enough for 99% of their sum. Native frequently reached its starting/storage factor bound. On B12, B60 and B240, 99.5%, 62.0% and 80.8% of aligned modal-G component draws equaled it, and the package reported its factor-bound warning. The native q summaries are sensitive to that configuration. The 95% Gram rank counts the eigenvalues needed for 95% of fitted common variance. The participation rank is (Σλ)² / Σλ². These spectral summaries use the posterior mean Gram matrix, whose rank can exceed a single draw’s rank.")
end()
section(5,sections[4])
p("All prior contrasts use clean B12, the original fit seed and fixed model settings apart from the named prior. The interpretation follows the prior-to-posterior comparison in the project’s haoyu_paper analysis: express a prior in terms of a scientific quantity, then inspect where the data move it.")
p("For independent A ∼ N(0,1) and T ∼ N(m,s²), an active row has A > T. Its marginal prior probability is Φ(−m / √(1+s²)). With shared random T, activity indicators within one group are dependent marginally. The archived finite-p prior integrates over T. The plotted posterior fraction averages component mean PIPs with reported training occupancy weights.")
plot("gate","Expected prior active fraction and fitted posterior active fraction at B12. All three fits use the same data and PIP cutoff.")
note("prior")
plot("prior","MGP shrinkage and uniqueness dispersion at B12. Panel labels show the scientific scale of each prior contrast.")
priors=["gate_sparse","main","gate_dense","mgp_weak","mgp_strong","psi_diffuse","psi_concentrated"]
table(picked(["B12"],priors,["RS"]),[variant,G,A,F,("Brier","Brier",4),("relative_Brier","Relative Brier",4),("AUPRC","Average precision",3),cf,("common_gram_error","Loading Gram error",3),q,("posterior_fraction","Posterior active fraction",3)])
p("For later MGP columns the weaker/default/stronger shape is 2.1/3.1/4.1 at rate 1. The expected next/current slab variance ratio is .490/.390/.305. The diffuse/default/concentrated uniqueness hierarchies all have marginal mean 1; their standard deviations are .500/.289/.199. These change column and residual shrinkage in separate fits. The learned PYP and mean prior are held fixed.")
references(("rs/gate_prior_active_fraction_distribution.csv","Prior-only distribution"),("rs/mgp_prior_tbl.csv","MGP prior scale"),("rs/uniqueness_prior_tbl.csv","Uniqueness quantiles"))
end()
section(6,sections[5]);h("Working factor capacity")
note("capacity");plot("k","The four tested working capacities on the clean and moderate-dimensional data. Effective dimensions and extra groups can differ at the same K.")
table(picked(["B12","B60"],["K2","K4","K6","main"],["RS"]),[cid,variant,G,q,("rank95","95% Gram ranks"),A,F,sc]);p("In the K table main denotes K = 8. Three groups and two factors per group generated both data sets.")
h("Starting partitions");note("init")
initids=["B12","B60","B120","B240","composite"]
initrows=[dict(x) for x in picked(initids,["main","init_hc"],["RS"])]
cmap={(x["condition"],x["model"],x["variant"]):x for x in contrasts}
for x in initrows:
    x.update(cmap.get((x["condition"],x["model"],x["variant"]),{}))
table(initrows,[cid,variant,("init_ARI","Initial vs truth",3),A,("init_final_ARI","Initial vs final",3),G,("final_partition_ARI","Final vs primary",3),("PSM_RMS","PSM RMS",3),("support_Jaccard","Support Jaccard",3),score])
p("Stage 1 changes only the projection before hierarchical clustering, with the same fit seed. PSM RMS measures root mean squared differences over distinct training pairs. The displayed support Jaccard compares truth-matched support cells. Extra groups are included in a separate partition-aligned Jaccard in the archived comparison.")
starts=[x for x in rows if x["variant"].startswith("start_")]
if starts:
    plot("init","Initial to final partition recovery for the selected case. Labels and truth are used for evaluation after blind fitting.")
    plot("agreement","Pairwise adjusted Rand agreement among the final partitions obtained for this case.")
    plot("initpsm","Co-clustering probabilities for the alternative starts in the selected case, in a common ordering.")
    table(picked([starts[0]["condition"]],["main","init_hc","chain2","start_kmeans","start_mclust"],["RS"]),[variant,("seed","Fit seed"),("init_ARI","Initial ARI",3),A,ta,G,F,score])
    p("The k-means and mclust starts reached train ARI .528 and .497, test ARI .554 for both, and mutual final ARI .76. The mclust start had a slightly higher held-out log density than the prespecified primary chain while its partition ARI was lower. These runs give evidence for different accessible partitions; their frequencies do not estimate posterior mode probabilities.")
    p("The two follow-up starts change the initialization method and RNG seed together. The fixed-seed comparison above isolates the change in procedure; the follow-up assesses the spread across attainable partitions. The test sample was scored after fitting and was not used to choose the case or chain.")
references(("rs/initialization_comparison.csv","Initialization comparisons including unmatched supports"),("tables/vs_main.csv","All contrasts to primary"),("rs/b240_multistart_pairwise.csv","All ten B240 starting-pair comparisons"))
h("Posterior traces, effective sample size and co-clustering")
note("mixing")
p("The two diagnostic chains per representative condition share data and start procedure and have independent fit seeds 700 and 1700. R-hat is rank-normalized, split and folded; bulk and tail ESS use the posterior R package. Rows marked constant have no variance for an estimable ESS or R-hat. Different fixed values in different chains indicate disagreement with undefined within-chain scaling. Native has no structural row-gate quantities. Native’s stored training log diagnostic and the RS complete-allocation log diagnostic each describe their own chain. Their numerical levels have different meanings. A chain pair with only one varying occupied-G series is flagged. Its prefix R-hat can be infinite, and its tail ESS can be undefined even when a pooled bulk ESS is finite.")
for id_ in ("B12","B60","B240"):
    fold(f"Trace panel for p = {id_[1:]}, all seven quantities")
    figure(f"figures/trace_{id_}.png",f"{id_}. Solid and dashed lines show separate fit seeds. Draw indices count thinned post-warmup draws.")
    unfold()
diag_summary=[]
for id_ in ("B12","B60","B240"):
    for method in ("Native","RS"):
        sub=[x for x in mcmc if x["condition"]==id_ and x["model"]==method]
        finite=[x for x in sub if x["Rhat"] and math.isfinite(float(x["Rhat"]))]
        worst=max(finite,key=lambda x:float(x["Rhat"])) if finite else {}
        diag_summary.append(dict(condition=id_,model=method,Rhat=worst.get("Rhat"),quantity=worst.get("quantity"),
            const=", ".join(x["quantity"] for x in sub if "constant" in x["status"]) or "none",
            ess=min((float(x["ESS_bulk"]) for x in sub if x["ESS_bulk"]),default=None)))
table(diag_summary,[cid,mod,("Rhat","Largest finite R-hat",3),("quantity","Quantity"),("ess","Lowest finite bulk ESS",1),("const","Constant diagnostics")])
fold("R-hat, bulk/tail ESS and sampling seconds per effective draw for each quantity")
table(mcmc,[cid,mod,("quantity","Quantity"),("status","Status"),("Rhat","R-hat",3),("ESS_bulk","Bulk ESS",1),("ESS_tail","Tail ESS",1),("sec_bulk","Seconds / bulk ESS",3),("sec_tail","Seconds / tail ESS",3)])
unfold()
figure("figures/ess_growth.png","Bulk ESS over prefixes of the same two chains. The horizontal axis totals retained draws across chains. Undefined ESS for constant series is omitted.")
figure("figures/psm.png","Truth, native and RS primary-chain posterior similarity matrices, computed over all retained allocations at every G. The same training order, grouped by true class, is used across panels. No true labels enter fitting.")
note("essgrowth")
references(("tables/mcmc_two_chain.csv","Two-chain diagnostics and seconds/ESS"),("tables/mcmc_single.csv","Per-fit ESS"),("tables/ess_prefix.csv","Bulk and tail ESS by prefix"))
h("Computation on this machine")
plot("time","Elapsed time per primary fit, separated into initialization, burn-in, sampling and posterior processing. Concurrent local jobs affect wall time.")
plot("mem","Peak process resident working set in MiB. Each fit was measured in its own R process, including storage and postprocessing.")
sub=[x for id_ in path for m in ("Native","RS") for x in timing if (x["condition"],x["model"],x["variant"])==(id_,m,"main")]
table(sub,[cid,mod,("init","Init s",1),("burn","Burn-in s",1),("sampling","Sampling s",1),("post","Post s",1),("total","Total s",1),("peak_mb","Peak MiB",1)])
p("Seconds per effective draw uses measured sampling time divided by ESS. For a pair of diagnostic chains the numerator sums their sampling times, irrespective of overlap on the clock. Setup and posterior calculations remain in the elapsed-time table. The native sampling interval includes its return-object packaging. Absolute times and memory describe this implementation, saved outputs and machine load.")
end()
section(7,sections[6]);note("composite")
plot("composite","Composite endpoint. Partition recovery, support F1, fitted occupancy and covariance diagnostics are shown for the same training data.")
table(picked(["composite"]),[mod,G,("sizes","Training sizes"),A,ta,("test_groups","Test groups"),score,F,("matched_grid_F1","Matched F1",3),("private_F1","Private F1",3),sc,ne])
p("This endpoint has p = 240, private energy multiplier .5, residual variance 2, true sizes 75/50/25 and true q = 1/2/3. The common covariance contributes 72 units of variance per group; its full-dimensional variance fraction is 72/(72+480) = .130. A known-parameter oracle still distinguishes the groups on this realization. A single composite contrast cannot separate interactions among these changes.")
p("Four equally good training-overlap matches give composite RS support F1 from .394 to .455 and relative signal-block covariance error from .869 to 1.099. The exact component-level claims depend on this ambiguity. The test collapse and overall null-energy fraction are invariant to component names.")
note("discussion")
h("Evidence and reproduction")
p(f"The archive contains {len(design)} data conditions, {len(rows)} fits, observation-level predictions, matched component summaries, all training contingency tables and run-specific diagnostics. The core model source used for these results is repository commit <code>b324cc07cdcbbbdb4a498ddc2a2eaca8cd8e1ea0</code>. The independent native implementation is CRAN IMIFA 2.2.0. The report figures and tables remain visible in this HTML when opened on its own; the archive links work alongside the original evidence directory.")
references(("README.md","Reproduction and field definitions"),("tables/fit_summary.csv","Fit-level results"),("tables/matched_components.csv","By-component estimates"),("tables/timing.csv","Timing and memory"),("native/native_checks.csv","Native fit checks"),("tables/archive_checks.csv","Cross-model archive checks"),("design/README.md","DGP construction"))
end()
raw('<footer>Single-realization diagnostic evidence · IMFA research repository · 10 December 2026</footer></main></body></html>')
output.write_text("\n".join(parts),encoding="utf-8")
print(f"{output.name}: {len(rows)} fits, {len(design)} conditions, {len(re.findall('<img ', ''.join(parts)))} embedded figures")


