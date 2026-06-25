"""Regenerate Figure 5 and Supplementary Table 2 of the manuscript.

Usage:  python reproduce.py
Outputs (written to ./output/):
    figure5.png                 - panels (a) phi1(t) and (b) lifetime risk bars
    supplementary_table_2.csv   - lifetime malignant-transformation probability
    shapley.txt                 - mixture apportionment summary
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qeaon_model as m

OUT = "output"; os.makedirs(OUT, exist_ok=True)

# ---------- Supplementary Table 2 ----------
rows = []
for scen in m.SCENARIOS:
    st = m.lifetime_risk(scen, "static") * 100
    ea = m.lifetime_risk(scen, "eaon") * 100
    rows.append((scen, st, ea))
with open(os.path.join(OUT, "supplementary_table_2.csv"), "w") as f:
    f.write("scenario,static_AOP_AON_percent,q_eAON_percent\n")
    for scen, st, ea in rows:
        f.write(f"{scen},{st:.1f},{ea:.1f}\n")
print("Supplementary Table 2 - lifetime malignant-transformation probability")
print(f"{'scenario':<10}{'static':>10}{'q-eAON':>10}")
for scen, st, ea in rows:
    print(f"{scen:<10}{st:>9.1f}%{ea:>9.1f}%")

# ---------- Shapley apportionment ----------
sh = m.shapley_mixture()
with open(os.path.join(OUT, "shapley.txt"), "w") as f:
    f.write("Mixture (I+P) Shapley apportionment of risk above background\n")
    f.write(f"background risk        : {sh['background']*100:.2f}%\n")
    f.write(f"mixture total risk     : {sh['mixture_total']*100:.2f}%\n")
    f.write(f"phi_I (initiator)      : {sh['phi_I']*100:.2f}%\n")
    f.write(f"phi_P (promoter)       : {sh['phi_P']*100:.2f}%\n")
    f.write(f"promoter share         : {sh['promoter_share']*100:.1f}%\n")
print(f"\nShapley: promoter is assigned {sh['promoter_share']*100:.0f}% of the joint risk above background.")

# ---------- Figure 5 ----------
ages = np.linspace(0, m.TAU, 400)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2)); fig.subplots_adjust(wspace=0.28)
colors = {"baseline": "#7f8c8d", "I": "#2c7fb8", "P": "#d95f0e", "I+P": "#b30000"}
for scen in ["baseline", "I", "P", "I+P"]:
    ax1.plot(ages, m.phi_trajectory(scen, "eaon", ages), lw=2,
             color=colors[scen], label=scen)
ax1.axvspan(*m.WINDOW, color="grey", alpha=0.08)
ax1.set_xlabel("age (years)"); ax1.set_ylabel(r"initiated-clone field $\varphi_1(t)$")
ax1.set_title("(a) Selectable field, q-eAON", fontsize=10, loc="left")
ax1.legend(fontsize=8, frameon=False)

x = np.arange(len(m.SCENARIOS)); w = 0.38
ax2.bar(x - w/2, [r[1] for r in rows], w, label="static AOP/AON", color="#9ecae1")
ax2.bar(x + w/2, [r[2] for r in rows], w, label="q-eAON", color="#b30000")
ax2.set_xticks(x); ax2.set_xticklabels(m.SCENARIOS, fontsize=8, rotation=20, ha="right")
ax2.set_ylabel("lifetime risk to age 70 (%)")
ax2.set_title("(b) Lifetime malignant-transformation probability", fontsize=10, loc="left")
ax2.legend(fontsize=8, frameon=False)
fig.savefig(os.path.join(OUT, "figure5.png"), dpi=200, bbox_inches="tight")
print(f"\nWrote {OUT}/figure5.png, {OUT}/supplementary_table_2.csv, {OUT}/shapley.txt")
