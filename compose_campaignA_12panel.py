import os
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

PKG = os.path.expanduser("~/docking/FINAL_14R_PACKAGE")
V4_DIR = os.path.join(PKG, "figures", "pymol_campaignA_v4")
FILT_DIR = os.path.join(PKG, "figures", "pymol_campaignA_filtered")

OUT_PNG = os.path.join(PKG, "figures", "Figure_CampaignA_Top12_PyMOL.png")
OUT_PDF = os.path.join(PKG, "figures", "Figure_CampaignA_Top12_PyMOL.pdf")

# Order: 4 receptors (rows) x 3 ligands (columns)
# Columns: α-Pinene (orange), β-Phellandrene (cyan), Camphene (green)
RECEPTORS = [
    ("NOS2",  "4NOS", [
        ("alpha-Pinene",     "6654",  -5.84, "01_NOS2_alpha-Pinene.png",     "NOS2_CID_6654.png"),
        ("beta-Phellandrene","11142", -6.31, "02_NOS2_beta-Phellandrene.png","NOS2_CID_11142.png"),
        ("Camphene",         "6616",  -5.18, "03_NOS2_Camphene.png",         "NOS2_CID_6616.png"),
    ]),
    ("PTGS2", "5KIR", [
        ("alpha-Pinene",     "6654",  -5.98, "04_PTGS2_alpha-Pinene.png",     "PTGS2_CID_6654.png"),
        ("beta-Phellandrene","11142", -6.30, "05_PTGS2_beta-Phellandrene.png","PTGS2_CID_11142.png"),
        ("Camphene",         "6616",  -5.63, "06_PTGS2_Camphene.png",         "PTGS2_CID_6616.png"),
    ]),
    ("FNTA",  "2IEJ", [
        ("alpha-Pinene",     "6654",  -5.46, "07_FNTA_alpha-Pinene.png",      "FNTA_CID_6654.png"),
        ("beta-Phellandrene","11142", -5.57, "08_FNTA_beta-Phellandrene.png", "FNTA_CID_11142.png"),
        ("Camphene",         "6616",  -5.52, "09_FNTA_Camphene.png",          "FNTA_CID_6616.png"),
    ]),
    ("AKT1",  "3CQW", [
        ("alpha-Pinene",     "6654",  -5.05, "10_AKT1_alpha-Pinene.png",      "AKT1_CID_6654.png"),
        ("beta-Phellandrene","11142", -5.04, "11_AKT1_beta-Phellandrene.png", "AKT1_CID_11142.png"),
        ("Camphene",         "6616",  -4.90, "12_AKT1_Camphene.png",          "AKT1_CID_6616.png"),
    ]),
]

def find_image(v4_name, filt_name):
    for d in (V4_DIR, FILT_DIR):
        for f in (v4_name, filt_name):
            p = os.path.join(d, f)
            if os.path.exists(p):
                return p
    return None

fig, axes = plt.subplots(4, 3, figsize=(15.0, 19.0), dpi=300, facecolor="white")
letter_idx = 0
letters = "ABCDEFGHIJKL"

for r_i, (rec, pdb_id, ligs) in enumerate(RECEPTORS):
    for c_i, (lig_name, cid, aff, v4_name, filt_name) in enumerate(ligs):
        ax = axes[r_i, c_i]
        letter = letters[letter_idx]
        letter_idx += 1

        img_path = find_image(v4_name, filt_name)
        if img_path is not None:
            img = mpimg.imread(img_path)
            ax.imshow(img, aspect="auto")
        else:
            ax.text(0.5, 0.5, f"Missing:\n{v4_name}\n{filt_name}",
                    ha="center", va="center", fontsize=11, color="red")

        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_linewidth(1.4)
            spine.set_color("black")

        # Panel letter (top-left)
        ax.text(0.02, 0.96, letter, transform=ax.transAxes,
                fontsize=17, fontweight="bold", va="top", ha="left",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="none", alpha=0.88))

        # Receptor + PDB (top-right)
        ax.text(0.98, 0.96, f"{rec} ({pdb_id})", transform=ax.transAxes,
                fontsize=10.5, fontweight="bold", va="top", ha="right",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="none", alpha=0.88))

        # Ligand name (bottom-left)
        lig_display = lig_name.replace("alpha-", "α-").replace("beta-", "β-")
        ax.text(0.02, 0.04, lig_display, transform=ax.transAxes,
                fontsize=10.5, fontweight="bold", va="bottom", ha="left",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="none", alpha=0.88))

        # Affinity badge (bottom-right)
        aff_str = f"{aff:.2f}".replace("-", "−")
        ax.text(0.98, 0.04, f"{aff_str} kcal/mol", transform=ax.transAxes,
                fontsize=10, va="bottom", ha="right", color="#111111",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="#F7F7F7",
                          edgecolor="#888888", alpha=0.92))

# Global legend at bottom
fig.text(
    0.5, 0.015,
    "α-Pinene = orange sticks   |   β-Phellandrene = cyan sticks   |   Camphene = green sticks   |   "
    "Pocket residues = green sticks (≤ 4.0 Å)   |   Yellow dashes = hydrophobic contacts (≤ 3.8 Å)",
    ha="center", fontsize=11.5
)

plt.subplots_adjust(left=0.025, right=0.975, top=0.98, bottom=0.045, wspace=0.06, hspace=0.07)
plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight", facecolor="white")
plt.savefig(OUT_PDF, bbox_inches="tight", facecolor="white")
plt.close()

print("Saved:", OUT_PNG)
print("Saved:", OUT_PDF)
