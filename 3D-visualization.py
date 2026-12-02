# Program outputs: (in PASTIS output folder)
# crispr_gene_to_bead.csv (every screened gene with chrom, TSS, bead, x, y, z (hits AND non-hits))
# crispr_hit_beads.csv    (one row per bead carrying >= 1 hit)
# Interactive 3D plot in browser

# Important all tools, libraries, and dependencies
import os                          # Check (saved genome coordinates from PASTIS output)
import re                          # Convert (chromosome accessions)
import numpy as np                 # Manipulate (arrays)
import pandas as pd                # Read/manipulate (tables)
import cooler                      # Read (chromosome/bin data from .mcool)
import plotly.graph_objects as go  # 3D figure build
import plotly.express as px        # Color palette

# Configure file paths
MCOOL_PATH = r"insert_path\WTCI.10kb.mcool"            # Replace with your file path
MANE_PATH = r"insert_path\MANE.GRCh38.v1.5.summary.txt"     # Replace with your file path
CRISPR_PATH = r"insert_path\NIHMS2124740-supplement-3.xlsx"        # Replace with your file path

# Choose specific CRISPR dataset sheet (in .xlsx file) to read; sheet D is genome-wide cilia screen after authors removed growth effect genes
CRISPR_SHEET = "D. Gattinara_genes_filt"

# Saved genome coordinate (PASTIS output) settings (matching)
RESOLUTION = 2_560_000                 # Resolution in bp per bead; match saved genome coordinates
WHOLE_GENOME = True                    # Load all chromosomes (True = all chromosomes; False = just CHROM)
CHROM = "chr21"                        # Load single chromosome (used only when WHOLE_GENOME is False)
EXCLUDE = ("chrY", "chrM", "Y", "M", "MT")

# Column names in CRISPR dataset sheet
CRISPR_SYMBOL_COL = "Symbol"                                # Gene symbol column
CRISPR_ID_COL = "#GeneID"                                   # Gene ID column (None if there isn't one)
CRISPR_ID_TYPE = "ensembl"
CRISPR_HIT_COL = "Top 259 hit gene?"                        # Column marking hits (None if every row is a hit)
CRISPR_HIT_VALUES = (1, "1", "YES", "Yes", "yes", True)

# Rebuild output-folder name (matching): pastis_out_genome_<resolution>
LABEL = "genome" if WHOLE_GENOME else CHROM
OUTDIR = f"pastis_out_{LABEL}_{RESOLUTION}"

# Load 3D structure (using saved genome coordinates from PASTIS OUTPUT)
# Organize beads into respective associated chromosomes (using .mcool)
npy = f"{OUTDIR}/structure_{RESOLUTION}.npy"
# Use coordinates from either .npy or .txt output
X = np.load(npy) if os.path.exists(npy) else np.loadtxt(f"{OUTDIR}/struct_inferred.000.coords")
clr = cooler.Cooler(f"{MCOOL_PATH}::resolutions/{RESOLUTION}")

# Rebuild settings (chromosome list in file order, structure bead count) must exactly match/equal saved PASTIS OUTPUT for correct bead matching
chroms = [c for c in clr.chromnames if c not in EXCLUDE] if WHOLE_GENOME else [CHROM]
lengths = np.array([clr.extent(c)[1] - clr.extent(c)[0] for c in chroms])

if len(X) != lengths.sum():
    raise SystemExit(f"Structure has {len(X)} beads but {lengths.sum()} bins expected; "
                     "check RESOLUTION / WHOLE_GENOME / EXCLUDE.")

offset = dict(zip(chroms, np.concatenate([[0], np.cumsum(lengths)[:-1]])))
n_bins = dict(zip(chroms, lengths))

# Obtain exactly one chromosomal position (TSS) per gene
mane = pd.read_csv(MANE_PATH, sep="\t", dtype=str)
mane.columns = [c.lstrip("#") for c in mane.columns]
mane = mane[mane["MANE_status"] == "MANE Select"].copy()

def accession_to_chr(acc):
    # Convert chromosome names in MANE (RefSeq accession, example: NC_00000<number>.<version>) to match chromosome names in .mcool (simplified, example: chr<number>)
    # Conversion matches genes to beads

    m = re.match(r"NC_0+(\d+)\.\d+", str(acc))
    if not m:
        return None                       # Exclude anything besides main chromosomes
    n = int(m.group(1))                   # Captured digits -> integer (example: 01 -> 1)
    # Convert chromosome 23 -> X and chromosome 24 -> Y
    # Other chromosomes -> chr<number>
    return {23: "chrX", 24: "chrY"}.get(n, f"chr{n}")

# Convert all rows
mane["chrom"] = mane["GRCh38_chr"].map(accession_to_chr)

# Convert coordinate datatype from string/text to integer
mane["chr_start"] = mane["chr_start"].astype(int)
mane["chr_end"] = mane["chr_end"].astype(int)

# TSS = where gene begins being read, genes on + strand read left-to-right (TSS = chr_start), genes on - strand read right-to-left (TSS = chr_end)
mane["tss"] = np.where(mane["chr_strand"] == "+", mane["chr_start"], mane["chr_end"])

# Build "gene_id" column in same format as CRISPR sheet ID column
if CRISPR_ID_TYPE == "ensembl":
    mane["gene_id"] = mane["Ensembl_Gene"].str.split(".").str[0]   # Drop version (example: ENSG...14 -> ENSG...)
else:
    mane["gene_id"] = mane["NCBI_GeneID"].str.replace("GeneID:", "", regex=False)

mane["symbol_key"] = mane["symbol"].str.upper()
mane = mane[["symbol", "symbol_key", "gene_id", "chrom", "tss"]]

# Load CRISPR screen and mark which genes are hits
crispr = pd.read_excel(CRISPR_PATH, sheet_name=CRISPR_SHEET)

# For troubleshooting KeyErrors
print("CRISPR columns:", list(crispr.columns))

# Cleaning symbol key
crispr["symbol_key"] = crispr[CRISPR_SYMBOL_COL].astype(str).str.strip().str.upper()

# Check if each value is one of accepted hit values (1 for hits, 0 otherwise)
if CRISPR_HIT_COL:
    crispr["is_hit"] = crispr[CRISPR_HIT_COL].isin(CRISPR_HIT_VALUES)
else:
    crispr["is_hit"] = True               # file lists only hits
print(f"Screened genes: {len(crispr)}, hits: {int(crispr['is_hit'].sum())}")

# Join CRISPR genes to MANE positions (gene ID/symbol)
# Match on ID (stable), match on symbol (changes over time) for genes that fail
if CRISPR_ID_COL and CRISPR_ID_COL in crispr.columns:
    # Clean CRISPR ID
    crispr["gene_id"] = (crispr[CRISPR_ID_COL].astype(str).str.strip()
                         .str.replace(r"\.\d+$", "", regex=True))
    by_id = crispr.merge(mane.drop(columns="symbol_key"), on="gene_id", how="left")

    # Rows where no chromosome attached = ID failed match
    missing = by_id["chrom"].isna()

    # Retry failed rows with symbol (drop gene_id, join on symbol_key only)
    by_sym = (crispr[missing.values].drop(columns="gene_id")
              .merge(mane.drop(columns="gene_id"), on="symbol_key", how="left"))

    # Stack (ID-matched rows + symbol-attempt rows = every screened gene once)
    genes = pd.concat([by_id[~missing], by_sym], ignore_index=True)
    print(f"Matched by ID: {int((~missing).sum())}, by symbol fallback: "
          f"{int(by_sym['chrom'].notna().sum())}")
else:
    # No ID column -> symbol join only
    genes = crispr.merge(mane.drop(columns="gene_id"), on="symbol_key", how="left")

# Convert each gene TSS -> bead number -> x, y, z
def to_bead(row):
    # Return global bead index (row in X) for one gene

    # Bead within chromosome = RESOLUTION-sized window of TSS
    # Global bead = chromosome's offset + local bead

    c = row["chrom"]
    # No position (unmatched gene) or a chromosome that wasn't modeled (chrY,
    # scaffolds, or not CHROM in single-chromosome mode) -> no bead.
    if c not in offset or pd.isna(row["tss"]):
        return np.nan
    # Subtract 1 for correct gene-bin organization (MANE coordinates 1-based and cooler bins 0-based)
    local = (int(row["tss"]) - 1) // RESOLUTION
    return offset[c] + local if local < n_bins[c] else np.nan

# Apply gene-bead conversion to every row
genes["bead"] = genes.apply(to_bead, axis=1)

# Define placed (genes with bead number)
placed = genes["bead"].notna()

# Look up coordinates (X[bead] is bead's (x, y, z))
genes.loc[placed, ["x", "y", "z"]] = X[genes.loc[placed, "bead"].astype(int)]
on_structure = placed & genes["x"].notna()       # Exclude filtered beads

# Diagnostics for troubleshooting (how many hits survive each step, large drops -> settings problem (wrong column, wrong ID type, wrong genome build))
hits = genes[genes["is_hit"]]
print(f"Hits matched to MANE:      {int(hits['chrom'].notna().sum())} / {len(hits)}")
print(f"Hits on modeled chromosomes: {int(hits['bead'].notna().sum())}")
print(f"Hits on a valid 3D bead:   {int(on_structure[genes['is_hit']].sum())}")
unmatched = hits.loc[hits["chrom"].isna(), CRISPR_SYMBOL_COL].tolist()
if unmatched:
    print("Unmatched hit symbols (first 20):", unmatched[:20])

# Save every screened gene with position (index=False -> skip pandas row numbers)
genes.to_csv(f"{OUTDIR}/crispr_gene_to_bead.csv", index=False)

# Summarize hits per bead (each bead holds ~10-30 genes at resolution 2.56 Mb, several hits can share one bead)
# Collapse to one row per bead so plot draws one dot per bead
hit_beads = (genes[genes["is_hit"] & on_structure]      # Hits with valid coordinates
             .groupby("bead")                            # One group per bead
             .agg(n_hits=("symbol_key", "size"),         # Count of hits in bead
                  # All hit gene names in the bead, comma-separated (for hover text)
                  genes=(CRISPR_SYMBOL_COL, lambda s: ", ".join(map(str, s))),
                  # Take only first row values (chromosome and coordinates are identical within bead)
                  chrom=("chrom", "first"),
                  x=("x", "first"), y=("y", "first"), z=("z", "first"))
             .reset_index())                             # Make bead normal column again
hit_beads.to_csv(f"{OUTDIR}/crispr_hit_beads.csv", index=False)
print(f"{len(hit_beads)} beads carry at least one hit")

# Plot (faint chromosome backbone and red hit beads)
PALETTE = px.colors.qualitative.Light24
fig = go.Figure()                            # Empty figure (traces added one by one)

# One line trace per chromosome
start = 0
for i, (c, n) in enumerate(zip(chroms, lengths)):
    Xc = X[start:start + n]                  # Chromosome's beads
    fig.add_trace(go.Scatter3d(
        x=Xc[:, 0], y=Xc[:, 1], z=Xc[:, 2],  # Columns 0,1,2 = x,y,z
        mode="lines", name=c,
        connectgaps=False,                   # Break line filtered beads
        opacity=0.35,                        # Faint (hits stand out)
        line=dict(width=3, color=PALETTE[i % len(PALETTE)]),
        hoverinfo="name",                    # Hovering shows only chromosome
    ))
    start += n                               # Move to next chromosome's first row

# One marker trace for all hit beads
fig.add_trace(go.Scatter3d(
    x=hit_beads["x"], y=hit_beads["y"], z=hit_beads["z"],
    mode="markers", name="CRISPR hits",
    marker=dict(
        # Bigger dot = more hits on bead
        size=4 + 2 * np.sqrt(hit_beads["n_hits"]),
        color="#E24B4A",
        line=dict(width=0.5, color="black"),  # Thin outline for visibility
    ),
    # Configuring dot labels upon hovering (example: chr<number>: gene-1, gene-2)
    text=[f"{c}: {g}" for c, g in zip(hit_beads["chrom"], hit_beads["genes"])],
    hovertemplate="%{text}<extra></extra>",   # Hide trace-name box
))

# Open interactive figure (3D structure containing genome data and CRISPR hits) in default browser
fig.update_layout(title=f"3D visualization of CRISPR hits on PASTIS structure, {LABEL} @ {RESOLUTION:,} bp")
fig.show()
