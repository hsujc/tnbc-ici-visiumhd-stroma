# Shared settings for the niche analyses (analysis/01_spatial 10-16). Source after R/spatial_common.R.
#   Four post-treatment specimens: P4, P3 (non-pCR); P1, P2 (pCR). Specimens are processed in this order.
RES <- NICHE_DIR; OUT <- NICHE_DIR
SAMPLES <- samples_from_args(c("P4", "P3", "P1", "P2"))
RESP <- RESPONSE
# Niches: BANKSY domains per specimen and role; "a,b" in domains = one niche made of both domains
NICHE <- data.table::fread(text = "
sample|role|niche|domains
P1|macrophage|D2|2
P3|macrophage|D4|4
P3|macrophage|D9|9
P4|macrophage|D9|9
P4|macrophage|D2|2
P2|macrophage|D4+D6|4,6
P1|plasma|D3|3
P3|plasma|D4|4
P3|plasma|D6|6
P4|plasma|D7|7
P4|plasma|D5|5
P2|plasma|D8|8
P1|stroma|D8+D10|8,10
P3|stroma|D8|8
P4|stroma|D4|4
P2|stroma|D2+D1|2,1
P1|epithelium|D7|7
P3|epithelium|D3|3
P3|epithelium|D5|5
P4|epithelium|D3|3
P4|epithelium|D6|6
")
NICHE[, dom := lapply(strsplit(as.character(domains), ","), as.integer)]
# Programmes
PROG_MAC <- list(LAM_clearance = c("APOE", "TREM2", "LIPA", "GPNMB", "CD9", "FABP5", "SPP1", "MERTK", "AXL"),
                 Complement = c("C1QA", "C1QB", "C1QC"), Antigen_presentation = c("CD74", "CIITA", "CD86"), Angiogenesis = c("VEGFA"),
                 g_SPP1 = "SPP1", g_TREM2 = "TREM2", g_GPNMB = "GPNMB", g_APOE = "APOE", g_MERTK = "MERTK", g_CD86 = "CD86")
PROG_FIB <- list(myCAF = c("FAP", "LRRC15", "CTHRC1", "POSTN", "COL11A1", "MMP11"), iCAF = c("CFD", "C3", "C7", "DPT", "PI16", "CXCL12"),
                 ECM_remodelling = c("MMP2", "MMP14", "LOX", "TIMP1", "TIMP2", "TIMP3"), Wound_repair = c("TNC", "FN1", "SERPINE1", "THBS1", "CCN2"),
                 Collagen = c("COL1A1", "COL1A2", "COL3A1"))
PROG_PLASMA <- list(Plasma_programme = c("JCHAIN", "MZB1", "XBP1"))
ISOTYPES <- c("IGHG1", "IGHG3", "IGHA1", "IGHM", "IGHD")
PROG_EPI <- list(Apocrine = c("MUCL1", "PIP", "AZGP1", "SCGB2A2"), Normal_lobule = c("ANKRD30A", "SCUBE2", "ESR1", "PGR"),
                 Basal_myoepithelial = c("KRT5", "KRT14", "KRT17", "TP63", "OXTR"), CDKN1A = "CDKN1A")
# Pre-specified ligand-receptor panel (11 pairs)
LR <- data.table::fread(text = "
ligand|receptor
CD47|SIRPA
SPP1|CD44
GAS6|MERTK
GAS6|AXL
CD274|PDCD1
PVR|TIGIT
CXCL13|CXCR5
CCL19|CCR7
APOE|TREM2
CXCL9|CXCR3
CXCL12|CXCR4
")
MIN_READS <- 30   # per niche and programme; fewer reads -> not evaluable
key <- function(r, c) r * 100000L + c
