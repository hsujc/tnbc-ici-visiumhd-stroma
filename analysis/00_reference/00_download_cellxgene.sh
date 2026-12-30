#!/usr/bin/env bash
# Download the six author-annotated CELLxGENE Discover datasets used to build the breast reference.
# Dataset versions are the ones used in the paper (file sizes checked against CELLxGENE on 2026-12-24).
#   A  Global breast cancer atlas (NAR Genom Bioinform 2025)   dataset de5416ef-bbfa-41f3-99d4-01a3554173f5
#   B  Wu et al. 2021 Nat Genet                                 dataset 9fddb063-056d-4202-8b8a-4b0ee531d3ce
#   C  HBCA epithelial, Reed et al. 2024 Nat Genet              dataset 975e13b6-bec1-4eed-b46a-9be1f1357373
#   D  HTAPP Klughammer et al. 2024 Nat Med, fresh scRNA        dataset 6c87755e-a671-41a8-9c7e-4e43b850a57b
#   E  HBCA snRNA, Kumar et al. 2023 Nature                     dataset 7f08cbcc-5790-4576-8478-10e9a999b316
#   F  Bhat-Nakshatri et al. 2024 Nat Med snRNA                 dataset 61af564d-e5ea-4d34-a0f3-2668a00db376
set -euo pipefail
: "${PUBLIC_DIR:?source config/config.sh first}"
D="$PUBLIC_DIR/cellxgene"; mkdir -p "$D"; cd "$D"
U=https://datasets.cellxgene.cziscience.com
get() { [ -s "$2" ] || curl -fL -o "$2" "$U/$1.h5ad"; echo "ok  $2 ($(stat -c %s "$2") bytes; expected $3)"; }
get 0fbf6fa3-8463-46ab-bda8-9703848b58db A_global_atlas_de5416ef.h5ad          5168188774
get a9e2497a-0600-4bbd-8095-0e1271b10b1d B_Wu2021_9fddb063.h5ad                847792908
get 5f7a4238-88af-4984-aa28-9c68f8902470 C_HBCA_Reed2024_epithelial_975e13b6.h5ad 4513946508
get 173f9d7a-d6db-4b59-9041-ef8342fb5404 D_HTAPP_Klughammer2024_6c87755e.h5ad  1624209890
get 21959d4d-3af8-406f-aa50-caecefcc7672 E_Kumar2023_HBCA_snRNA_7f08cbcc.h5ad  733109548
get 31798b24-255e-4726-8805-66507589ccb8 F_BhatNakshatri2024_snRNA_61af564d.h5ad 426473373
