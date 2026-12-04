#!/usr/bin/env bash
# Download the four behavioural data files of Erfanian Abdoust et al. (2024)
# from OSF (https://osf.io/gx76t/) and check them against the SHA-256 sums
# of the copies analysed here. Files go to data/osfstorage/ next to this script.
set -euo pipefail
cd "$(dirname "$0")"

if command -v sha256sum >/dev/null; then sha() { sha256sum "$1" | cut -d' ' -f1; }
else sha() { shasum -a 256 "$1" | cut -d' ' -f1; }; fi

while IFS='|' read -r osf_id sum path; do
  out="data/osfstorage/Behavioural Data/$path"
  mkdir -p "$(dirname "$out")"
  [ -f "$out" ] || curl -fsSL -o "$out" "https://osf.io/download/$osf_id/"
  if [ "$(sha "$out")" = "$sum" ]; then echo "ok        $path"
  else echo "MISMATCH  $path (the OSF file may have changed)"; exit 1; fi
done <<'EOF'
6f2zb|e0e0d80dc7a6b24c10f93e3f1f2a90af8d8b21e41a94504abebc5c486260f098|Delay Discounting Task/Choice_Data_Delay.rds
nz8sa|98cd72ac588d85f048be31d78ad690eb4dd8eebd441af5d945b876d9ef4b6909|Delay Discounting Task/DDT_DataList_FULL.RData
8znyb|1be2e3f81fd9d7e75bc6c5fed4ce720364ed7ebe1fcb78155de8d1ad9a800a15|Effort Discounting Task/Choice_Data_Effort.rds
ckh37|4284c349e954b385da4cd0f3eabbad40f1c2cad048f10bdb875d4c9c5973f6b5|Effort Discounting Task/EDT_DataList_FULL.RData
EOF
