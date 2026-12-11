#!/usr/bin/env bash
# Regenerates every number, table and figure of the paper and supplement from data/.
# Needs Python 3.11+ with matplotlib. Add --pdf to also rebuild the PDFs (needs pdflatex with IEEEtran).
set -euo pipefail
cd "$(dirname "$0")/analysis"
python3 analyze.py ../data ../paper
python3 analyze_extra.py ../data ../paper
python3 analyze_stageb.py ../data/stageb/flow/trials ../data/stageb/typ/trials ../data/stageb/flow/selection.json ../data ../paper
python3 analyze_supp.py ../data ../paper
if [[ "${1:-}" == "--pdf" ]]; then
  cd ../paper
  for doc in vertex_final_report supplement; do pdflatex -interaction=nonstopmode "$doc" >/dev/null; pdflatex -interaction=nonstopmode "$doc" >/dev/null; done
fi
echo "done: paper/stats*.tex, paper/tables/, paper/img/, paper/stageb_results.csv"
