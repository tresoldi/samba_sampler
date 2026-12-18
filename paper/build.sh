#!/usr/bin/env bash
# Build the manuscript PDF (LaTeX/XeLaTeX preview) and double-spaced submission DOCX.
# Usage: ./paper/build.sh
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build submission

export PATH="$HOME/.local/bin:$PATH"

if command -v pandoc >/dev/null 2>&1; then
  PANDOC="$(command -v pandoc)"
else
  PANDOC="$(uvx --from pypandoc-binary python -c 'import pypandoc; print(pypandoc.get_pandoc_path())')"
fi

python3 analysis/facts.py
python3 analysis/fill_facts.py text/manuscript.md build/manuscript-filled.md
python3 analysis/check_numbers.py build/manuscript-filled.md
python3 analysis/check_citations.py build/manuscript-filled.md

DATE="$(date +"%-d %B %Y")"

# 1. Typeset PDF preview via XeLaTeX / LuaLaTeX / pdfLaTeX
PDF_EXTRA=()
if command -v xelatex >/dev/null 2>&1; then
  PDF_ENGINE="xelatex"
elif command -v lualatex >/dev/null 2>&1; then
  PDF_ENGINE="lualatex"
else
  PDF_ENGINE="pdflatex"
  PDF_EXTRA+=(-V 'header-includes=\DeclareUnicodeCharacter{2212}{\ensuremath{-}}')
fi

"$PANDOC" build/manuscript-filled.md \
  -o manuscript.pdf \
  --citeproc --bibliography refs.bib --csl apa.csl \
  --number-sections \
  --pdf-engine="$PDF_ENGINE" \
  "${PDF_EXTRA[@]}" \
  -V geometry:margin=1in \
  -V fontsize=11pt \
  -V linestretch=1.15 \
  -V colorlinks=true \
  -V linkcolor=NavyBlue \
  -V citecolor=NavyBlue \
  -V urlcolor=NavyBlue \
  --metadata date="$DATE"

# 2. Double-spaced submission DOCX
if [ ! -f build/reference.docx ]; then
  PANDOC_BIN="$PANDOC" python3 - <<'PY'
import io, os, re, subprocess, zipfile
raw = subprocess.run([os.environ["PANDOC_BIN"], "--print-default-data-file", "reference.docx"], capture_output=True, check=True).stdout
zin = zipfile.ZipFile(io.BytesIO(raw))
buf = io.BytesIO()
with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zout:
    for item in zin.infolist():
        data = zin.read(item.filename)
        if item.filename == "word/styles.xml":
            s = data.decode("utf8")
            s = re.sub(r'<w:spacing [^>]*/>', '<w:spacing w:after="0" w:line="480" w:lineRule="auto"/>', s, count=1) if "<w:pPrDefault>" in s else s
            s = s.replace('w:line="240"', 'w:line="480"').replace('w:line="276"', 'w:line="480"').replace('w:line="259"', 'w:line="480"')
            s = re.sub(r'<w:rFonts [^>]*/>', '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Times New Roman"/>', s, count=1)
            data = s.encode("utf8")
        zout.writestr(item, data)
open("build/reference.docx", "wb").write(buf.getvalue())
PY
fi

python3 - build/manuscript-filled.md build/manuscript-sub.md <<'PY'
import re, sys
s = open(sys.argv[1], encoding="utf-8").read()
m = re.search(r'^keywords: "(.*)"$', s, re.M)
parts = s.split("---", 2)
body = parts[2]
if m:
    body = "\n**Keywords:** " + m.group(1) + "\n" + body
open(sys.argv[2], "w", encoding="utf-8").write("---" + parts[1] + "---" + body)
PY

"$PANDOC" build/manuscript-sub.md \
  -o submission/manuscript.docx \
  --citeproc --bibliography refs.bib --csl apa.csl \
  --number-sections \
  --reference-doc build/reference.docx \
  --metadata date="$DATE"

echo "built manuscript.pdf and submission/manuscript.docx"
