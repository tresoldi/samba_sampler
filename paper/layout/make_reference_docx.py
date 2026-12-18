"""Make a pandoc reference.docx with double line spacing and a serif body
font, for a submission file that reviewers can annotate."""
import re, subprocess, sys, zipfile, io
out = sys.argv[1]
raw = subprocess.run(["pandoc", "--print-default-data-file", "reference.docx"], capture_output=True, check=True).stdout
zin = zipfile.ZipFile(io.BytesIO(raw))
buf = io.BytesIO()
with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zout:
    for item in zin.infolist():
        data = zin.read(item.filename)
        if item.filename == "word/styles.xml":
            s = data.decode("utf8")
            # double spacing in the document defaults
            s = re.sub(r'<w:spacing [^>]*/>', '<w:spacing w:after="0" w:line="480" w:lineRule="auto"/>', s, count=1) \
                if "<w:pPrDefault>" in s else s
            s = s.replace('w:line="240"', 'w:line="480"').replace('w:line="276"', 'w:line="480"').replace('w:line="259"', 'w:line="480"')
            s = re.sub(r'<w:rFonts [^>]*/>', '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Times New Roman"/>', s, count=1)
            data = s.encode("utf8")
        zout.writestr(item, data)
open(out, "wb").write(buf.getvalue())
