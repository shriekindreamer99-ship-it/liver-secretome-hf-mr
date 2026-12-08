"""PptxGenJS 4.0.1 writes <p:notesMasterIdLst> after <p:sldIdLst>; ECMA-376 (and strict
PowerPoint) expects it right after <p:sldMasterIdLst>. Reorder in place."""
import re, sys, zipfile, shutil, tempfile

for path in sys.argv[1:]:
    tmp = tempfile.mktemp(suffix=".pptx")
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "ppt/presentation.xml":
                x = data.decode("utf8")
                m = re.search(r"<p:notesMasterIdLst>.*?</p:notesMasterIdLst>", x)
                if m:
                    x = x.replace(m.group(0), "", 1)
                    x = x.replace("</p:sldMasterIdLst>", "</p:sldMasterIdLst>" + m.group(0), 1)
                data = x.encode("utf8")
            zout.writestr(item, data)
    shutil.move(tmp, path)
