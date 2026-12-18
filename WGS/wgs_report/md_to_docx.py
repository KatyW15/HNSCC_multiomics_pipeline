#!/usr/bin/env python3
"""Convert the WGS report markdown to a Word .docx file.

    python3 md_to_docx.py <report.md> [out.docx]

Deliberately dependency-free (no pandoc, no python-docx, no node): a .docx is a zip of XML,
and the report uses a small markdown subset - # / ## / ### headings, bullet lists (one level),
paragraphs, pipe tables, and inline **bold**, *italic* and `code`. Anything else is written as
plain text. US Letter, 1 inch margins, Calibri 11 pt.
"""
import html
import re
import sys
import zipfile
from datetime import datetime, timezone

W = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'


# --------------------------------------------------------------- inline runs
def runs(text):
    """**bold**, *italic*, `code` -> <w:r> elements."""
    out = []
    for part in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text):
        if not part:
            continue
        props, body = "", part
        if part.startswith("**") and part.endswith("**") and len(part) > 4:
            props, body = "<w:b/>", part[2:-2]
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            props, body = "<w:i/>", part[1:-1]
        elif part.startswith("`") and part.endswith("`") and len(part) > 2:
            props, body = '<w:rFonts w:ascii="Consolas" w:hAnsi="Consolas"/><w:sz w:val="20"/>', part[1:-1]
        rpr = f"<w:rPr>{props}</w:rPr>" if props else ""
        out.append(f'{rpr and "<w:r>" + rpr or "<w:r>"}<w:t xml:space="preserve">{html.escape(body)}</w:t></w:r>')
    return "".join(out) or '<w:r><w:t xml:space="preserve"></w:t></w:r>'


def para(text, style=None, bullet=False):
    ppr = "<w:pPr>"
    if style:
        ppr += f'<w:pStyle w:val="{style}"/>'
    if bullet:
        ppr += '<w:numPr><w:ilvl w:val="0"/><w:numId w:val="1"/></w:numPr>'
    ppr += "</w:pPr>"
    return f"<w:p>{ppr}{runs(text)}</w:p>"


# --------------------------------------------------------------- tables
def table(rows):
    ncol = max(len(r) for r in rows)
    width = 9360                      # 6.5 inch content width, in DXA
    cw = [width // ncol] * ncol
    cw[-1] += width - sum(cw)
    grid = "".join(f'<w:gridCol w:w="{w}"/>' for w in cw)
    body = ""
    for i, row in enumerate(rows):
        cells = ""
        for j in range(ncol):
            txt = row[j] if j < len(row) else ""
            shade = '<w:shd w:val="clear" w:color="auto" w:fill="EDEDED"/>' if i == 0 else ""
            cells += (f'<w:tc><w:tcPr><w:tcW w:w="{cw[j]}" w:type="dxa"/>{shade}</w:tcPr>'
                      f'{para(("**%s**" % txt) if i == 0 and txt else txt, style="TableText")}</w:tc>')
        body += f"<w:tr>{cells}</w:tr>"
    borders = "".join(f'<w:{s} w:val="single" w:sz="4" w:space="0" w:color="BFBFBF"/>'
                      for s in ("top", "left", "bottom", "right", "insideH", "insideV"))
    return (f'<w:tbl><w:tblPr><w:tblW w:w="{width}" w:type="dxa"/><w:tblBorders>{borders}</w:tblBorders></w:tblPr>'
            f"<w:tblGrid>{grid}</w:tblGrid>{body}</w:tbl>{para('')}")


def split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


# --------------------------------------------------------------- markdown -> body
def convert(md):
    body, lines, i = "", md.splitlines(), 0
    while i < len(lines):
        ln = lines[i].rstrip()
        if not ln.strip():
            i += 1
            continue
        if ln.lstrip().startswith("|"):                      # pipe table
            rows = []
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                if not re.fullmatch(r"\|[\s:\-|]+\|?", lines[i].strip()):
                    rows.append(split_row(lines[i]))
                i += 1
            body += table(rows)
            continue
        m = re.match(r"(#{1,3})\s+(.*)", ln)
        if m:
            body += para(m.group(2), style=["Title", "Heading1", "Heading2"][len(m.group(1)) - 1])
            i += 1
            continue
        if re.match(r"\s*[-*]\s+", ln):                      # bullet (continuation lines folded in)
            text = re.sub(r"^\s*[-*]\s+", "", ln)
            while i + 1 < len(lines) and re.match(r"\s{2,}\S", lines[i + 1]) and not re.match(r"\s*[-*]\s+", lines[i + 1]):
                text += " " + lines[i + 1].strip()
                i += 1
            body += para(text, bullet=True)
            i += 1
            continue
        text = ln                                            # paragraph
        while i + 1 < len(lines) and lines[i + 1].strip() and not re.match(r"\s*([-*#]|\|)", lines[i + 1]):
            text += " " + lines[i + 1].strip()
            i += 1
        body += para(text)
        i += 1
    return body


# --------------------------------------------------------------- package parts
def styles():
    def st(sid, name, size, bold, before, after, color="000000", outline=None):
        ol = f'<w:outlineLvl w:val="{outline}"/>' if outline is not None else ""
        return (f'<w:style w:type="paragraph" w:styleId="{sid}"><w:name w:val="{name}"/>'
                f'<w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:qFormat/>'
                f'<w:pPr><w:keepNext/><w:spacing w:before="{before}" w:after="{after}"/>{ol}</w:pPr>'
                f'<w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri"/><w:b w:val="{"1" if bold else "0"}"/>'
                f'<w:color w:val="{color}"/><w:sz w:val="{size}"/></w:rPr></w:style>')
    return (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:styles {W}>'
            '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri"/>'
            '<w:sz w:val="22"/></w:rPr></w:rPrDefault>'
            '<w:pPrDefault><w:pPr><w:spacing w:after="120" w:line="259" w:lineRule="auto"/></w:pPr></w:pPrDefault>'
            '</w:docDefaults>'
            '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/></w:style>'
            + st("Title", "Title", 40, True, 0, 240, "1F3864")
            + st("Heading1", "heading 1", 30, True, 280, 120, "1F3864", 0)
            + st("Heading2", "heading 2", 24, True, 240, 100, "2E5496", 1)
            + '<w:style w:type="paragraph" w:styleId="TableText"><w:name w:val="Table Text"/><w:basedOn w:val="Normal"/>'
              '<w:pPr><w:spacing w:before="40" w:after="40"/></w:pPr>'
              '<w:rPr><w:sz w:val="20"/></w:rPr></w:style>'
            + "</w:styles>")


NUMBERING = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:numbering {W}>'
             '<w:abstractNum w:abstractNumId="0"><w:multiLevelType w:val="hybridMultilevel"/>'
             '<w:lvl w:ilvl="0"><w:start w:val="1"/><w:numFmt w:val="bullet"/><w:lvlText w:val="\u2022"/>'
             '<w:lvlJc w:val="left"/><w:pPr><w:ind w:left="360" w:hanging="360"/></w:pPr>'
             '<w:rPr><w:rFonts w:ascii="Symbol" w:hAnsi="Symbol" w:hint="default"/></w:rPr></w:lvl></w:abstractNum>'
             '<w:num w:numId="1"><w:abstractNumId w:val="0"/></w:num></w:numbering>')

CONTENT_TYPES = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                 '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                 '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                 '<Default Extension="xml" ContentType="application/xml"/>'
                 '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
                 '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
                 '<Override PartName="/word/numbering.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.numbering+xml"/>'
                 '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>'
                 '</Types>')

RELS = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>'
        '</Relationships>')

DOC_RELS = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/numbering" Target="numbering.xml"/>'
            '</Relationships>')


def core(title):
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
            'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
            f"<dc:title>{html.escape(title)}</dc:title>"
            f'<dcterms:created xsi:type="dcterms:W3CDTF">{now}</dcterms:created>'
            f'<dcterms:modified xsi:type="dcterms:W3CDTF">{now}</dcterms:modified>'
            "</cp:coreProperties>")


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else re.sub(r"\.md$", "", src) + ".docx"
    md = open(src, encoding="utf-8").read()
    title = next((l[2:].strip() for l in md.splitlines() if l.startswith("# ")), "Report")
    sect = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
            '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>')
    document = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document {W}>'
                f"<w:body>{convert(md)}{sect}</w:body></w:document>")
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", CONTENT_TYPES)
        z.writestr("_rels/.rels", RELS)
        z.writestr("docProps/core.xml", core(title))
        z.writestr("word/document.xml", document)
        z.writestr("word/_rels/document.xml.rels", DOC_RELS)
        z.writestr("word/styles.xml", styles())
        z.writestr("word/numbering.xml", NUMBERING)
    print("wrote", out)


if __name__ == "__main__":
    main()
