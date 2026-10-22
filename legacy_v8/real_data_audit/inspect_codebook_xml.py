"""Stream the OECD XLSX internals after artifact-tool import timed out."""

from __future__ import annotations

import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET


XLSX = Path("CY08MSP_CODEBOOK_27thJune24.xlsx")
NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_REL_DOC = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS_REL_PKG = "http://schemas.openxmlformats.org/package/2006/relationships"
TARGETS = {
    "CY08MSP_STU_COG": {"CNTSTUID", "BOOKID", "CM033Q01S"},
    "CY08MSP_STU_QQQ": {"CNTSTUID", "W_FSTUWT", "SENWT", "W_FSTR1"},
}


def shared_strings(archive: zipfile.ZipFile) -> list[str]:
    name = "xl/sharedStrings.xml"
    if name not in archive.namelist():
        return []
    output: list[str] = []
    with archive.open(name) as stream:
        for event, element in ET.iterparse(stream, events=("end",)):
            if element.tag == f"{{{NS_MAIN}}}si":
                output.append("".join(element.itertext()))
                element.clear()
    return output


def decoded_cell(cell: ET.Element, strings: list[str]) -> str:
    cell_type = cell.attrib.get("t")
    if cell_type == "inlineStr":
        return "".join(cell.itertext())
    value = cell.find(f"{{{NS_MAIN}}}v")
    if value is None or value.text is None:
        return ""
    if cell_type == "s":
        return strings[int(value.text)]
    return value.text


with zipfile.ZipFile(XLSX) as archive:
    strings = shared_strings(archive)
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    rel_map = {
        rel.attrib["Id"]: rel.attrib["Target"]
        for rel in relationships.findall(f"{{{NS_REL_PKG}}}Relationship")
    }
    sheets = []
    for sheet in workbook.findall(f".//{{{NS_MAIN}}}sheet"):
        rel_id = sheet.attrib[f"{{{NS_REL_DOC}}}id"]
        target = rel_map[rel_id].replace("\\", "/")
        if target.startswith("/"):
            path = target.lstrip("/")
        elif target.startswith("xl/"):
            path = target
        else:
            path = f"xl/{target}"
        sheets.append({"name": sheet.attrib["name"], "path": path})

    matches = []
    for sheet in sheets:
        if sheet["name"] not in TARGETS:
            continue
        remaining = 0
        active_target = None
        with archive.open(sheet["path"]) as stream:
            for event, element in ET.iterparse(stream, events=("end",)):
                if element.tag != f"{{{NS_MAIN}}}row":
                    continue
                values = [
                    decoded_cell(cell, strings)
                    for cell in element.findall(f"{{{NS_MAIN}}}c")
                ]
                first = values[0] if values else ""
                if first in TARGETS[sheet["name"]]:
                    active_target = first
                    remaining = 15
                if remaining > 0:
                    matches.append(
                        {
                            "sheet": sheet["name"],
                            "target": active_target,
                            "row": element.attrib.get("r"),
                            "values": values[:30],
                        }
                    )
                    remaining -= 1
                element.clear()

print(
    json.dumps(
        {
            "file": str(XLSX),
            "shared_strings": len(strings),
            "sheets": sheets,
            "matches": matches,
            "matches_truncated": False,
            "match_count": len(matches),
        },
        ensure_ascii=False,
        indent=2,
    )
)
