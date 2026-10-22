"""Classify selected PISA items from adjacent codebook raw-response labels.

This reads workbook XML directly because full workbook import is too slow. It
does not read or write person-level response data.
"""

from __future__ import annotations

import csv
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET


ROOT = Path(__file__).resolve().parent
XLSX = ROOT / "CY08MSP_CODEBOOK_27thJune24.xlsx"
SELECTION = ROOT / "output" / "pisa2022_aus_item_selection_audit.csv"
OUTPUT = ROOT / "output" / "pisa2022_selected_item_format_audit.csv"
NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_REL_DOC = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
NS_REL_PKG = "http://schemas.openxmlformats.org/package/2006/relationships"


def shared_strings(archive: zipfile.ZipFile) -> list[str]:
    name = "xl/sharedStrings.xml"
    if name not in archive.namelist():
        return []
    output: list[str] = []
    with archive.open(name) as stream:
        for _, element in ET.iterparse(stream, events=("end",)):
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


with SELECTION.open(newline="", encoding="utf-8-sig") as stream:
    selected = {
        row["item"]
        for row in csv.DictReader(stream)
        if row.get("selected", "").strip().upper() == "TRUE"
    }
if not selected:
    raise RuntimeError("No selected PISA items were found in the frozen audit.")

with zipfile.ZipFile(XLSX) as archive:
    strings = shared_strings(archive)
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    rel_map = {
        rel.attrib["Id"]: rel.attrib["Target"]
        for rel in relationships.findall(f"{{{NS_REL_PKG}}}Relationship")
    }
    cognitive_path = None
    for sheet in workbook.findall(f".//{{{NS_MAIN}}}sheet"):
        if sheet.attrib["name"] != "CY08MSP_STU_COG":
            continue
        rel_id = sheet.attrib[f"{{{NS_REL_DOC}}}id"]
        target = rel_map[rel_id].replace("\\", "/")
        cognitive_path = target.lstrip("/") if target.startswith("/") else (
            target if target.startswith("xl/") else f"xl/{target}"
        )
    if cognitive_path is None:
        raise RuntimeError("Cognitive codebook sheet was not found.")
    rows: list[tuple[int, list[str]]] = []
    with archive.open(cognitive_path) as stream:
        for _, element in ET.iterparse(stream, events=("end",)):
            if element.tag != f"{{{NS_MAIN}}}row":
                continue
            values = [
                decoded_cell(cell, strings)
                for cell in element.findall(f"{{{NS_MAIN}}}c")
            ]
            rows.append((int(element.attrib.get("r", "0")), values))
            element.clear()


def is_variable_header(values: list[str]) -> bool:
    return len(values) >= 5 and values[2] in {"NUM", "CHAR"}


headers = [index for index, (_, values) in enumerate(rows) if is_variable_header(values)]
header_set = set(headers)
position = {
    values[0]: index
    for index, (_, values) in enumerate(rows)
    if index in header_set and values
}
records: list[dict[str, object]] = []
for item in sorted(selected):
    item_index = position.get(item)
    if item_index is None:
        records.append({
            "item": item,
            "scored_label": "",
            "raw_variable": "",
            "raw_label": "",
            "raw_value_labels": "",
            "format_class": "unresolved",
            "classification_rule": "selected scored variable absent from codebook",
        })
        continue
    scored_values = rows[item_index][1]
    later_headers = [index for index in headers if item_index < index <= item_index + 25]
    raw_index = next(
        (
            index
            for index in later_headers
            if len(rows[index][1]) > 1
            and "raw response" in rows[index][1][1].lower()
        ),
        None,
    )
    raw_variable = ""
    raw_label = ""
    labels: list[str] = []
    format_class = "unresolved"
    rule = "no adjacent raw-response variable"
    if raw_index is not None:
        raw_values = rows[raw_index][1]
        raw_variable = raw_values[0]
        raw_label = raw_values[1] if len(raw_values) > 1 else ""
        next_header = next((index for index in headers if index > raw_index), len(rows))
        for _, values in rows[raw_index + 1 : next_header]:
            if len(values) >= 2 and values[0] and values[1]:
                if not values[0].startswith(".") and values[0] != "SYSTEM MISSING":
                    labels.append(values[1].strip())
        normalized = {label.upper() for label in labels}
        letter_labels = normalized.intersection(set("ABCDEFGHIJ"))
        if len(letter_labels) >= 2 and normalized.issubset(set("ABCDEFGHIJ")):
            format_class = "selected_response"
            rule = "adjacent raw-response categories are option letters"
        else:
            format_class = "non_selected_or_unresolved"
            rule = "adjacent raw-response categories are not exclusively option letters"
    records.append({
        "item": item,
        "scored_label": scored_values[1] if len(scored_values) > 1 else "",
        "raw_variable": raw_variable,
        "raw_label": raw_label,
        "raw_value_labels": "|".join(labels),
        "format_class": format_class,
        "classification_rule": rule,
    })

with OUTPUT.open("w", newline="", encoding="utf-8-sig") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(records[0]))
    writer.writeheader()
    writer.writerows(records)

counts: dict[str, int] = {}
for record in records:
    key = str(record["format_class"])
    counts[key] = counts.get(key, 0) + 1
print(f"selected_items={len(records)}")
for key, count in sorted(counts.items()):
    print(f"{key}={count}")
print(f"output={OUTPUT}")
