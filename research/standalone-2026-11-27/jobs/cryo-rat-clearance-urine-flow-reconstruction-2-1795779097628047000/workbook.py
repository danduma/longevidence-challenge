"""Read released XLSX values without executing spreadsheet formulas."""
from collections import defaultdict
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def sheet(filename, title, *, number=float):
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with ZipFile(Path(__file__).resolve().parent / "sources" / filename) as archive:
        def xml(path):
            return ET.fromstring(archive.read("xl/" + path))

        strings = ["".join(t.text or "" for t in item.iter(ns + "t"))
                   for item in xml("sharedStrings.xml")]
        targets = {item.get("Id"): item.get("Target")
                   for item in xml("_rels/workbook.xml.rels")}
        entry = next(s for s in xml("workbook.xml").iter(ns + "sheet")
                     if s.get("name") == title)
        relationship = next(v for k, v in entry.attrib.items() if k.endswith("}id"))
        for row in list(xml(targets[relationship]).iter(ns + "row")):
            values = {}
            for cell in row:
                value = cell.find(ns + "v")
                if value is not None and value.text is not None:
                    column = cell.get("r").rstrip("0123456789")
                    values[column] = (strings[int(value.text)] if cell.get("t") == "s"
                                      else number(value.text))
            yield values


