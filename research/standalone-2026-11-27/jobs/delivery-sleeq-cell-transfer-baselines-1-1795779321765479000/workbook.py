"""Read Excel source-data cells, retaining coordinates and formula caches."""
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SOURCE = Path(__file__).resolve().parent / 'sources/sleeq.xlsx'

def read_book():
    with ZipFile(SOURCE) as archive:
        def xml(path):
            root = ET.fromstring(archive.read(path))
            for node in root.iter():
                node.tag = node.tag.split('}')[-1]
            return root

        strings = [''.join(n.text or '' for n in item.iter('t'))
                   for item in xml('xl/sharedStrings.xml')]
        paths = {n.attrib['Id']: n.attrib['Target']
                 for n in xml('xl/_rels/workbook.xml.rels')}
        for sheet in xml('xl/workbook.xml').iter('sheet'):
            link = next(v for k, v in sheet.attrib.items() if k.endswith('}id'))
            path = paths[link]
            root = xml(path.lstrip('/') if path.startswith('/') else 'xl/' + path)
            values, formulas = {}, {}
            for cell in root.iter('c'):
                coordinate = cell.attrib['r']
                value = cell.findtext('v')
                if value is not None:
                    values[coordinate] = (strings[int(value)] if cell.get('t') == 's'
                                          else float(value) if cell.get('t', 'n') == 'n'
                                          else value)
                formula = cell.find('f')
                if formula is not None:
                    formulas[coordinate] = (formula.text, formula.attrib)
            yield sheet.get('name'), values, formulas
