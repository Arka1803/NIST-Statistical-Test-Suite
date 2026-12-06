# Author: Arkaprava Sain, IIT Kharagpur

import zipfile
import xml.etree.ElementTree as ET
import numpy as np


def normalize_bits(bits):
    arr = np.asarray(bits, dtype=np.int8).ravel()
    if arr.size == 0:
        raise ValueError("Input bit sequence is empty.")
    if not np.all((arr == 0) | (arr == 1)):
        raise ValueError("Input sequence must contain only 0s and 1s.")
    return arr


def load_bits_from_xlsx(filepath, column_index=4):
    with zipfile.ZipFile(filepath, "r") as zf:
        sheet = zf.read("xl/worksheets/sheet1.xml")
    root = ET.fromstring(sheet)
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    bits = []
    for row in root.findall(".//m:row", ns):
        cells = row.findall("m:c", ns)
        if len(cells) > column_index:
            v = cells[column_index].find("m:v", ns)
            if v is not None and v.text in ("0", "1"):
                bits.append(int(v.text))
    if not bits:
        raise ValueError(f"No binary values found in column {column_index} of {filepath}")
    return np.array(bits, dtype=np.int8)


def load_bits_from_txt(filepath):
    with open(filepath, "r", encoding="utf-8") as f:
        text = f.read()
    bits = [int(ch) for ch in text if ch in ("0", "1")]
    if not bits:
        raise ValueError(f"No binary digits found in {filepath}")
    return np.array(bits, dtype=np.int8)
