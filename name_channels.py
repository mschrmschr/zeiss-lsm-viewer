"""Read the stain <-> colour assignment out of a file name, e.g.
  "63x GFAP 488 NF 633 CNP 546 1"             ->  {488: GFAP, 633: NF, 561: CNP}
  "d30 NF488 O1 633 Olig2 546 40x 2"          ->  {488: NF, 633: O1, 561: OLIG2}
  "1_500 iba1 633 s100b 546 10x"              ->  {633: IBA1, 561: S100B}
A stain name must be followed (or glued to) a laser/filter wavelength (405, 488, 514, 546/555/561/568, 594, 633/635/640/647).
Names without wavelengths ("2 CNP NF OLIG2") give {} : the colours are then NOT known and nothing is guessed.
Wavelength -> laser line on this microscope: 546 (filter name used in names) = 561 laser.
Ambiguous names (same laser twice, same stain twice) return {} with a reason.
"""
import re

WL = {405: 405, 488: 488, 514: 488, 546: 561, 555: 561, 561: 561, 568: 561, 594: 561, 633: 633, 635: 633, 640: 633, 647: 633}
# stain word directly before the wavelength, optional space / underscore between; word must not be a bare number or magnification
_RX = re.compile(r"(?<![A-Za-z0-9])([A-Za-z][A-Za-z0-9\-]*?)[ _]?(" + "|".join(map(str, WL)) + r")(?![0-9])")
_CANON = {"CNPASE": "CNP", "OLG2": "OLIG2", "OLI2": "OLIG2", "OLIG": "OLIG2"}
_SKIP = {"X", "D", "DAY", "UM", "NM", "PX"}


def stains_from_name(name):
    """-> (dict laser -> stain, note). note = '' when fine, else why the dict is empty / partly dropped."""
    stem = re.sub(r"\.[A-Za-z0-9]+$", "", name)
    found = []
    for m in _RX.finditer(stem):
        word = m.group(1).upper()
        if word in _SKIP or re.fullmatch(r"D\d+", word):
            continue
        found.append((WL[int(m.group(2))], _CANON.get(word, word)))
    if not found:
        return {}, "no wavelength in the file name"
    lasers = [l for l, _ in found]
    names = [s for _, s in found]
    if len(set(lasers)) != len(lasers) or len(set(names)) != len(names):
        return {}, f"ambiguous: {found}"
    return dict(found), ""


if __name__ == "__main__":
    import sys
    for n in sys.argv[1:]:
        print(n, "->", stains_from_name(n))
