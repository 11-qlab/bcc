#!/usr/bin/env python3
"""Point the QE inputs at whatever pseudopotentials you actually have.

    python3 scripts/fix_pseudo.py            # dry run: report what it would do
    python3 scripts/fix_pseudo.py --apply    # rewrite ATOMIC_SPECIES

Scans qe/pseudo for .UPF files, works out the element each one is for
(from the filename, falling back to the UPF header), and rewrites the third
column of every ATOMIC_SPECIES line in qe/*.in.

Why this exists: the filename in an input has to match the file on disk
exactly, and pseudopotential libraries name the same element half a dozen
ways. Rather than editing inputs by hand, let the directory decide.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PSEUDO_DIR = ROOT / "qe" / "pseudo"
INPUT_DIR = ROOT / "qe"

ELEMENT_RE = re.compile(r'element\s*=\s*"([A-Za-z]{1,2})"')
SPECIES_RE = re.compile(r"^(\s*)([A-Za-z]{1,2})(\s+)(\S+)(\s+)(\S+)(\s*)$")


def element_of(path: Path) -> str:
    """Element symbol for a UPF file: filename first, then the header."""
    for candidate in (path.name.split(".")[0], path.name.split("_")[0],
                      path.name.split("-")[0]):
        if 1 <= len(candidate) <= 2 and candidate[0].isupper() and candidate.isalpha():
            return candidate
    try:
        head = path.read_text(errors="replace")[:4000]
    except OSError:
        return ""
    match = ELEMENT_RE.search(head)
    return match.group(1) if match else ""


def inventory(pseudo_dir: Path) -> dict[str, list[str]]:
    found: dict[str, list[str]] = {}
    if not pseudo_dir.is_dir():
        return found
    for path in sorted(pseudo_dir.iterdir()):
        if path.suffix.lower() != ".upf":
            continue
        element = element_of(path)
        if element:
            found.setdefault(element, []).append(path.name)
    return found


def rewrite_input(path: Path, mapping: dict[str, str], apply: bool) -> list[str]:
    """Return the changes made (or that would be made) to one input file."""
    changes = []
    lines = path.read_text().splitlines()
    in_species = False
    out = []
    for line in lines:
        if line.strip().startswith("ATOMIC_SPECIES"):
            in_species = True
            out.append(line)
            continue
        if in_species:
            stripped = line.strip()
            if not stripped or stripped.startswith(("ATOMIC_POSITIONS", "K_POINTS", "&")):
                in_species = False
                out.append(line)
                continue
            match = SPECIES_RE.match(line)
            if match and match.group(2) in mapping:
                current = match.group(6)
                wanted = mapping[match.group(2)]
                if current != wanted:
                    changes.append(f"{path.name}: {match.group(2)} {current} -> {wanted}")
                    line = f"{match.group(1)}{match.group(2)}{match.group(3)}{match.group(4)}{match.group(5)}{wanted}{match.group(7)}"
        out.append(line)
    if apply and changes:
        path.write_text("\n".join(out) + "\n")
    return changes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true", help="actually rewrite the inputs")
    ap.add_argument("--pseudo-dir", default=str(PSEUDO_DIR))
    ap.add_argument("--input-dir", default=str(INPUT_DIR))
    args = ap.parse_args()

    pseudo_dir = Path(args.pseudo_dir)
    found = inventory(pseudo_dir)

    if not found:
        print(f"[!] no .UPF files in {pseudo_dir}")
        print("    Download one, e.g.:")
        print("      cd qe/pseudo && wget "
              "https://pseudopotentials.quantum-espresso.org/upf_files/"
              "Si.pbe-n-rrkjus_psl.1.0.0.UPF")
        print("    Or reuse any Si UPF you already have on the box:")
        print("      find / -name '*Si*.UPF' 2>/dev/null")
        return 1

    print("[*] pseudopotentials found:")
    for element, names in sorted(found.items()):
        print(f"      {element}: {', '.join(names)}")
        if len(names) > 1:
            print(f"        [!] {len(names)} candidates for {element}, using the first")

    mapping = {element: names[0] for element, names in found.items()}
    input_dir = Path(args.input_dir)
    inputs = sorted(input_dir.glob("*.in"))
    if not inputs:
        print(f"[!] no .in files in {input_dir}")
        return 1

    declared = set()
    for path in inputs:
        for line in path.read_text().splitlines():
            m = SPECIES_RE.match(line)
            if m:
                declared.add(m.group(2))
    unserved = sorted(declared - set(mapping))
    if unserved:
        print(f"\n[!] no pseudopotential for: {', '.join(unserved)}")

    total = []
    for path in inputs:
        total += rewrite_input(path, mapping, args.apply)

    if not total:
        print("\n[+] inputs already match the files on disk")
        return 0

    print(f"\n[*] {'rewritten' if args.apply else 'would rewrite'} {len(total)} species line(s):")
    for change in total:
        print(f"      {change}")
    if not args.apply:
        print("\n    re-run with --apply to write the changes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
