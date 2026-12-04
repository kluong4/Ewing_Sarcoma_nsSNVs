"""Export mmCIF structures to PDB files beside the originals."""

import argparse
from io import StringIO
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cif_files", nargs="+", type=Path)
    args = cli.parse_args()
    parser = MMCIFParser(QUIET=True)

    for path in args.cif_files:
        cif_path = path.expanduser()
        if cif_path.suffix.lower() not in {".cif", ".mmcif"}:
            cli.error(f"expected a .cif or .mmcif file: {cif_path}")

        pdb_path = cif_path.with_suffix(".pdb")
        if pdb_path.exists():
            print(f"Skipped existing file: {pdb_path}")
            continue

        structure = parser.get_structure(cif_path.stem, str(cif_path))
        writer = PDBIO()
        writer.set_structure(structure)

        pdb_text = StringIO()
        writer.save(pdb_text)
        try:
            with pdb_path.open("x", encoding="ascii") as output:
                output.write(pdb_text.getvalue())
        except FileExistsError:
            print(f"Skipped existing file: {pdb_path}")
            continue

        print(f"Saved: {pdb_path}")


if __name__ == "__main__":
    main()
