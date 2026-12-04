#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Create the filelist.dat of opacity species folders.

Each folder with tabulated cross sections needs a filelist.dat: a header line
with the species mass, followed by one line per file with its pressure (bar),
temperature (K) and file name. This script writes that file for folders that
follow the HELIOS-K naming convention used by the DACE opacity database:

  folders   1H2-16O__POKAZATEL_e2b     isotopologue of a molecule or molecular ion
            Kurucz_2601e2              atom or ion: atomic number 26, charge +1
  files     Out_00000_42000_01500_n766.bin
            temperature 1500 K, log10(p/bar) = -7.66..; n/p is the sign and the
            three digits are the exponent in units of 0.01 dex (33 and 66 stand
            for 1/3 and 2/3)

Usage:

  create_filelist.py /data/opacities/Molecules             all species folders inside
  create_filelist.py /data/opacities/Molecules/1H2-16O__POKAZATEL_e2b   a single one

The mass in the header is a unit conversion: a positive mass states that the
files are in cm2/g, which is what DACE provides, and it is derived from the
folder name. For files that are already in cm2 per molecule, the header mass
must be 0 (--mass 0). The species masses require the pyteomics package, unless
--mass is given.
"""

import argparse
import os
import re
import sys

ELECTRON_MASS = 5.48579909e-4  # amu

# Out_<numin>_<numax>_<T>_<p>.bin, also without the leading fields
FILE_PATTERN = re.compile(r"(?:^|_)(\d+)_([np])(\d)(\d\d)$")

# Kurucz_2601e2, NIST_0100e2, VALD_1100e2: atomic number and charge
ATOM_PATTERN = re.compile(r"^[A-Za-z]+_(\d\d)(\d\d)e\d+$")

ISOTOPE = r"(\d+)([A-Z][a-z]?)"


def isotope_table():
    try:
        from pyteomics import mass
    except ImportError:
        sys.exit("The species masses are taken from the pyteomics package, which is not "
                 "installed.\nInstall it (pip install pyteomics) or give the mass with --mass.")
    return mass.nist_mass


def parse_isotopologue(formula):
    """'12C-16O2' or '16O16O17O' -> [(mass number, element, count), ...]"""
    isotopes = []

    for part in formula.split("-"):
        single = re.fullmatch(ISOTOPE + r"(\d*)", part)

        if single:
            number, element, count = single.groups()
            isotopes.append((int(number), element, int(count or 1)))
        elif re.fullmatch("(?:" + ISOTOPE + ")+", part):
            # several isotopes without separator, each of them appears once
            for number, element in re.findall(ISOTOPE, part):
                isotopes.append((int(number), element, 1))
        else:
            raise ValueError(f"cannot parse '{part}' as an isotope")

    return isotopes


def species_mass(folder_name):
    """Mass in amu from a folder name in the HELIOS-K convention."""
    nist_mass = isotope_table()
    atom = ATOM_PATTERN.match(folder_name)

    if atom:
        atomic_number, charge = int(atom.group(1)), int(atom.group(2))
        elements = [e for e in nist_mass if _atomic_number(e) == atomic_number]
        if not elements:
            raise ValueError(f"no element with atomic number {atomic_number}")

        # abundance-weighted mean of the natural isotope mixture
        isotopes = nist_mass[elements[0]]
        mean = sum(m * a for number, (m, a) in isotopes.items() if number != 0)
        if mean == 0:
            raise ValueError(f"no natural isotope abundances for {elements[0]}")

        return mean - charge * ELECTRON_MASS

    formula = folder_name.split("__")[0]
    charge = 0

    while formula.endswith("_p"):
        formula = formula[:-2]
        charge += 1

    total = 0.0
    for number, element, count in parse_isotopologue(formula):
        if element not in nist_mass or number not in nist_mass[element]:
            raise ValueError(f"unknown isotope {number}{element}")
        total += count * nist_mass[element][number][0]

    return total - charge * ELECTRON_MASS


_PERIODIC_TABLE = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As "
    "Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu "
    "Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U"
).split()


def _atomic_number(element):
    return _PERIODIC_TABLE.index(element) + 1 if element in _PERIODIC_TABLE else 0


def parse_file_name(file_name):
    """(pressure in bar, temperature in K) from a HELIOS-K file name, or None."""
    match = FILE_PATTERN.search(os.path.splitext(file_name)[0])

    if not match:
        return None

    temperature, sign, integer, hundredths = match.groups()

    # the grids are spaced by 1/3 dex, written with two digits
    fraction = {"33": 1.0 / 3.0, "66": 2.0 / 3.0, "67": 2.0 / 3.0}.get(
        hundredths, int(hundredths) / 100.0)
    log_pressure = int(integer) + fraction

    if sign == "n":
        log_pressure = -log_pressure

    return 10.0**log_pressure, float(temperature)


def data_files(folder, extension):
    entries, ignored = [], []

    for file_name in sorted(os.listdir(folder)):
        if not file_name.endswith(extension):
            continue

        point = parse_file_name(file_name)

        if point is None:
            ignored.append(file_name)
        else:
            entries.append((point[0], point[1], file_name))

    entries.sort()

    return entries, ignored


def process(folder, args):
    """Returns True if a filelist was (or would be) written."""
    name = os.path.basename(os.path.normpath(folder))
    target = os.path.join(folder, "filelist.dat")

    entries, ignored = data_files(folder, args.extension)

    if not entries:
        return False

    if os.path.exists(target) and not args.overwrite:
        print(f"{name}: filelist.dat exists, skipped (use --overwrite to replace it)")
        return False

    if args.mass is not None:
        mass = args.mass
    else:
        try:
            mass = species_mass(name)
        except ValueError as error:
            print(f"{name}: skipped, {error}; give the mass with --mass")
            return False

    header = f"{mass:.10g}" + (" log" if args.log else "")

    for file_name in ignored:
        print(f"{name}: ignoring {file_name}, no temperature and pressure in its name")

    print(f"{name}: header '{header}', {len(entries)} files")

    if args.dry_run:
        return True

    with open(target, "w") as file:
        file.write(header + "\n")
        for pressure, temperature, file_name in entries:
            file.write(f"{pressure:.5e}  {temperature:.5e}  {file_name}\n")

    return True


def main():
    parser = argparse.ArgumentParser(
        description="Create the filelist.dat of opacity species folders that follow the "
                    "HELIOS-K/DACE naming convention.")
    parser.add_argument("directory",
                        help="a species folder, or a folder that contains species folders")
    parser.add_argument("--mass", type=float, default=None,
                        help="species mass in amu for the header instead of the one derived "
                             "from the folder name; 0 if the files are in cm2 per molecule "
                             "instead of cm2/g")
    parser.add_argument("--log", action="store_true",
                        help="the files store log10 of the cross section")
    parser.add_argument("--extension", default=".bin",
                        help="extension of the cross-section files (default: .bin)")
    parser.add_argument("--overwrite", action="store_true",
                        help="replace an existing filelist.dat")
    parser.add_argument("--dry-run", action="store_true",
                        help="report what would be written without writing")
    args = parser.parse_args()

    if not os.path.isdir(args.directory):
        sys.exit(f"{args.directory} is not a directory")

    folders = [args.directory] + sorted(
        os.path.join(args.directory, entry) for entry in os.listdir(args.directory)
        if os.path.isdir(os.path.join(args.directory, entry)))

    written = sum(process(folder, args) for folder in folders)

    print(f"{written} filelist.dat " + ("would be written" if args.dry_run else "written"))


if __name__ == "__main__":
    main()
