#!/usr/bin/env python3
"""Point pepXMLs at the staged FASTA where the FASTA path they name no longer exists.

A pepXML names its FASTA in search_database local_path (written by MSFragger or the split-database
merge, copied by Percolator) and database_refresh_timestamp database (written by PeptideProphet's database
refresh), once per run summary: a group's interact.pep.xml has one run summary per LC-MS file.
ProteinProphet opens the last such path it reads for protein lengths, descriptions, coverage and mu. Each
path is absolute, in the work dir of the task that wrote it; a task run in a scratch directory names a path
in that directory, removed when the task ended.

Values are tested and written as raw bytes, as TPP reads and writes them (no XML entities). A value is
replaced when it is an absolute path that is not a readable file and has the staged FASTA's file name. A
pepXML location with such a value is replaced by a copy in which those values name the staged FASTA: the
copy is written under a new name and renamed over the location, so a location that links to a staged input
is replaced, never written through. Other values and other pepXMLs are kept.

Usage: pepxml_relocate_database.py <fasta> <pepxml>...   (<fasta>: absolute path of the staged FASTA;
<pepxml>: pepXML locations, as the task's filelist names them)
"""

import os
import re
import sys

# The attributes that name the FASTA; each element is on one line (MSFragger, TPP)
FASTA_ATTRIBUTES = (
    re.compile(rb'(<search_database\s[^>]*?\blocal_path=")([^"]*)(")'),
    re.compile(rb'(<database_refresh_timestamp\s[^>]*?\bdatabase=")([^"]*)(")'),
)
MARKERS = (b"<search_database", b"<database_refresh_timestamp")


def fasta_values(pepxml):
    """The distinct values (raw bytes) of the FASTA attributes in `pepxml`."""
    found = set()
    with open(pepxml, "rb") as f:
        for line in f:
            if any(m in line for m in MARKERS):
                for rx in FASTA_ATTRIBUTES:
                    found.update(m.group(2) for m in rx.finditer(line))
    return found


def readable(path):
    """True when `path` is a file this process can read."""
    return os.path.isfile(path) and os.access(path, os.R_OK)


def is_dead(value, name):
    """True when `value` (raw bytes) is an absolute path, not a readable file, with file name `name`."""
    path = os.fsdecode(value)
    if not path.startswith("/") or os.path.basename(path) != name:
        return False
    return not readable(path)


def relocate(pepxml, fasta):
    """Replace `pepxml` by a copy naming `fasta` in place of its dead FASTA values.

    Returns the dead values (sorted, as str) and the number of attributes changed; ([], 0) keeps `pepxml`.
    Raises ValueError when `fasta` contains '"', which would end the attribute value.
    """
    dead = {v for v in fasta_values(pepxml) if is_dead(v, os.path.basename(fasta))}
    if not dead:
        return [], 0
    new = os.fsencode(fasta)
    if b'"' in new:
        raise ValueError(f'the staged FASTA {fasta} contains \'"\', which would end the attribute value')
    changed = [0]

    def swap(m):
        if m.group(2) not in dead:
            return m.group(0)
        changed[0] += 1
        return m.group(1) + new + m.group(3)

    tmp = pepxml + ".relocated"
    with open(pepxml, "rb") as src, open(tmp, "xb") as dst:
        for line in src:
            if any(m in line for m in MARKERS):
                for rx in FASTA_ATTRIBUTES:
                    line = rx.sub(swap, line)
            dst.write(line)
    os.replace(tmp, pepxml)
    return sorted(os.fsdecode(v) for v in dead), changed[0]


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    fasta, pepxmls = sys.argv[1], sys.argv[2:]
    if not (os.path.isabs(fasta) and readable(fasta)):
        sys.exit(f"pepxml_relocate_database.py: the staged FASTA {fasta} is not an absolute path to a readable file")
    for pepxml in pepxmls:
        try:
            dead, changed = relocate(pepxml, fasta)
        except (ValueError, FileExistsError) as e:
            sys.exit(f"pepxml_relocate_database.py: {pepxml}: {e}")
        if changed:
            print(f"pepxml_relocate_database.py: {pepxml}: {changed} FASTA paths ({' '.join(dead)}) -> {fasta}",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
