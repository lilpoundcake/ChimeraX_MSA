# ChimeraX Antibody MSA

A dockable or floating ChimeraX multiple-sequence-alignment extension with live
structure selection, IMGT/Kabat/Chothia/Martin numbering through ANARCII,
fully local progressive alignment, CDR highlighting, consensus display, scalable
alignment text, and amino-acid coloring. Sequences are never sent to an alignment
web service.

Sequence rows can be reordered by dragging their information cells or with the
up/down buttons while retaining selection. Dragging residue letters selects them,
and the standard Copy shortcut copies selected aligned sequence text. Cell-width
scaling also scales the residue font.

The current alignment can be exported as aligned FASTA or as a full-table PNG/JPEG
image with its displayed colors and antibody-number labels.

Recognized antibody chains are aligned by their ANARCII positions for the active
IMGT, Kabat, Chothia, or Martin scheme. Heavy and light numbering coordinates are
kept distinct. Only unnumbered/non-antibody rows use the generic local aligner.

## Install for development

Start a current ChimeraX release in this directory and run:

```text
devel build .
devel install .
```

The bundle declares `anarcii>=2,<3`; ANARCII 2.x requires Python 3.11 or newer
and installs PyTorch. Open the tool from **Tools → Sequence → Antibody MSA** or
run `abmsa show`.

## Tests

The pure palette, workspace, and numbering adapters can be tested without
ChimeraX:

```text
python -m pytest
```
