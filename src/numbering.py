"""Lazy ANARCII adapter and normalization of its output."""

from copy import deepcopy

from .workspace import VALID_SCHEMES, ResidueAnnotation


class NumberingUnavailable(RuntimeError):
    pass


class NumberingEngine:
    def __init__(self, model_factory=None):
        self._model_factory = model_factory
        self._model = None

    def _get_model(self):
        if self._model is None:
            factory = self._model_factory
            if factory is None:
                try:
                    from anarcii import Anarcii
                except ImportError as error:
                    raise NumberingUnavailable(
                        "ANARCII 2.x is not installed in ChimeraX. Install the bundle dependencies "
                        "or run: devel pip install 'anarcii>=2,<3'"
                    ) from error
                factory = lambda: Anarcii(seq_type="antibody", cpu=True, verbose=False)
            self._model = factory()
        return self._model

    def number(self, named_sequences):
        model = self._get_model()
        raw_imgt = model.number(dict(named_sequences))
        outputs = {"imgt": deepcopy(raw_imgt)}
        for scheme in VALID_SCHEMES[1:]:
            outputs[scheme] = deepcopy(model.to_scheme(scheme))
        result = {name: {} for name in named_sequences}
        metadata = {}
        for scheme, raw in outputs.items():
            for name, sequence in named_sequences.items():
                item = raw.get(name) if isinstance(raw, dict) else None
                annotations, chain_type, error = normalize_result(item, len(sequence))
                result[name][scheme] = annotations
                metadata.setdefault(name, (chain_type, error))
        return result, metadata


def normalize_result(item, sequence_length):
    if not item or not isinstance(item, dict) or not item.get("numbering"):
        error = (
            item.get("error", "Could not apply antibody numbering")
            if isinstance(item, dict)
            else "Could not apply antibody numbering"
        )
        return [None] * sequence_length, None, error
    numbering = item["numbering"]
    start = int(item.get("query_start", 0))
    chain_type = item.get("chain_type")
    annotations = [None] * sequence_length
    sequence_index = start
    # ANARCII's seven regions alternate framework and CDR.  Some releases return
    # a flat numbering list, while others preserve those seven region lists.
    if numbering and _is_number_entry(numbering[0]):
        regions = [(None, numbering)]
    else:
        labels = ("FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4")
        regions = list(zip(labels, numbering))
    for region, entries in regions:
        for entry in entries:
            if not _is_number_entry(entry):
                continue
            (position, insertion), residue = entry
            if residue in ("-", None):
                continue
            if sequence_index < len(annotations):
                effective_region = region or cdr_region(
                    item.get("scheme", "imgt"), chain_type, int(position)
                )
                annotations[sequence_index] = ResidueAnnotation(
                    int(position), str(insertion).strip(), effective_region
                )
            sequence_index += 1
    return annotations, chain_type, None


def _is_number_entry(value):
    return (
        isinstance(value, (tuple, list))
        and len(value) == 2
        and isinstance(value[0], (tuple, list))
        and len(value[0]) == 2
    )


def cdr_region(scheme, chain_type, position):
    """Return the conventional CDR containing a numbered position, if any."""
    scheme = (scheme or "imgt").lower()
    chain_type = (chain_type or "").upper()
    if scheme == "imgt":
        ranges = ((27, 38, "CDR1"), (56, 65, "CDR2"), (105, 117, "CDR3"))
    elif chain_type == "H":
        if scheme == "kabat":
            ranges = ((31, 35, "CDR1"), (50, 65, "CDR2"), (95, 102, "CDR3"))
        elif scheme == "martin":
            # Martin/AbM combines the Kabat and Chothia H1 extents and uses a
            # structurally extended H2 definition.
            ranges = ((26, 35, "CDR1"), (50, 58, "CDR2"), (95, 102, "CDR3"))
        else:  # Chothia
            ranges = ((26, 32, "CDR1"), (52, 56, "CDR2"), (95, 102, "CDR3"))
    else:  # Kappa and lambda share light-chain CDR bounds in these schemes.
        ranges = ((24, 34, "CDR1"), (50, 56, "CDR2"), (89, 97, "CDR3"))
    for start, end, label in ranges:
        if start <= position <= end:
            return label
    return None


def refresh_workspace_regions(workspace):
    """Recompute CDR markup in restored sessions after boundary-table updates."""
    for row in workspace.rows:
        for scheme, annotations in row.annotations.items():
            for index, annotation in enumerate(annotations):
                if annotation is None:
                    continue
                annotations[index] = ResidueAnnotation(
                    annotation.position,
                    annotation.insertion,
                    cdr_region(scheme, row.chain_type, annotation.position),
                )
