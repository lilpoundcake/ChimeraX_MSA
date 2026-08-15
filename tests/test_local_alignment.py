from src.local_alignment import consensus, global_align, numbering_align, progressive_align
from src.workspace import ResidueAnnotation, WorkspaceRow


def test_pairwise_global_alignment_is_deterministic():
    first, second = global_align("ACDE", "ACE")
    assert first.replace("-", "") == "ACDE"
    assert second.replace("-", "") == "ACE"
    assert len(first) == len(second)


def test_progressive_alignment_stays_local_and_preserves_every_sequence():
    source = {"1": "EVQLVES", "2": "EVQLV", "3": "DIQLVES"}
    aligned = progressive_align(source)
    assert list(aligned) == list(source)
    assert len({len(sequence) for sequence in aligned.values()}) == 1
    assert {
        name: sequence.replace("-", "") for name, sequence in aligned.items()
    } == source


def test_consensus_ignores_gaps_and_breaks_ties_stably():
    assert consensus(["A-CD", "ATCD", "A-CE"]) == "ATCD"
    assert consensus(["A", "C"]) == "A"


def test_antibodies_align_by_numbering_positions_not_generic_similarity():
    first = WorkspaceRow(1, "H1", "ABC", chain_type="H")
    second = WorkspaceRow(2, "H2", "ADC", chain_type="H")
    first.annotations["kabat"] = [
        ResidueAnnotation(30), ResidueAnnotation(31), ResidueAnnotation(32)
    ]
    second.annotations["kabat"] = [
        ResidueAnnotation(30), ResidueAnnotation(31, "A"), ResidueAnnotation(32)
    ]
    aligned = numbering_align([first, second], "kabat")
    assert aligned == {"1": "AB-C", "2": "A-DC"}


def test_heavy_and_light_numbering_coordinates_are_not_equated():
    heavy = WorkspaceRow(1, "heavy", "AB", chain_type="H")
    light = WorkspaceRow(2, "light", "CD", chain_type="K")
    heavy.annotations["imgt"] = [ResidueAnnotation(1), ResidueAnnotation(2)]
    light.annotations["imgt"] = [ResidueAnnotation(1), ResidueAnnotation(2)]
    aligned = numbering_align([heavy, light], "imgt")
    assert aligned["1"] == "AB--"
    assert aligned["2"] == "--CD"


def test_unnumbered_rows_are_kept_in_a_separate_local_block():
    antibody = WorkspaceRow(1, "heavy", "AB", chain_type="H")
    antigen = WorkspaceRow(2, "antigen", "XYZ")
    antibody.annotations["imgt"] = [ResidueAnnotation(1), ResidueAnnotation(2)]
    aligned = numbering_align([antibody, antigen], "imgt")
    assert aligned["1"] == "AB---"
    assert aligned["2"] == "--XYZ"
