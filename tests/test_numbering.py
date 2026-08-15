from src.numbering import (
    NumberingEngine,
    cdr_region,
    normalize_result,
    refresh_workspace_regions,
)
from src.workspace import AlignmentWorkspace, ResidueAnnotation


def test_flat_anarcii_result_maps_query_offset_and_insertions():
    item = {
        "scheme": "kabat",
        "chain_type": "H",
        "query_start": 1,
        "numbering": [((31, " "), "A"), ((31, "A"), "G"), ((36, " "), "S")],
    }
    annotations, chain_type, error = normalize_result(item, 5)
    assert error is None and chain_type == "H"
    assert annotations[0] is None
    assert annotations[1].label == "31"
    assert annotations[2].label == "31A"
    assert annotations[2].region == "CDR1"
    assert annotations[3].region is None


def test_nested_seven_region_result_preserves_region_names():
    item = {
        "scheme": "imgt",
        "chain_type": "K",
        "query_start": 0,
        "numbering": [
            [((1, " "), "A")],
            [((27, " "), "C")],
            [((39, " "), "D")],
            [((56, " "), "E")],
            [((66, " "), "F")],
            [((105, " "), "G")],
            [((118, " "), "H")],
        ],
    }
    annotations, _, _ = normalize_result(item, 7)
    assert [a.region for a in annotations] == [
        "FR1",
        "CDR1",
        "FR2",
        "CDR2",
        "FR3",
        "CDR3",
        "FR4",
    ]


def test_numbering_engine_caches_one_inference_and_all_schemes():
    class FakeModel:
        calls = 0

        def __init__(self):
            self.base = None

        def number(self, seqs):
            self.calls += 1
            self.base = {
                name: {
                    "scheme": "imgt",
                    "chain_type": "H",
                    "query_start": 0,
                    "numbering": [((27, " "), sequence[0])],
                }
                for name, sequence in seqs.items()
            }
            return self.base

        def to_scheme(self, scheme):
            output = {}
            for name, item in self.base.items():
                converted = dict(item)
                converted["scheme"] = scheme
                converted["numbering"] = [
                    ((31 if scheme == "kabat" else 26, " "), item["numbering"][0][1])
                ]
                output[name] = converted
            return output

    model = FakeModel()
    engine = NumberingEngine(lambda: model)
    annotations, metadata = engine.number({"1": "A"})
    assert model.calls == 1
    assert set(annotations["1"]) == {"imgt", "kabat", "chothia", "martin"}
    assert annotations["1"]["imgt"][0].region == "CDR1"
    assert annotations["1"]["kabat"][0].region == "CDR1"
    assert metadata["1"] == ("H", None)


def test_cdr_boundaries_are_chain_and_scheme_specific():
    assert cdr_region("imgt", "H", 105) == "CDR3"
    assert cdr_region("kabat", "H", 35) == "CDR1"
    assert cdr_region("chothia", "H", 35) is None
    assert cdr_region("martin", "K", 89) == "CDR3"


def test_martin_heavy_markup_uses_abm_extents():
    assert cdr_region("martin", "H", 26) == "CDR1"
    assert cdr_region("martin", "H", 35) == "CDR1"
    assert cdr_region("martin", "H", 36) is None
    assert cdr_region("martin", "H", 50) == "CDR2"
    assert cdr_region("martin", "H", 58) == "CDR2"
    assert cdr_region("martin", "H", 59) is None
    assert cdr_region("martin", "H", 95) == "CDR3"
    assert cdr_region("martin", "H", 102) == "CDR3"


def test_martin_light_markup_matches_light_chain_extents():
    assert cdr_region("martin", "K", 24) == "CDR1"
    assert cdr_region("martin", "L", 34) == "CDR1"
    assert cdr_region("martin", "K", 50) == "CDR2"
    assert cdr_region("martin", "L", 56) == "CDR2"
    assert cdr_region("martin", "K", 89) == "CDR3"
    assert cdr_region("martin", "L", 97) == "CDR3"


def test_restored_martin_markup_is_migrated_to_correct_boundaries():
    workspace = AlignmentWorkspace()
    row, _ = workspace.add_row("heavy", "AB", chain_type="H")
    row.annotations["martin"] = [
        ResidueAnnotation(35, region=None),
        ResidueAnnotation(58, region=None),
    ]
    refresh_workspace_regions(workspace)
    assert [annotation.region for annotation in row.annotations["martin"]] == [
        "CDR1",
        "CDR2",
    ]
