"""Dependency-free, deterministic local progressive multiple alignment."""

from collections import Counter


def consensus(aligned_sequences):
    """Return the majority non-gap residue in each alignment column."""
    sequences = list(aligned_sequences)
    if not sequences:
        return ""
    width = max(map(len, sequences))
    result = []
    for column in range(width):
        counts = Counter(
            sequence[column]
            for sequence in sequences
            if column < len(sequence) and sequence[column] != "-"
        )
        if not counts:
            result.append("-")
            continue
        # Stable alphabetical tie breaking makes sessions and tests reproducible.
        result.append(min(counts, key=lambda residue: (-counts[residue], residue)))
    return "".join(result)


def global_align(first, second, *, match=2, mismatch=-1, gap=-2):
    """Needleman-Wunsch pairwise alignment used by the progressive aligner."""
    rows, columns = len(first) + 1, len(second) + 1
    scores = [[0] * columns for _ in range(rows)]
    trace = [[None] * columns for _ in range(rows)]
    for i in range(1, rows):
        scores[i][0], trace[i][0] = i * gap, "U"
    for j in range(1, columns):
        scores[0][j], trace[0][j] = j * gap, "L"
    for i in range(1, rows):
        for j in range(1, columns):
            diagonal = scores[i - 1][j - 1] + (
                match if first[i - 1] == second[j - 1] else mismatch
            )
            up = scores[i - 1][j] + gap
            left = scores[i][j - 1] + gap
            best = max(diagonal, up, left)
            scores[i][j] = best
            trace[i][j] = "D" if diagonal == best else ("U" if up == best else "L")
    aligned_first, aligned_second = [], []
    i, j = len(first), len(second)
    while i or j:
        direction = trace[i][j]
        if direction == "D":
            aligned_first.append(first[i - 1])
            aligned_second.append(second[j - 1])
            i, j = i - 1, j - 1
        elif direction == "U":
            aligned_first.append(first[i - 1])
            aligned_second.append("-")
            i -= 1
        else:
            aligned_first.append("-")
            aligned_second.append(second[j - 1])
            j -= 1
    return "".join(reversed(aligned_first)), "".join(reversed(aligned_second))


def progressive_align(named_sequences):
    """Align named sequences locally by progressively extending a profile."""
    items = list(named_sequences.items())
    if not items:
        return {}
    profile = {items[0][0]: items[0][1]}
    for name, sequence in items[1:]:
        profile_consensus = consensus(profile.values())
        aligned_consensus, aligned_new = global_align(profile_consensus, sequence)
        expanded = {key: [] for key in profile}
        old_column = 0
        for character in aligned_consensus:
            if character == "-":
                for key in expanded:
                    expanded[key].append("-")
            else:
                for key, old_sequence in profile.items():
                    expanded[key].append(old_sequence[old_column])
                old_column += 1
        profile = {key: "".join(value) for key, value in expanded.items()}
        profile[name] = aligned_new
    return profile


def numbering_align(rows, scheme):
    """Align antibody rows by ANARCII positions and unnumbered rows separately.

    Position keys include chain type, preventing scientifically invalid alignment
    of identically numbered heavy- and light-chain residues.
    """
    numbered, unnumbered = [], []
    for row in rows:
        annotations = row.annotations.get(scheme, ())
        if any(annotation is not None for annotation in annotations):
            keys = []
            for index in range(len(row.sequence)):
                annotation = annotations[index] if index < len(annotations) else None
                if annotation is None:
                    key = ("private", row.row_id, index)
                else:
                    key = (
                        "numbered",
                        row.chain_type or "?",
                        annotation.position,
                        annotation.insertion,
                    )
                keys.append(key)
            numbered.append((row, keys))
        else:
            unnumbered.append(row)

    ordered_keys = _merge_position_orders([keys for _row, keys in numbered])
    position_index = {key: index for index, key in enumerate(ordered_keys)}
    unnumbered_alignment = progressive_align(
        {str(row.row_id): row.sequence for row in unnumbered}
    )
    unnumbered_width = max(map(len, unnumbered_alignment.values()), default=0)
    output = {}
    for row, keys in numbered:
        characters = ["-"] * len(ordered_keys)
        for key, residue in zip(keys, row.sequence):
            characters[position_index[key]] = residue
        output[str(row.row_id)] = "".join(characters) + "-" * unnumbered_width
    numbered_width = len(ordered_keys)
    for row in unnumbered:
        output[str(row.row_id)] = "-" * numbered_width + unnumbered_alignment[
            str(row.row_id)
        ]
    return output


def _merge_position_orders(orders):
    """Stable topological union preserving ANARCII's per-sequence insertion order."""
    edges, indegree, first_seen = {}, {}, {}
    serial = 0
    for order in orders:
        for key in order:
            if key not in first_seen:
                first_seen[key], serial = serial, serial + 1
                edges[key], indegree[key] = set(), 0
        for before, after in zip(order, order[1:]):
            if after not in edges[before]:
                edges[before].add(after)
                indegree[after] += 1
    ready = sorted((key for key, degree in indegree.items() if degree == 0), key=first_seen.get)
    merged = []
    while ready:
        key = ready.pop(0)
        merged.append(key)
        for following in sorted(edges[key], key=first_seen.get):
            indegree[following] -= 1
            if indegree[following] == 0:
                ready.append(following)
                ready.sort(key=first_seen.get)
    if len(merged) != len(indegree):
        raise ValueError("inconsistent antibody numbering order")
    return merged
