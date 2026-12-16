"""ChimeraX MatchMaker and Match → Align adapter."""


def structure_alignment(session, rows, reference, *, fit):
    chains = [row.chain for row in rows]
    if any(row.detached or row.chain is None or row.chain.deleted for row in rows):
        raise ValueError("Structural alignment requires a linked, open chain for every row.")
    if len({chain.structure for chain in chains}) != len(rows):
        raise ValueError("Use one chain per model for structural alignment.")

    from chimerax.match_align.make_alignment import match_to_align

    positions = {chain.structure: chain.structure.scene_position for chain in chains}
    try:
        if fit:
            from chimerax.match_maker.match import cmd_match

            ref = reference.chain
            for chain in chains:
                if chain is ref:
                    continue
                result = cmd_match(
                    session, chain.existing_residues.atoms, to=ref.existing_residues.atoms,
                    pairing="ss", show_alignment=False, start_match_align=False,
                )
                if not result:
                    raise ValueError("MatchMaker could not fit %s." % chain)
        # Use the engine directly: preserve workspace order and avoid a second viewer.
        sequences = match_to_align(session, chains, 5.0, "all", "-", False)
        aligned = [seq.characters.upper().replace(".", "-") for seq in sequences]
        if len(set(map(len, aligned))) != 1 or len(aligned) != len(rows) or any(
            text.replace("-", "") != row.sequence for row, text in zip(rows, aligned)
        ):
            raise ValueError("Structural alignment does not match the linked sequences.")
        return {str(row.row_id): text for row, text in zip(rows, aligned)}
    except Exception:
        if fit:
            for model, position in positions.items():
                model.scene_position = position
        raise
