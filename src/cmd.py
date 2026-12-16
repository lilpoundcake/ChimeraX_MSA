"""``abmsa`` command registration."""


def abmsa_show(session):
    from .tool import AntibodyMSATool

    return AntibodyMSATool.get_or_create(session)


def _tool(session):
    return abmsa_show(session).active_view


def abmsa_add(session, chains):
    return _tool(session).add_chains(chains)


def abmsa_import(session, path):
    return _tool(session).import_fasta(path)


def abmsa_export(session, path):
    return _tool(session).export_alignment(path)


def abmsa_remove(session, row_ids):
    return _tool(session).remove_rows(row_ids)


def abmsa_align(session):
    return _tool(session).realign()


def abmsa_diagnose(session):
    tool = _tool(session)
    area = tool.tool_window.ui_area
    message = (
        "Antibody MSA diagnostics: uiReady=%s, controls=%d, rows=%d, "
        "shown=%s, floating=%s, area=%dx%d, layoutItems=%d"
        % (
            tool.owner._ui_ready,
            tool._control_count,
            len(tool.workspace.rows),
            tool.tool_window.shown,
            tool.tool_window.floating,
            area.width(),
            area.height(),
            area.layout().count() if area.layout() else 0,
        )
    )
    session.logger.info(message)
    return message


def abmsa_scheme(session, scheme):
    return _tool(session).set_scheme(scheme)


def abmsa_color(session, mode, apply_to_structures=False):
    tool = _tool(session)
    tool.set_color_mode(mode)
    if apply_to_structures:
        tool.apply_colors_to_structures()


def abmsa_consensus(session, show=True):
    tool = _tool(session)
    tool.consensus_checkbox.setChecked(show)


def abmsa_numbers(session, show=True):
    tool = _tool(session)
    tool.hide_numbers_button.setChecked(not show)


def abmsa_scale(session, column_width):
    if not 6 <= column_width <= 80:
        from chimerax.core.errors import UserError

        raise UserError("Antibody MSA cell width must be between 6 and 80 pixels")
    tool = _tool(session)
    tool.scale_spin.setValue(column_width)


def register_abmsa_command(logger):
    from chimerax.atomic import UniqueChainsArg
    from chimerax.core.commands import (
        BoolArg,
        CmdDesc,
        EnumOf,
        IntArg,
        ListOf,
        StringArg,
        register,
    )

    register(
        "abmsa show",
        CmdDesc(synopsis="show the Antibody MSA tool"),
        abmsa_show,
        logger=logger,
    )
    register(
        "abmsa add",
        CmdDesc(
            required=[("chains", UniqueChainsArg)],
            synopsis="add structure chains to Antibody MSA",
        ),
        abmsa_add,
        logger=logger,
    )
    register(
        "abmsa import",
        CmdDesc(
            required=[("path", StringArg)],
            synopsis="import FASTA sequences into Antibody MSA",
        ),
        abmsa_import,
        logger=logger,
    )
    register(
        "abmsa export",
        CmdDesc(
            required=[("path", StringArg)],
            synopsis="export the current Antibody MSA as aligned FASTA",
        ),
        abmsa_export,
        logger=logger,
    )
    register(
        "abmsa remove",
        CmdDesc(
            required=[("row_ids", ListOf(IntArg))],
            synopsis="remove rows from Antibody MSA",
        ),
        abmsa_remove,
        logger=logger,
    )
    register(
        "abmsa align",
        CmdDesc(synopsis="realign Antibody MSA rows"),
        abmsa_align,
        logger=logger,
    )
    register(
        "abmsa diagnose",
        CmdDesc(synopsis="report Antibody MSA user-interface state"),
        abmsa_diagnose,
        logger=logger,
    )
    register(
        "abmsa scheme",
        CmdDesc(
            required=[("scheme", EnumOf(["imgt", "kabat", "chothia", "martin"]))],
            synopsis="choose antibody numbering scheme",
        ),
        abmsa_scheme,
        logger=logger,
    )
    register(
        "abmsa color",
        CmdDesc(
            required=[("mode", EnumOf(["residue", "cdr"]))],
            keyword=[("apply_to_structures", BoolArg)],
            synopsis="choose or apply Antibody MSA colors",
        ),
        abmsa_color,
        logger=logger,
    )
    register(
        "abmsa consensus",
        CmdDesc(
            optional=[("show", BoolArg)],
            synopsis="show or hide the Antibody MSA consensus row",
        ),
        abmsa_consensus,
        logger=logger,
    )
    register(
        "abmsa numbers",
        CmdDesc(
            optional=[("show", BoolArg)],
            synopsis="show or hide per-residue antibody numbers",
        ),
        abmsa_numbers,
        logger=logger,
    )
    register(
        "abmsa scale",
        CmdDesc(
            required=[("column_width", IntArg)],
            synopsis="set Antibody MSA residue-column width",
        ),
        abmsa_scale,
        logger=logger,
    )
