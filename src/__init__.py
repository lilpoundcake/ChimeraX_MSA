"""ChimeraX Antibody MSA bundle entry point."""

from chimerax.core.toolshed import BundleAPI


class _AntibodyMSABundleAPI(BundleAPI):
    api_version = 1

    @staticmethod
    def start_tool(session, bundle_info, tool_info):
        from .tool import AntibodyMSATool

        return AntibodyMSATool.get_or_create(session, tool_info.name)

    @staticmethod
    def register_command(bundle_info, command_info, logger):
        from .cmd import register_abmsa_command

        register_abmsa_command(logger)

    @staticmethod
    def get_class(class_name):
        if class_name == "AntibodyMSATool":
            from .tool import AntibodyMSATool

            return AntibodyMSATool
        raise ValueError("Unknown class name %r" % class_name)


bundle_api = _AntibodyMSABundleAPI()
