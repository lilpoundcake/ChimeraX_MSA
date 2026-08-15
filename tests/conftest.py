"""Allow pure bundle modules to be tested without a ChimeraX installation."""

import sys
import types
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


if "chimerax" not in sys.modules:
    chimerax = types.ModuleType("chimerax")
    core = types.ModuleType("chimerax.core")
    toolshed = types.ModuleType("chimerax.core.toolshed")

    class BundleAPI:
        pass

    toolshed.BundleAPI = BundleAPI
    chimerax.core = core
    core.toolshed = toolshed
    sys.modules.update(
        {
            "chimerax": chimerax,
            "chimerax.core": core,
            "chimerax.core.toolshed": toolshed,
        }
    )
