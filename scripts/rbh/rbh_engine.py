#!/usr/bin/env python3
"""Import the REAL vg-anchors read-based-het engine without dragging in its dependencies.

WHY A SHIM AND NOT A REIMPLEMENTATION
-------------------------------------
`vg_anchors/assembler/het_generator.py` is ~900 lines of production-hardened code: abPOA driving,
het-column calling, indel-run detection, the 0-bp SV breakpoint branch, MSA-column -> read-coordinate
conversion, and two passes of overlap resolution. Every one of those is a place a rewrite would
silently diverge, and two of them (the 0-bp span overlap test, the dominant-cause status attribution)
exist only because a real run crashed or lied. So this module borrows the engine verbatim.

WHY IT NEEDS A SHIM AT ALL
--------------------------
het_generator has exactly two non-stdlib imports:

    from assembler.config import settings      <- NEVER READ. Vestigial; grep says zero uses.
    from assembler.helpers import snarl_sort_key

and `assembler.helpers` imports BioPython at module scope, which is NOT installed in either python
on this cluster. So importing het_generator the normal way fails on `Bio`, for a dependency the
engine does not actually use.

Rather than install BioPython (a dependency we would then have to keep) or edit vg-anchors (a repo
we do not own here), this injects the two modules into sys.modules first:

  * `assembler.config`  -> a stub carrying an inert `settings` object. _assert_settings_unused()
    re-checks that het_generator's source really never touches it, so if vg-anchors later starts
    reading settings this fails loudly at import instead of running with silent defaults.
  * `assembler.helpers` -> the REAL `snarl_sort_key`, extracted by slicing it out of helpers.py's
    source and exec'ing just that function. Copy-pasting it would be a second source of truth that
    drifts; slicing keeps vg-anchors authoritative.

`assembler` itself is a real package pointing at the real directory, so `assembler.het_generator`
still loads from disk unmodified.
"""

import os
import re
import sys
import types

# vg_anchors/assembler, resolved from this file so the script works from any cwd.
# From VG_ANCHORS_ROOT: a checkout of https://github.com/shlokanegi/vg_anchors (the workflow sets it from
# config.yaml: vg_anchors_root).
VG_ANCHORS_ROOT = os.environ.get("VG_ANCHORS_ROOT", "")
if not VG_ANCHORS_ROOT:
    sys.exit("VG_ANCHORS_ROOT is not set: point it at a checkout of https://github.com/shlokanegi/vg_anchors "
             "(config.yaml: vg_anchors_root)")
_ASSEMBLER_DIR = os.path.join(VG_ANCHORS_ROOT, "assembler")


def _assert_settings_unused(het_generator_src):
    """Fail loudly if het_generator ever starts reading `settings`.

    The stub we inject is inert, so a future vg-anchors change that reads a setting would silently
    get an AttributeError at best and a wrong default at worst. Checking the source at import time
    turns that into an immediate, explicable failure.
    """
    hits = [ln for ln in het_generator_src.splitlines()
            if re.search(r"\bsettings\s*\.", ln) and not ln.lstrip().startswith("#")]
    if hits:
        raise RuntimeError(
            "het_generator.py now reads `settings`, which this shim stubs out:\n  "
            + "\n  ".join(hits[:5])
            + "\nThe shim must be taught to supply those values (load the real config.ini) "
              "before this engine can be reused."
        )


def _extract_snarl_sort_key(helpers_src):
    """Return the real snarl_sort_key, exec'd out of helpers.py without running its imports."""
    start = helpers_src.index("def snarl_sort_key")
    end = helpers_src.index("def snarl_family_root")
    ns = {"_SNARL_ID_LEADING_INT": re.compile(r"^(\d+)")}
    exec(helpers_src[start:end], ns)  # noqa: S102 - slicing a known function out of a known file
    return ns["snarl_sort_key"]


def _install():
    if "assembler.het_generator" in sys.modules:
        return sys.modules["assembler.het_generator"]

    if not os.path.isdir(_ASSEMBLER_DIR):
        raise RuntimeError(
            f"vg-anchors assembler dir not found: {_ASSEMBLER_DIR}\n"
            f"Set VG_ANCHORS_ROOT to the vg_anchors checkout."
        )

    pkg = sys.modules.get("assembler")
    if pkg is None:
        pkg = types.ModuleType("assembler")
        pkg.__path__ = [_ASSEMBLER_DIR]
        sys.modules["assembler"] = pkg

    cfg = types.ModuleType("assembler.config")

    class _InertSettings:
        def __getattr__(self, name):
            raise AttributeError(
                f"het_generator read settings.{name}, but this shim injects an inert settings "
                f"object (see rbh_engine.__doc__). Supply the real config if this is needed."
            )

    cfg.settings = _InertSettings()
    sys.modules["assembler.config"] = cfg

    with open(os.path.join(_ASSEMBLER_DIR, "helpers.py")) as fh:
        helpers_src = fh.read()
    hlp = types.ModuleType("assembler.helpers")
    hlp.snarl_sort_key = _extract_snarl_sort_key(helpers_src)
    sys.modules["assembler.helpers"] = hlp

    with open(os.path.join(_ASSEMBLER_DIR, "het_generator.py")) as fh:
        _assert_settings_unused(fh.read())

    import importlib
    return importlib.import_module("assembler.het_generator")


het_generator = _install()

# The engine entry points this package uses. Imported by name so a vg-anchors rename fails here,
# at import, rather than deep inside a 3-hour run.
find_read_based_hets = het_generator.find_read_based_hets
resolve_site_overlaps_by_coverage = het_generator._resolve_site_overlaps_by_coverage
snarl_sort_key = sys.modules["assembler.helpers"].snarl_sort_key

__all__ = [
    "het_generator",
    "find_read_based_hets",
    "resolve_site_overlaps_by_coverage",
    "snarl_sort_key",
]
