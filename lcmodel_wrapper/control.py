####################################################################################################
#                                            control.py                                            #
####################################################################################################
#                                                                                                  #
# Authors: J. P. Merkofer (j.p.merkofer@tue.nl)                                                    #
#                                                                                                  #
# Created: 26/06/26                                                                                #
#                                                                                                  #
# Purpose: Generation and adjustment of LCModel control files. A control file is a list of         #
#          "key=value" lines wrapped in "$LCMODL ... $END". See the LCModel manual for the full    #
#          parameter reference: http://s-provencher.com/pub/LCModel/manual/manual.pdf              #
#                                                                                                  #
####################################################################################################

import os
import re
from typing import List, Optional, Tuple


# the lipids, macromolecules and creatine CH2 correction LCModel simulates and adds to
# every basis set unless told otherwise (manual, Sec 11.7)
SIMULATED = ["Lip13a", "Lip13b", "Lip09", "Lip20",
             "MM09", "MM12", "MM14", "MM17", "MM20",
             "-CrCH2", "CrCH2"]


#********************#
#   ignore presets   #
#********************#
def resolve_ignore(ignore) -> Optional[List[str]]:
    """None leaves the omitted metabolites to LCModel, or to the control file given."""
    if ignore is None:
        return None
    if isinstance(ignore, str):
        if ignore.lower() == "simulated":
            return list(SIMULATED)
        if ignore.lower() == "none":
            return []
        raise ValueError(
            "Unknown ignore preset. Use 'simulated', 'none', or a list of metabolite names."
        )
    if isinstance(ignore, (list, tuple)):
        return list(ignore)
    raise ValueError("ignore must be a list of metabolite names or a preset string.")


def _omit_lines(ignore: Optional[List[str]]) -> List[str]:
    if ignore is None:
        return []
    return [f"nomit={len(ignore)}"] + [f"chomit({i + 1})='{m}'" for i, m in enumerate(ignore)]


#*************************#
#   build a control set   #
#*************************#
def build_control(path2basis: str, n_points: int, bandwidth: float, central_freq: float,
                  ppmlim: Tuple[float, float] = (0.5, 4.2), ignore=None,
                  dows: bool = False) -> List[str]:
    """Create a default LCModel control file as a list of lines."""
    return [
        "$LCMODL",
        f"nunfil={n_points}",                 # data points
        f"deltat={1.0 / bandwidth}",          # dwell time
        f"hzpppm={central_freq}",             # field strength in MHz
        f"ppmst={ppmlim[1]}",
        f"ppmend={ppmlim[0]}",
        f"dows={'T' if dows else 'F'}",       # water scaling
        "neach=99",                           # plot each metabolite fit
        f"filbas='{os.path.abspath(path2basis)}'",
        "filraw='example.raw'",
        "filps='example.ps'",
        "filcoo='example.coord'",
        "filh2o='example.h2o'",
        "lcoord=9",                           # 9 -> write coord file
        *_omit_lines(resolve_ignore(ignore)),
        "namrel='Cr+PCr'",
        "$END",
    ]


#**************************#
#   load + override file   #
#**************************#
def load_control(control_path: str, path2basis: Optional[str] = None,
                 ppmlim: Optional[Tuple[float, float]] = None, ignore=None) -> List[str]:
    """Read an existing control file as it is written, but for what is given: the basis
    set, the ppm limits and the ignored metabolites."""
    ignore = resolve_ignore(ignore)
    with open(control_path, "r") as fh:
        control = [line for line in fh.read().splitlines()
                   if ignore is None or not line.startswith(("chomit(", "nomit="))]

    if path2basis is not None:
        set_key(control, "filbas", f"'{os.path.abspath(path2basis)}'")
    if ppmlim is not None:
        set_key(control, "ppmst", ppmlim[1])
        set_key(control, "ppmend", ppmlim[0])
    for line in _omit_lines(ignore):
        key, _, value = line.partition("=")
        set_key(control, key, value)
    return control


#********************#
#   set parameters   #
#********************#
def set_params(control: List[str], params: dict) -> List[str]:
    """Set each of *params* in place, written as LCModel's namelist expects.

    Strings are quoted unless they already are, and booleans become T or F; anything
    else is written as it is.
    """
    for key, value in params.items():
        if isinstance(value, bool):
            value = "T" if value else "F"
        elif isinstance(value, str) and not value.startswith("'"):
            value = f"'{value}'"
        set_key(control, key, value)
    return control


#**********************#
#   a key's own line   #
#**********************#
def _assigning(key: str) -> "re.Pattern":
    """A line that sets *key*: LCModel's namelist ignores case and the spaces around "=",
    and a line may end in a comma, as the control files LCModel's own GUI writes
    (" FILBAS='...'") do."""
    return re.compile(rf"\s*{re.escape(key)}\s*=\s*(.*?)\s*,?\s*", re.IGNORECASE)


#*********************************#
#   read a key of a control set   #
#*********************************#
def get_key(control: List[str], key: str) -> Optional[str]:
    """The value of "key=value" as written, without its quotes; None where it is not set."""
    values = [found.group(1).strip("'\"") for found in map(_assigning(key).fullmatch, control)
              if found]
    return values[-1] if values else None          # the namelist's last word on it stands


#************************#
#   basis a file names   #
#************************#
def basis_of(control_path: str) -> str:
    """The basis set a control file fits with (its filbas)."""
    with open(control_path, "r") as fh:
        basis = get_key(fh.read().splitlines(), "filbas")
    if basis is None:
        raise ValueError(f"{control_path} names no basis set (filbas): give one")
    return basis


#********************************#
#   set a key in a control set   #
#********************************#
def set_key(control: List[str], key: str, value) -> List[str]:
    """Set "key=value" in place, where the namelist's last word on it is; insert before
    "$END" (or append) if the key is absent."""
    for i in reversed(range(len(control))):
        if _assigning(key).fullmatch(control[i]):
            control[i] = f"{key}={value}"
            return control
    end = next((i for i, line in enumerate(control) if line.strip() == "$END"), len(control))
    control.insert(end, f"{key}={value}")
    return control
