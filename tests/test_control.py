####################################################################################################
#                                         test_control.py                                          #
####################################################################################################
#                                                                                                  #
# Purpose: Extra control parameters: written in LCModel's namelist syntax, and kept whichever      #
#          way the control is made, including when it is rebuilt once the data is known. Omitted   #
#          metabolites are LCModel's or the control file's own unless given.                       #
#                                                                                                  #
####################################################################################################

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.realpath(__file__))))

from lcmodel_wrapper import PyLCModel, binaries
from lcmodel_wrapper.control import basis_of, build_control, get_key, load_control, set_params

_BASIS = (Path(__file__).resolve().parent.parent / "example_data" / "2016_fitting_challenge"
          / "basisset_LCModel" / "press3T_30ms.BASIS")


#************#
#   syntax   #
#************#
def test_params_are_written_as_the_namelist_expects():
    control = set_params(build_control("x.basis", 2048, 4000.0, 123.2),
                         {"nuse1": 2, "chuse1(1)": "NAA", "dows": True, "namrel": "'Cr'"})

    assert "nuse1=2" in control and "chuse1(1)='NAA'" in control
    assert "dows=T" in control and "namrel='Cr'" in control
    assert control[-1] == "$END"


#**************#
#   omitting   #
#**************#
def test_lcmodel_chooses_what_to_omit_unless_told(tmp_path):
    built = build_control("x.basis", 2048, 4000.0, 123.2)
    assert not any(line.startswith(("nomit", "chomit")) for line in built)
    assert "chomit(1)='Lip13a'" in build_control("x.basis", 2048, 4000.0, 123.2,
                                                 ignore="simulated")

    study = tmp_path / "study.control"
    study.write_text("$LCMODL\nnomit=1\nchomit(1)='Lac'\n$END\n")
    assert "chomit(1)='Lac'" in load_control(str(study), "x.basis", (0.5, 4.2))
    assert "nomit=0" in load_control(str(study), "x.basis", (0.5, 4.2), ignore="none")


#*************#
#   rebuilt   #
#*************#
def _binary():
    try:
        return binaries.resolve_executable(allow_download=False, allow_build=False)
    except Exception:                          # noqa: BLE001 - any failure means absent
        return None


@pytest.mark.skipif(not _BASIS.exists() or _binary() is None,
                    reason="needs the challenge basis and a cached LCModel binary")
def test_params_survive_the_control_being_rebuilt():
    """The control is rebuilt from the data at fit time; the params must outlive that."""
    engine = PyLCModel(str(_BASIS), params={"chuse1(1)": "NAA"},
                       allow_download=False, allow_build=False, allow_docker=False)

    assert "chuse1(1)='NAA'" in engine.control
    engine.sample_points += 1                  # as a different acquisition would
    assert "chuse1(1)='NAA'" in engine._build_control()


#************************#
#   a study's own file   #
#************************#
def test_a_control_file_keeps_its_basis_and_range_unless_given(tmp_path):
    """As LCModel's own GUI writes one: a space ahead, capitals, a comma behind."""
    study = tmp_path / "study.control"
    study.write_text(" $LCMODL\n FILBAS='/study/press.basis'\n PPMST=4.0\n PPMEND=0.2,\n $END\n")

    kept = load_control(str(study))
    assert basis_of(str(study)) == get_key(kept, "filbas") == "/study/press.basis"
    assert (get_key(kept, "ppmst"), get_key(kept, "ppmend")) == ("4.0", "0.2")

    given = load_control(str(study), "x.basis", (0.5, 4.2))
    assert get_key(given, "filbas") == os.path.abspath("x.basis")
    assert (get_key(given, "ppmst"), get_key(given, "ppmend")) == ("4.2", "0.5")
    assert len(given) == 5, "set where the file sets them, not added beside"


#***************************#
#   a file for other data   #
#***************************#
@pytest.mark.skipif(not _BASIS.exists() or _binary() is None,
                    reason="needs the challenge basis and a cached LCModel binary")
def test_a_control_file_for_other_data_is_refused_and_what_it_leaves_out_filled(tmp_path):
    """LCModel reads nunfil, deltat and hzpppm from the file: made for other data, it would
    fit that data wrong without a word."""
    study = tmp_path / "study.control"
    study.write_text(f"$LCMODL\nfilbas='{_BASIS}'\nnunfil=4096\nhzpppm=123.2\n$END\n")
    engine = PyLCModel(control=str(study), allow_download=False, allow_build=False,
                       allow_docker=False)
    assert engine.path2basis == str(_BASIS), "the basis set the file names"

    with pytest.raises(ValueError, match="nunfil=4096, the data 2048"):
        engine._check_template(2048, 2.5e-4, 123.2)
    engine._check_template(4096, 2.5e-4, 123.25)          # within a rounded frequency
    assert get_key(engine.control, "deltat") == "0.00025", "left out, so the data's"
