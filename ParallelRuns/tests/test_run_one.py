"""model_dir parametrization test — no CC3D involved, only checks which source directory
run_one() would copy from (by intercepting shutil.copytree)."""
from pathlib import Path
from unittest.mock import patch
import run_one as RO


def test_default_model_dir_is_repo_model():
    captured = {}

    def fake_copytree(src, dst, ignore=None):
        captured["src"] = Path(src)

    with patch("run_one.shutil.copytree", side_effect=fake_copytree), \
         patch("run_one.shutil.rmtree"), \
         patch("run_one._apply_overrides"), \
         patch("run_one.subprocess.run") as fake_run, \
         patch("run_one.fitness_from", return_value=None):
        fake_run.return_value.returncode = 1  # skip past the rest of run_one cheaply
        RO.run_one({}, "test_default_model_dir", keep=True)

    assert captured["src"] == RO.REPO / "Model"


def test_custom_model_dir_relative_to_repo():
    captured = {}

    def fake_copytree(src, dst, ignore=None):
        captured["src"] = Path(src)

    with patch("run_one.shutil.copytree", side_effect=fake_copytree), \
         patch("run_one.shutil.rmtree"), \
         patch("run_one._apply_overrides"), \
         patch("run_one.subprocess.run") as fake_run, \
         patch("run_one.fitness_from", return_value=None):
        fake_run.return_value.returncode = 1
        RO.run_one({}, "test_custom_model_dir", keep=True,
                   model_dir="Model/variant_rescoring")

    assert captured["src"] == RO.REPO / "Model" / "variant_rescoring"


def test_custom_model_dir_absolute():
    captured = {}

    def fake_copytree(src, dst, ignore=None):
        captured["src"] = Path(src)

    with patch("run_one.shutil.copytree", side_effect=fake_copytree), \
         patch("run_one.shutil.rmtree"), \
         patch("run_one._apply_overrides"), \
         patch("run_one.subprocess.run") as fake_run, \
         patch("run_one.fitness_from", return_value=None):
        fake_run.return_value.returncode = 1
        RO.run_one({}, "test_abs_model_dir", keep=True,
                   model_dir="/tmp/some/other/model")

    assert captured["src"] == Path("/tmp/some/other/model")


def test_set_xml_processors_patches_tag(tmp_path):
    xml_path = tmp_path / "burn_wound.xml"
    xml_path.write_text(
        '<CompuCell3D>\n'
        '  <Metadata>\n'
        '    <NumberOfProcessors>4</NumberOfProcessors>\n'
        '  </Metadata>\n'
        '</CompuCell3D>\n')
    RO._set_xml_processors(xml_path, 16)
    text = xml_path.read_text()
    assert "<NumberOfProcessors>16</NumberOfProcessors>" in text
    assert "<NumberOfProcessors>4</NumberOfProcessors>" not in text


def test_run_one_patches_processors_when_overridden():
    calls = []

    def fake_set_processors(xml_path, n):
        calls.append((Path(xml_path), n))

    with patch("run_one.shutil.copytree"), \
         patch("run_one.shutil.rmtree"), \
         patch("run_one._apply_overrides"), \
         patch("run_one._set_xml_processors", side_effect=fake_set_processors), \
         patch("run_one.subprocess.run") as fake_run, \
         patch("run_one.fitness_from", return_value=None):
        fake_run.return_value.returncode = 1
        RO.run_one({"number_of_processors": 8}, "test_processors", keep=True)

    assert len(calls) == 1
    xml_path, n = calls[0]
    assert n == 8
    assert xml_path == RO.WORKROOT / "test_processors" / "Model" / "Simulation" / "burn_wound.xml"


def test_run_one_skips_processor_patch_when_not_overridden():
    with patch("run_one.shutil.copytree"), \
         patch("run_one.shutil.rmtree"), \
         patch("run_one._apply_overrides"), \
         patch("run_one._set_xml_processors") as fake_set, \
         patch("run_one.subprocess.run") as fake_run, \
         patch("run_one.fitness_from", return_value=None):
        fake_run.return_value.returncode = 1
        RO.run_one({}, "test_no_processors", keep=True)

    fake_set.assert_not_called()
