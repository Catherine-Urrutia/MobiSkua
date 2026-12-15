import json
import pytest

from mobiskua.config import (DEFAULTS, load_project, new_genome, parse_region, save_project,
                             to_command)


def test_parse_region():
    assert parse_region("53,834-84,706") == (53834, 84706)
    assert parse_region("1000:2000") == (1000, 2000)
    assert parse_region("") == (None, None)
    with pytest.raises(ValueError):
        parse_region("abc")


def test_project_round_trip_with_relative_paths(tmp_path, phage_gbk):
    cfg = dict(DEFAULTS, genomes=[new_genome(phage_gbk, species="Poa annua")], highlight="cysH")
    out = tmp_path / "out" / "fig.svg"
    out.parent.mkdir()
    path = save_project(cfg, str(out))
    saved = json.load(open(path))
    assert saved["genomes"][0]["file"] == "../phage_a.gbk"
    assert saved["output"] == "fig.svg"
    back = load_project(path)
    assert back["genomes"][0]["file"] == phage_gbk
    assert back["highlight"] == "cysH"


def test_to_command_lists_non_default_options():
    cfg = dict(DEFAULTS, output="f.svg", highlight="cysH", between_groups=True, highlight_amg=False,
               genomes=[new_genome("a.gbk", group="G", reverse=True),
                        new_genome("b.gbk", group="G", start=5, end=90, species="Poa annua")])
    cmd = to_command(cfg)
    assert cmd.startswith("mobiskua a.gbk b.gbk -o f.svg")
    for part in ("--reverse 1", "--region 2:5-90", "--species '2:Poa annua'", "--group 1-2:G",
                 "--highlight cysH", "--no-amg", "--between-groups"):
        assert part in cmd
    assert "--palette" not in cmd


def test_old_palette_name_still_opens(tmp_path):
    from mobiskua.palettes import PALETTES, palette
    p = tmp_path / "old.mobiskua.json"
    p.write_text(json.dumps(dict(genomes=[], palette="nature")))
    assert load_project(str(p))["palette"] == "slate"
    assert palette("nature") is PALETTES["slate"] and palette("unknown") is PALETTES["slate"]
    assert all(len(v["cols"]) == 10 for v in PALETTES.values())
