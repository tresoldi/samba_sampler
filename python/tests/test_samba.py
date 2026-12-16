"""The Python package over the C library, on the bundled data and on a user dataset."""

import hashlib
import json
import math

import pytest
import samba_sampler as samba

LANGS = (
    "id\tname\tlatitude\tlongitude\tfamily\tgenus\tmacroarea\n"
    "a1\tA1\t50\t10\tA\tA1\tEurasia\n"
    "a2\tA2\t51\t11\tA\tA1\tEurasia\n"
    "a3\tA3\t40\t20\tA\tA2\tEurasia\n"
    "b1\tB1\t-10\t30\tB\tB1\tAfrica\n"
    "b2\tB2\t-11\t31\tB\tB2\tAfrica\n"
    "c1\tC1\t10\t-70\tC\tC1\tSouth America\n"
)
TREE = "(((a1:0.1,a2:0.1):0.4,a3:0.5):0.5,(b1:0.7,b2:0.7):0.3,c1:1.0);"


@pytest.fixture(scope="module")
def world():
    return samba.load()


@pytest.fixture()
def toy():
    return samba.Dataset(LANGS, "toy", {"t": TREE})


def test_bundle_is_complete_and_checksummed(world):
    folder = samba.bundle_path()
    manifest = json.loads((folder / "manifest.json").read_text())
    for name, digest in manifest["files"].items():
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest, name
    assert len(world) == manifest["languages"] == 7674
    assert world.trees == [m["id"] for m in manifest["models"]]
    assert world.trees[0] == "glottolog-asjp"
    assert set(manifest["flags"]) >= {"glottolog", "wals", "asjp", "grambank", "phoible", "lexibank"}


def test_one_per_genus_covers_every_genus(world):
    r = world.sample("genus", seed=1)
    genus = dict(zip(world.ids, world.column("genus")))
    assert len(r.ids) == len(set(genus.values())) == 1190
    assert len({genus[x] for x in r.ids}) == 1190


def test_same_recipe_same_sample(world):
    a = world.sample("samba-progressive", k=30, seed="paper", distance={"tree": 1, "geo": 0.5})
    b = world.sample("samba-progressive", k=30, seed="paper", distance="tree,geo*0.5")
    assert a.samples == b.samples and a.recipe == b.recipe
    assert "distance=tree,geo*0.5" in a.recipe and "seed=paper" in a.recipe
    c = world.sample("samba-progressive", k=30, seed="other", distance="tree,geo*0.5")
    assert c.ids != a.ids


@pytest.mark.parametrize("strategy", samba.STRATEGIES)
def test_every_strategy_respects_filters_and_caps(world, strategy):
    kw = {"k": 25, "seed": 3, "where": {"macroarea": "Africa"}, "require": ["grambank"], "max_per_family": 3}
    if strategy == "samba":
        kw["candidates"] = 20
    if strategy in ("grid", "perkins"):
        kw["cell"] = 3
    r = world.sample(strategy, **kw)
    area = dict(zip(world.ids, world.column("macroarea")))
    grambank = dict(zip(world.ids, world.column("grambank")))
    family = dict(zip(world.ids, world.column("family")))
    assert len(r.ids) == 25 and len(set(r.ids)) == 25
    assert all("Africa" in area[x].split(";") and grambank[x] == "1" for x in r.ids)
    counts = {}
    for x in r.ids:
        counts[family[x]] = counts.get(family[x], 0) + 1
    assert max(counts.values()) <= 3


def test_between_families(world):
    root = world.evaluate(world.sample("greedy-pd", k=60, seed=1).ids)
    forest = world.sample("greedy-pd", k=60, seed=1, between=0)
    assert root["families"] == 60
    assert world.evaluate(forest.ids)["families"] < 30
    assert "between=0" in forest.recipe
    e = world.evaluate(forest.ids, between=0)
    assert e["pd"] >= world.evaluate(world.sample("genus", k=60, seed=1).ids, between=0)["pd"]
    with pytest.raises(samba.SambaError):
        world.sample("greedy-pd", k=5, between=-1)


def test_several_samples(world):
    r = world.sample("random", k=10, samples=5, seed=9)
    assert len(r) == 5 and all(len(s) == 10 for s in r)
    assert len({tuple(s) for s in r}) == 5


def test_evaluate(world):
    r = world.sample("genus", k=100, seed=2)
    e = world.evaluate(r.ids, baseline=200, seed=2)
    assert e["size"] == 100 and e["genera"] == 100 and e["genus_duplicates"] == 0
    assert e["genus_coverage"] == pytest.approx(100 / 1190)
    assert e["genus_coverage_percentile"] > 0.99
    assert e["pd"] > 0 and e["geo_mean_km"] > 0
    assert 0 <= e["score_percentile"] <= 1


def test_within_families(world):
    # one per family: no pair within a family; a random sample has many, all closer than across families
    one = world.evaluate(world.sample("family", k=100, seed=1).ids, distance="tree")
    assert math.isnan(one["mpd_within"]) and math.isnan(one["score_within"])
    e = world.evaluate(world.sample("random", k=100, seed=1).ids, distance="tree")
    assert 0 < e["mpd_within"] < e["mpd"]
    assert 0 < e["score_within"] < e["score"]


def test_errors(world):
    with pytest.raises(samba.SambaError) as exc:
        world.sample("random", k=10, where={"macroarea": "Atlantis"})
    assert exc.value.status == "infeasible request"
    with pytest.raises(samba.SambaError):
        world.sample("nonsense", k=3)
    with pytest.raises(samba.SambaError):
        world.sample("random", k=3, colour="blue")
    with pytest.raises(samba.SambaError):
        world.evaluate(["notalanguage"])
    with pytest.raises(TypeError):
        world.sample("random", k=True)


def test_user_dataset(toy):
    assert toy.trees == ["t"] and len(toy) == 6
    r = toy.sample("greedy-pd", k=3, seed=1)
    fams = {x[0] for x in r.ids}
    assert fams == {"a", "b", "c"}
    e = toy.evaluate(["a1", "b1", "c1"])
    assert e["pd"] == pytest.approx(3.0)  # a1 0.1 + 0.4 + 0.5; b1 0.7 + 0.3; c1 1.0
    toy.add_matrix("walk", "a1\ta2\t1\na1\tb1\t10\n")
    r = toy.sample("maxmin", k=2, distance="matrix:walk", ids=["a1", "a2", "b1"], seed=1)
    assert set(r.ids) <= {"a1", "a2", "b1"}


def test_user_dataset_from_files(tmp_path):
    (tmp_path / "l.tsv").write_text(LANGS)
    (tmp_path / "t.nwk").write_text(TREE)
    ds = samba.Dataset.from_files(tmp_path / "l.tsv", trees={"t": tmp_path / "t.nwk"})
    assert ds.label == "l.tsv"
    assert len(ds.sample("family", seed=1).ids) == 3


def test_platform_independent_primitives():
    assert samba.great_circle_km(59.8586, 17.6389, -33.8688, 151.2093) == 15599.763981533932
    assert samba._native.random_stream(0, 2) == [0x99EC5F36CB75F2B4, 0xBF6E1F784956452A]


def test_golden_samples(world):
    """Fixed samples: they must come out the same on every platform and in every binding."""
    golden = json.loads((samba.bundle_path().parent.parent / "tests" / "golden" / "samples.json").read_text())
    for case in golden["cases"]:
        r = world.sample(**case["params"])
        assert r.samples == case["samples"], case["params"]
        assert r.recipe == case["recipe"]


def test_quota_allocation(world):
    """Shares of k by stratum: in proportion to genera, languages or equally, after a minimum."""
    area = {i: a.split(";")[0] for i, a in zip(world.ids, world.column("macroarea"), strict=True)}
    genus = dict(zip(world.ids, world.column("genus"), strict=True))

    def shares(**kw):
        r = world.sample("quota", k=60, seed=1, **kw)
        out: dict[str, int] = {}
        for x in r.ids:
            out[area[x]] = out.get(area[x], 0) + 1
        return out, r

    equal, _ = shares(allocation="equal")
    assert sorted(equal.values()) == [10] * 6
    _, r = shares()
    for a in set(area.values()):  # one per genus while a stratum's genera last (a genus can span two)
        inside = [genus[x] for x in r.ids if area[x] == a]
        assert len(set(inside)) == len(inside)
    floor, _ = shares(allocation="languages", quota_min=8)
    assert min(floor.values()) >= 8
    with pytest.raises(samba.SambaError, match="quota_min"):
        world.sample("quota", k=10, quota_min=2)


def test_overlap_control(world):
    r = world.sample("family", k=50, samples=5, seed=2, max_uses=1)
    flat = [x for s in r.samples for x in s]
    assert len(flat) == 250 and len(set(flat)) == 250


def test_weighted_by_family_reaches_more_families(world):
    family = dict(zip(world.ids, world.column("family"), strict=True))
    by_family = world.sample("weighted", k=100, seed=4, weighting="family").ids
    plain = world.sample("random", k=100, seed=4).ids
    assert len({family[x] for x in by_family}) > len({family[x] for x in plain}) + 30


def _gm_world():
    """Miestamo, Bakker & Arppe (2016: 257, Table 2): genera per Dryer area, three languages each."""
    genera = {"Africa": 74, "Eurasia": 43, "Southeast Asia & Oceania": 66, "Australia-New Guinea": 140,
              "North America": 92, "South America": 106}
    rows = ["id\tgenus\tfamily\tdryer_area"]
    for k, (area, g) in enumerate(genera.items()):
        rows += [f"a{k}g{i}_{j}\ta{k}g{i}\ta{k}f{i % 7}\t{area}" for i in range(g) for j in range(3)]
    return list(genera), samba.Dataset("\n".join(rows) + "\n")


@pytest.mark.parametrize(("n", "table"), [
    (50, [7, 4, 6, 13, 9, 10]), (100, [14, 8, 13, 27, 18, 20]), (150, [21, 12, 19, 40, 27, 30]),
    (200, [28, 17, 25, 54, 35, 41]), (300, [43, 25, 38, 81, 53, 61]), (400, [57, 33, 51, 108, 71, 81]),
    (500, [71, 42, 64, 135, 89, 102]), (600, [85, 50, 76, 161, 106, 122])])
def test_gm_shares_match_miestamo_table_2(n, table):
    """Equal wherever the table sums to n; elsewhere their rounding misses n and ours is off by one area."""
    areas, ds = _gm_world()
    area = dict(zip(ds.ids, ds.column("dryer_area"), strict=True))
    genus = dict(zip(ds.ids, ds.column("genus"), strict=True))
    family = dict(zip(ds.ids, ds.column("family"), strict=True))
    r = ds.sample("gm", k=n, seed=1)
    got = [sum(area[x] == a for x in r.ids) for a in areas]
    assert sum(got) == n
    if sum(table) == n:
        assert got == table
    else:
        assert sum(abs(a - b) for a, b in zip(got, table, strict=True)) == abs(sum(table) - n)
    assert len({genus[x] for x in r.ids}) == min(n, 521)  # one per genus while genera last
    # families in rotation: within an area, no family gives a second genus before each has given one
    for a in areas:
        fams = [family[x] for x in r.ids if area[x] == a]
        counts = {f: fams.count(f) for f in set(fams)}
        assert max(counts.values()) - min(counts.values()) <= 1 or len(counts) == 7


def test_dv_and_gm_on_the_world(world):
    family = dict(zip(world.ids, world.column("family"), strict=True))
    r = world.sample("dv", k=100, seed=1)
    assert len({family[x] for x in r.ids}) == 100  # fewer than the stocks: one from each of k stocks
    r = world.sample("dv", k=1000, seed=1)
    assert len(set(r.ids)) == 1000
    r = world.sample("gm", k=100, seed=1, genus="wals_genus", require="wals")
    assert len(r.ids) == 100


def test_dryer_test(world):
    r = world.sample("gm", k=200, seed=3, require="grambank")
    e = world.evaluate(r.ids, test="grambank")
    assert e["dryer_areas"] == 6 and e["dryer_conforming"] == 6 and e["dryer_p"] == 1 / 64
    assert e["dryer_proportion"] == 1.0
    with pytest.raises(samba.SambaError, match="no column"):
        world.evaluate(r.ids, test="nothing")
