"""The profile generators against the web app's JavaScript, and the profile helpers.

The reference sums and samples come from running the generators of the PV-BESS Tool's
``app.js`` in Node with the same arguments.
"""

import numpy as np
import pytest

import profiles as pf

#: Generator arguments, by the names of the reference columns.
GENERATORS = {
    "d": lambda r: pf.household_demand(2800, 2, "none", 1, r),
    "d2": lambda r: pf.household_demand(5400, 4, "heatpump", 7, r),
    "p": lambda r: pf.pv_generation(54.6, -5.93, 3.3, 35, 0, r),
    "p2": lambda r: pf.pv_generation(51.51, -0.13, 4.2, 25, -40, r),
    "e": lambda r: pf.ev_charging(7.4, 1, 25, 18, 1, r),
    "e2": lambda r: pf.ev_charging(3.6, 4.3, 11.2, 19.5, 3, r),
}

#: (column, resolution) to the JavaScript sum and samples by index.
REFERENCE = {
    ("d", 30): (5600.000000000017, {0: 0.14105024589026452, 5840: 0.3843838821341888, 8760: 0.0709458079561413, 11680: 0.46238417179369706, 17519: 0.18720186309293563}),
    ("d2", 30): (10799.999999999955, {0: 0.27031362055347946, 5840: 0.6341587716785106, 8760: 0.11743588955747691, 11680: 0.5600343261785193, 17519: 0.37687154095736536}),
    ("p", 30): (5668.418458929778, {18: 0.04648235944642132, 6357: 2.1886674250515465, 8456: 0.015801493949397078, 10584: 1.1667197944660581, 17502: 0.08231024010585777}),
    ("p2", 30): (7669.542991369595, {17: 0.08512799183991038, 6309: 1.5964681749852856, 8470: 1.9517952302935662, 10678: 1.9826592560974863, 17502: 0.04151833588678519}),
    ("e", 30): (3011.3687338375394, {84: 7.4, 6854: 7.4, 9108: 7.4, 11748: 7.4, 17513: 5.934782508842229}),
    ("e2", 30): (4903.900476284952, {86: 3.6, 5318: 3.6, 8823: 3.6, 12185: 3.6, 17519: 0.6651825639613107}),
    ("d", 60): (2800.0000000000086, {0: 0.1410291550566424, 2920: 0.43921553925581647, 4380: 0.0714632204571316, 5840: 0.4393597904957997, 8759: 0.20415579480558307}),
    ("d2", 60): (5400.000000000011, {0: 0.2704386559672895, 2920: 0.7197690572400786, 4380: 0.11813999809511706, 5840: 0.5259524216084165, 8759: 0.4064990208932807}),
    ("p", 60): (2835.471820616874, {9: 0.09045742217826001, 3184: 1.2359472316816573, 4230: 0.4939863262013113, 5296: 0.5868041905911529, 8751: 0.04135415252619099}),
    ("p2", 60): (3835.0344010390622, {8: 0.04155232415199103, 3175: 1.2585954995768538, 4253: 0.6686376657711863, 5365: 1.4866139994134886, 8751: 0.013735838066208636}),
    ("e", 60): (1505.6843669187695, {42: 7.4, 3427: 7.4, 4554: 7.4, 5874: 7.4, 8756: 6.6673912544211085}),
    ("e2", 60): (2451.950238142476, {43: 3.6, 2635: 3.6, 4411: 3.6, 6163: 3.6, 8759: 2.1325912819806567}),
}


@pytest.mark.parametrize(("column", "resolution"), sorted(REFERENCE))
def test_generators_match_the_web_app(column, resolution):
    values = GENERATORS[column](resolution)
    total, samples = REFERENCE[column, resolution]
    assert values.shape == (365 * pf.steps_per_day(resolution),)
    assert values.sum() == pytest.approx(total, rel=1e-9)
    for index, value in samples.items():
        assert values[index] == pytest.approx(value, rel=1e-9, abs=1e-12)


def test_the_random_numbers_match_the_web_app():
    draw = pf.mulberry32(42)
    assert [draw() for _ in range(5)] == [
        0.6011037519201636,
        0.44829055899754167,
        0.8524657934904099,
        0.6697340414393693,
        0.17481389874592423,
    ]


def test_the_demand_estimates_match_the_web_app():
    assert pf.estimate_annual_demand(3, "semi", "none") == 3750
    assert pf.estimate_annual_demand(5, "detached", "heatpump") == 10000
    assert pf.estimate_annual_demand(1, "apartment", "resistive") == 2890


def test_the_typical_example_is_a_year_of_three_columns():
    profile = pf.typical_example(30)
    assert profile.steps == 17520 and profile.whole_days and profile.days == 365
    assert profile.energy_kwh("demand") == pytest.approx(2800)
    assert profile.energy_kwh("pv") > 0 and profile.energy_kwh("ev") > 0


def test_the_resolution_follows_the_length_of_a_year():
    assert pf.detect_resolution(52560) == 10
    assert pf.detect_resolution(17520) == 30
    assert pf.detect_resolution(8760) == 60
    assert pf.detect_resolution(1000) is None


def test_resampling_keeps_the_energy_and_refuses_finer_steps():
    profile = pf.typical_example(30)
    hourly = pf.resample(profile, 60)
    assert hourly.steps == 8760
    for kind in pf.KINDS:
        assert hourly.energy_kwh(kind) == pytest.approx(profile.energy_kwh(kind))
    with pytest.raises(ValueError, match="Cannot resample from 30 to 10 minutes"):
        pf.resample(profile, 10)


def test_uploaded_columns_are_clipped_and_mapped():
    rows = pf.parse_csv("demand,pv,ev,extra\n1.5,-0.2,0,9\n2,1,0.5,9\n")
    assert pf.column_count(rows) == 4
    demand, pv, ev = pf.map_columns(rows, 0, 1, None)
    profile = pf.from_columns(demand, pv, ev, "upload.csv", fallback_resolution=60)
    assert profile.resolution == 60 and profile.clipped == 1
    np.testing.assert_array_equal(profile.pv, [0.0, 1.0])
    np.testing.assert_array_equal(profile.ev, [0.0, 0.0])


def test_the_operations_read_back_the_csv_the_page_writes():
    profile = pf.typical_example(60)
    demand, pv, ev, clipped = pf.read_profiles_csv(pf.to_csv(profile))
    assert clipped == 0
    for sent, read in ((profile.demand, demand), (profile.pv, pv), (profile.ev, ev)):
        np.testing.assert_allclose(read, sent, rtol=1e-5, atol=1e-9)
