"""OPUS parser on a synthetic report (format of an NGS OPUS-RS e-mail; values invented)."""

import pytest

from demeval.opus import parse_reports, to_gcp_table

SAMPLE = """
Monument ID: TEST1 (Rapid Static Solution)
Description: synthetic example
                              NGS OPUS-RS SOLUTION REPORT
                              ========================
 USER: someone@example.org                       DATE: January 01, 2025
RINEX FILE: test001a.25o                             TIME: 01:00:00 UTC
SOFTWARE: rsgps 1.38 RS292.prl 1.99.3               START: 2025/01/01 00:00:00
EPHEMERIS: igr00000.eph [rapid]                      STOP: 2025/01/01 00:30:00
NAV FILE: brdc0010.25n                           OBS USED:  2900 /  3000   :  97%
ANT NAME: LEIGS15          NONE                QUALITY IND.  19.70/ 20.36
ARP HEIGHT: 2.000                         NORMALIZED RMS:        0.324
 REF FRAME: NAD_83(2011)(EPOCH:2010.0000)              ITRF2014 (EPOCH:2025.00000)
       LAT:   36  5 30.00000      0.007(m)        36  5 30.02000      0.007(m)
     W LON:   94 10  0.00000      0.008(m)        94 10  0.04000      0.008(m)
    EL HGT:          350.000(m)   0.023(m)               348.800(m)   0.023(m)
 ORTHO HGT:          378.100(m)   0.029(m) [NAVD88 (Computed using GEOID18)]
 NEAREST NGS PUBLISHED CONTROL POINT
 AA0000      TEST MARK                N360530. W0941000.       12.3
                              NGS OPUS-RS SOLUTION REPORT
RINEX FILE: test002b.25o                             TIME: 02:00:00 UTC
SOFTWARE: rsgps 1.38 RS292.prl 1.99.3               START: 2025/01/02 00:00:00
 REF FRAME: NAD_83(2011)(EPOCH:2010.0000)              ITRF2014 (EPOCH:2025.00000)
       LAT:   36  0  0.00000      0.010(m)        36  0  0.02000      0.010(m)
     W LON:   94  0  0.00000      0.010(m)        94  0  0.04000      0.010(m)
    EL HGT:          300.000(m)   0.030(m)               298.800(m)   0.030(m)
 ORTHO HGT:          328.000(m)   0.040(m) [NAVD88 (Computed using GEOID18)]
"""


def test_parse_two_reports():
    df = parse_reports(SAMPLE, "sample.txt")
    assert list(df.point_id) == ["TEST1", "test002b"]
    a = df.iloc[0]
    assert a.lat == pytest.approx(36 + 5 / 60 + 30 / 3600)
    assert a.lon == pytest.approx(-(94 + 10 / 60))
    assert a.ortho_h_m == 378.1 and a.sigma_ortho_m == 0.029
    assert a.ellipsoid_h_m == 350.0          # NAD83(2011) column, not ITRF
    assert a.geoid_model == "GEOID18" and a.nearest_ngs_pid == "AA0000"
    g = to_gcp_table(df)
    assert set(g.vertical_datum) == {"NAVD88"} and set(g.crs) == {"EPSG:6318"}
    assert g.survey_date.iloc[1] == "2025/01/02"
