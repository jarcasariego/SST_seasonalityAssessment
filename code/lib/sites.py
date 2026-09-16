"""
Site definitions shared by all pipeline scripts. Coordinates were verified
against the live OISST land-sea mask (lsmask.oisst.nc on the PSL THREDDS
server) before any data was downloaded -- see ../../output/decisions.md.
"""

# Site coordinates: nearest OISST 0.25-deg ocean grid-cell CENTER, lon in
# 0-360 convention (as required by the OISST grid).
SITES = {
    "FL_Keys_Upper":   dict(requested=(25.0, -80.4),  oisst=(25.125, 279.625),
                             land_frac_3x3=2 / 9, hemisphere="N", coraltemp=True),
    "FL_Keys_Lower":   dict(requested=(24.6, -81.4),  oisst=(24.625, 278.625),
                             land_frac_3x3=0 / 9, hemisphere="N", coraltemp=False),
    "Central_GBR":     dict(requested=(-18.5, 147.0), oisst=(-18.375, 147.125),
                             land_frac_3x3=0 / 9, hemisphere="S", coraltemp=False),
    "Southern_GBR":    dict(requested=(-23.4, 152.0), oisst=(-23.375, 152.125),
                             land_frac_3x3=0 / 9, hemisphere="S", coraltemp=False),
    "N_Red_Sea_Aqaba": dict(requested=(29.5, 34.9),   oisst=(29.375, 34.875),
                             land_frac_3x3=None, hemisphere="N", coraltemp=True,
                             note=("center pixel corrected from nominal (29.5,34.9), whose "
                                   "nearest OISST grid cell (29.625N,34.875E) is 100% land in "
                                   "the 0.25-deg mask, to the nearest verified open-water pixel "
                                   "~14 km south. 3x3 box is ~78% land here and is not used; "
                                   "single-pixel only for this site.")),
    "Central_Red_Sea": dict(requested=(22.3, 38.9),   oisst=(22.375, 38.875),
                             land_frac_3x3=1 / 9, hemisphere="N", coraltemp=False),
    "S_Red_Sea":       dict(requested=(16.5, 42.0),   oisst=(16.625, 42.125),
                             land_frac_3x3=0 / 9, hemisphere="N", coraltemp=False),
    "Palau":           dict(requested=(7.3, 134.5),   oisst=(7.375, 134.625),
                             land_frac_3x3=0 / 9, hemisphere="N", coraltemp=False),
    "Lord_Howe":       dict(requested=(-31.5, 159.1), oisst=(-31.375, 159.125),
                             land_frac_3x3=0 / 9, hemisphere="S", coraltemp=False),
}

OISST_STEP = 0.25
CORALTEMP_STEP = 0.05

# Analysis window: complete calendar years only. OISST v2.1 AVHRR-only
# record begins 1981-09-01 (verified), so 1981 is a partial year and 1982 is
# the first complete calendar year. 2026 is the current partial year.
FIRST_COMPLETE_YEAR = 1982
LAST_COMPLETE_YEAR = 2025

CORALTEMP_SITES = [name for name, cfg in SITES.items() if cfg["coraltemp"]]
