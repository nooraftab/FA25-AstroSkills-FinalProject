
# Access astronomical databases
from pyvo import registry  # version >=1.6

import numpy as np
import os
# Coordinates manipulation
from astropy.coordinates import SkyCoord
from astropy.table import Table
# Sky visualization

# For plots
import matplotlib.pyplot as plt

from astroquery.xmatch import XMatch
import astropy.units as u
from astropy.table import vstack
from astropy.io import fits




def xmatch_with_allwise_and_2mass(tbl, CATALOGUE, radius_arcsec=6):
    ra_col = [c for c in tbl.colnames if c.lower() in ("_ra","raj2000", "ra", )][0]
    dec_col = [c for c in tbl.colnames if c.lower() in ( "_de", "dej2000", "dec",)][0]
    
    if CATALOGUE =='J/A+A/458/173':
        tbl = tbl[np.where(tbl['Class']=='Post-AGB')]
    elif CATALOGUE=='J/ApJS/211/15':
        tbl = tbl[np.where(tbl['OT']=='pA')]
    elif CATALOGUE=='J/MNRAS/357/732':
        tbl = tbl[np.where(tbl['Rem']=='')]
    elif CATALOGUE=='J/other/OEJV/149':
        tbl =tbl[np.where((tbl['l_max'] == '') & (tbl['l_min'] == '') &
                (tbl['u_max'] == '') & (tbl['u_min'] == ''))]
    elif CATALOGUE=='J/MNRAS/386/313':
        tbl = tbl[np.where(tbl['Vtype'] =='M')]

    if CATALOGUE=='J/ApJ/565/511':
        is_CV_table = True
    else:
        is_CV_table=False
        
    # Crossmatch to WISE+2MASS
    result2 = XMatch.query(
        cat1=tbl,
        cat2='vizier:II/328/allwise',   # AllWISE
        max_distance=radius_arcsec * u.arcsec,
        colRA1=ra_col,
        colDec1=dec_col
    )
    
    print(result2[0])
    sn_min=2
    max_err = 1.086 / sn_min
    if not is_CV_table:
        phot_mask = (
            # AllWISE
            np.isfinite(result2['W1mag']) & (result2['e_W1mag'] < max_err) &
            np.isfinite(result2['W2mag']) & (result2['e_W2mag'] < max_err) &
            np.isfinite(result2['W3mag']) & (result2['e_W3mag'] < max_err) &
            np.isfinite(result2['W4mag']) & (result2['e_W4mag'] < max_err) &
            # 2MASS
            np.isfinite(result2['Jmag']) & (result2['e_Jmag'] < max_err) &
            np.isfinite(result2['Hmag']) & (result2['e_Hmag'] < max_err) &
            np.isfinite(result2['Kmag']) & (result2['e_Kmag'] < max_err)
        )
    else:
        # for CVs, just require finite mags (no cut on upper limit) - see Akras+2019
        phot_mask = (
            np.isfinite(result2['W1mag']) &
            np.isfinite(result2['W2mag']) &
            np.isfinite(result2['W3mag']) &
            np.isfinite(result2['W4mag']) &
            np.isfinite(result2['Jmag']) &
            np.isfinite(result2['Hmag']) &
            np.isfinite(result2['Kmag'])
        )

    filtered_result = result2[np.where(phot_mask)]
    
    print(f"Matches with photometry in both catalogs: {len(filtered_result)}")
    return filtered_result

def get_cat_from_vizier(CATALOGUE, subtable=None):
    catalogue_ivoid = f"ivo://CDS.VizieR/{CATALOGUE}"

    # query VO registry
    voresource = registry.search(ivoid=catalogue_ivoid)[0]
    # list tables
    tables = voresource.get_tables()
    tables_names = list(tables.keys())
    print(tables_names)
    if subtable is None:
        first_table_name = tables_names[0]
    else:
        first_table_name = subtable
    # query TAP
    tap_service = voresource.get_service("tap")
    tap_records = tap_service.search(f'SELECT * FROM "{first_table_name}"')
    tbl = tap_records.to_table()
    
    tbl_matched = xmatch_with_allwise_and_2mass(tbl,CATALOGUE)

    return tbl_matched

def create_akras_catalog():
    # AeBe, CTT and WTT
    herbst_schevenko_1999 = 'J/AJ/118/1043'
    herbst_schevenko_1999_tbl = get_cat_from_vizier(herbst_schevenko_1999)

    # Planetary Nebulae
    pne = "J/MNRAS/357/732"
    pne_tbl = get_cat_from_vizier(pne)
    print(f'Total # of PNe = {len(pne_tbl)}')

    # Post-AGB
    akras_2017 = 'J/MNRAS/466/2948'
    akras_2017_tbl = get_cat_from_vizier(akras_2017)

    suarez_2006 = 'J/A+A/458/173'
    suarez_2006_tbl = get_cat_from_vizier(suarez_2006)

    yoon_2014 = 'J/ApJS/211/15'
    subtable = 'J/ApJS/211/15/stars'
    yoon_2014_tbl = get_cat_from_vizier(yoon_2014, subtable)

    post_agb_tbl = vstack([akras_2017_tbl, suarez_2006_tbl, yoon_2014_tbl])
    
    print(f'Total # of Post-AGB = {len(akras_2017_tbl) + len(suarez_2006_tbl) + len(yoon_2014_tbl)}')
    print(f'Total # of Post-AGB = {len(post_agb_tbl) }')

    # Wolf Rayet
    vanderhucht_2001 = 'III/215'
    vanderhucht_2001_tbl = get_cat_from_vizier(vanderhucht_2001)
    wr_tbl = vanderhucht_2001_tbl
    print(f'Total # of WR = {len(vanderhucht_2001_tbl) }')

    # Be
    chojnowski_2015 = 'J/AJ/149/7'
    chojnowski_2015_tbl = get_cat_from_vizier(chojnowski_2015)
    print(f'Total # of Be = {len(chojnowski_2015_tbl) }')
    be_tbl = chojnowski_2015_tbl

    # # Ae Be
    vieira_2003 = 'J/AJ/126/2971'
    vieira_2003_tbl = get_cat_from_vizier(vieira_2003)

    rodrigues_2009 = 'J/ApJ/698/2031'
    rodrigues_2009_tbl = get_cat_from_vizier(rodrigues_2009)

    herbst_schevenko_1999 = 'J/AJ/118/1043'
    subtable = 'J/AJ/118/1043/tables'
    herbst_schevenko_1999_tbl = get_cat_from_vizier(herbst_schevenko_1999, subtable)

    haebe_herbst_schevenko_1999_tbl = herbst_schevenko_1999_tbl[np.where(herbst_schevenko_1999_tbl['Type']=='HAeBe')]
    print(f'Total # of HeAe/Be = {len(vieira_2003_tbl) + len(rodrigues_2009_tbl) + len(haebe_herbst_schevenko_1999_tbl)}')
    haebe_tbl = vstack([vieira_2003_tbl, rodrigues_2009_tbl, haebe_herbst_schevenko_1999_tbl])

    # CV
    hoard_2002 = 'J/ApJ/565/511'
    hoard_2002_tbl = get_cat_from_vizier(hoard_2002)
    cv_tbl = hoard_2002_tbl
    print(f"Total # of CV = {len(hoard_2002_tbl)}")

    # Mira
    mira_2012 = 'J/other/OEJV/149'
    mira_2012_tbl = get_cat_from_vizier(mira_2012)

    whitelock_2009 = 'J/MNRAS/386/313'
    subtable = 'J/MNRAS/386/313/tablea3'
    whitelock_2009_tbl = get_cat_from_vizier(whitelock_2009, subtable)

    mira_tbl = vstack([mira_2012_tbl, whitelock_2009_tbl])
    print(f"Total # of Mira = {len(mira_2012_tbl) + len(whitelock_2009_tbl)}")

    # K giants
    carlberg_2011 = 'J/ApJ/732/39'
    carlberg_2011_tbl = get_cat_from_vizier(carlberg_2011)
    carlberg_2011_tbl = carlberg_2011_tbl[np.where(carlberg_2011_tbl['o_vsini'] >= 30)]

    gray_2016 = 'J/AJ/151/13'
    gray_2016_tbl = get_cat_from_vizier(gray_2016)  # may be large
    col = gray_2016_tbl['SpType']
    mask_k = np.char.startswith(col.astype(str), 'K')
    mask_giant_exact = (
        (np.char.find(col, 'III') > 0)  &       # has III
        (np.char.find(col, 'II-III') <= 0) &           # does NOT contain II
        (np.char.find(col, 'IV') <= 0)             # does NOT contain IV
    )
    mask_sn = gray_2016_tbl['S/N'] > 200
    kgiants_gray_2016_tbl = gray_2016_tbl[mask_k  & mask_giant_exact &  mask_sn  & ((gray_2016_tbl['Q'] == 'excel') | (gray_2016_tbl['Q'] == 'vgood') ) ]

    print(f"Total # of K giants = {len(carlberg_2011_tbl) + len(kgiants_gray_2016_tbl)}")
    kgiants_tbl = vstack([carlberg_2011_tbl, kgiants_gray_2016_tbl])

    # M giants
    tabur_2009 = 'J/MNRAS/400/1945'
    tabur_2009_tbl = get_cat_from_vizier(tabur_2009)

    col = gray_2016_tbl['SpType']
    mask_k = np.char.startswith(col.astype(str), 'M')
    mask_giant_exact = (
        (np.char.find(col, 'III') > 0) &         # has III
        (np.char.find(col, 'II-III') <= 0) &           # does NOT contain II
        (np.char.find(col, 'IV') <= 0)             # does NOT contain IV
    )
    mask_sn = gray_2016_tbl['S/N'] > 200
    mgiants_gray_2016_tbl = gray_2016_tbl[mask_k & mask_giant_exact  & ((gray_2016_tbl['Q'] == 'excel') | (gray_2016_tbl['Q'] == 'vgood') )  ]

    print(f"Total # of M giants = {len(tabur_2009_tbl) + len(mgiants_gray_2016_tbl)}")
    mgiants_tbl = vstack([tabur_2009_tbl, mgiants_gray_2016_tbl])

    # # Classical TT
    grankin_2007 = 'J/A+A/461/183'
    grankin_2007_tbl = get_cat_from_vizier(grankin_2007)

    france_2014 = 'J/ApJ/756/171'
    france_2014_tbl = get_cat_from_vizier(france_2014)

    galli_2015 = 'J/A+A/580/A26'
    galli_2015_tbl = get_cat_from_vizier(galli_2015)
    ctt_galli_2015_tbl = galli_2015_tbl[np.where(galli_2015_tbl['TTau'] == 'CTTS')]

    ctt_herbst_schevenko_1999_tbl = herbst_schevenko_1999_tbl[np.where(herbst_schevenko_1999_tbl['Type']=='CTT')]

    print(f"Total # of Classical TT = {len(grankin_2007_tbl) + len(france_2014_tbl) + len(ctt_herbst_schevenko_1999_tbl) + len(ctt_galli_2015_tbl)}")
    ctt_tbl = vstack([grankin_2007_tbl, france_2014_tbl, ctt_galli_2015_tbl, ctt_herbst_schevenko_1999_tbl])

    # Weak TT
    grankin_2008 = 'J/A+A/479/827'
    grankin_2008_tbl = get_cat_from_vizier(grankin_2008)

    cieza_2007 = 'J/ApJ/667/308'
    cieza_2007_tbl = get_cat_from_vizier(cieza_2007)

    wtt_galli_2015_tbl = galli_2015_tbl[np.where(galli_2015_tbl['TTau'] == 'WTTS')]

    wtt_herbst_schevenko_1999_tbl = herbst_schevenko_1999_tbl[np.where(herbst_schevenko_1999_tbl['Type']=='WTT')]
    print(f"Total # of Weak TT = {len(grankin_2008_tbl) + len(cieza_2007_tbl) + len(wtt_herbst_schevenko_1999_tbl) + len(wtt_galli_2015_tbl)}")
    wtt_tbl = vstack([grankin_2008_tbl, cieza_2007_tbl, wtt_galli_2015_tbl, wtt_herbst_schevenko_1999_tbl])

    # YSO
    rebull_2011 = 'J/ApJS/196/4'
    rebull_2011_tbl = get_cat_from_vizier(rebull_2011)
    rebull_2011_tbl = rebull_2011_tbl[np.where((rebull_2011_tbl['St'] == 'k') | (rebull_2011_tbl['St'] == 'n'))]

    harvey_2007 = 'J/ApJ/663/1149'
    subtable = 'J/ApJ/663/1149/yso'
    harvey_2007_tbl = get_cat_from_vizier(harvey_2007, subtable)
    harvey_2007_tbl = harvey_2007_tbl[harvey_2007_tbl['f_[HMH2007]'] == 'c']

    print(f"Total # of YSO = {len(rebull_2011_tbl) + len(harvey_2007_tbl)}")
    yso_tbl = vstack([rebull_2011_tbl, harvey_2007_tbl])

    # Galactic + EG SySts
    akras = 'J/ApJS/240/21'
    akras_tbl = get_cat_from_vizier(akras)
    print(f"Total # of SySts = {len(akras_tbl)}")


    # Example: J-H vs H-K
    datasets = [
        (pne_tbl, 'PNe', 'o', 'red'),
        (post_agb_tbl, 'Post-AGB', 's', 'orange'),
        (wr_tbl, 'WR', '^', 'purple'),
        (be_tbl, 'Be', 'D', 'blue'),
        (haebe_tbl, 'HAeBe', 'D', 'green'),
        (cv_tbl, 'CV', 'X', 'navyblue'),
        (mira_tbl, 'Mira', '*', 'darkorange'),
        (kgiants_tbl, 'K giants', 'v', 'green'),
        (mgiants_tbl, 'M giants', '>', 'darkgreen'),
        (ctt_tbl, 'CTTS', '*', 'cyan'),
        (wtt_tbl, 'WTTS', 'x', 'magenta'),
        (yso_tbl, 'YSO', 'P', 'brown'),
        (akras_tbl, 'SySt', 'h', 'pink')
    ]

    combining_tbls = []
    for tbl, label, _, _ in datasets:
        
        tbl['class'] = np.full(len(tbl),'',  dtype='<U5')
        tbl['subclass'] = np.full(len(tbl),label,  dtype='<U5')
        if label != 'SySt':
            tbl['class'] = 'Mimic'
        else:
            tbl['class'] = label
        tbl = tbl['RAJ2000', 'DEJ2000', 'class', 'subclass', 'W1mag', 'W2mag', 'W3mag', 'W4mag', 'Jmag', 'Hmag', 'Kmag']
        combining_tbls.append(tbl)

    combined_tbl = vstack(combining_tbls)

    print(f"Combined table length: {len(combined_tbl)}")
    # combined_tbl.show_in_browser(jsviewer=True)
    np.unique(combined_tbl['class'], return_counts=True)
    combined_tbl.write('mimics_and_systs.fits.gz', overwrite=True)
    return combined_tbl