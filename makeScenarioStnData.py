#!/usr/bin/env python

import sys
import time
import argparse
import numpy as np
import shapely as shp
from math import log10
import cartopy
from shapely.prepared import prep
from shapely.geometry import Point
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use('Agg')

import wrapOQ as woq


if __name__ == "__main__":
    import logging.config
    from DEFLOG import DEFLOG
    DEFLOG['handlers']['fileHandler']['filename'] = f'makeScenarioStnData_{time.strftime("%y%m%dT%H%M%S", time.gmtime(time.time()))}.log'
    logging.config.dictConfig(DEFLOG)

    # --------------------------------------------------------------------------
    # Minimal config dictionary
    # --------------------------------------------------------------------------
    parser = argparse.ArgumentParser(description='Make FinDer templates using ShakeMap/openquake')
    parser.add_argument('--gmpe', '-g', action='store', required=True, 
        dest='gmpeconf', help='GMPE configuration file')
    parser.add_argument('--event', '-e', action='store', required=True, 
        dest='evconf', help='Event configuration file')
    parser.add_argument('--calc', '-c', action='store', required=True, 
        dest='calcconf', help='Calculation configuration file')
    args = parser.parse_args()

    gmpeconf = woq.rdConfig(args.gmpeconf)
    evconf = woq.rdConfig(args.evconf)
    calcconf = woq.rdConfig(args.calcconf)

    if 'gmtype' in calcconf:
        if calcconf['gmtype'] in ['PGA', 'PGV']:
            imtstr = calcconf['gmtype'].upper()
        else:
            logging.critical(f'ground motion type {calcconf["gmtype"]} not supported')
            exit(1)
    else:
        logging.warning('defaulting ground motion type to PGA')
        imtstr = 'PGA'

    inStrikes = np.arange(0., 180., 15.).tolist()
    outStrikes = np.arange(0., 50., 15.).tolist()
    outStrikes.extend(np.arange(135., 230., 15.).tolist())
    outStrikes.extend(np.arange(315., 360., 15.).tolist())

    # Grid for event epicenters
    NZ_BB = [[-44.9, 165.4], [-38.0, 173.4], [-33.4, 171.0], [-33.4, 174.0], [-37.0, 179.6], 
            [-39.5, 179.6], [-48.1, 169.4], [-48.1, 165.4], [-44.9, 165.4]]
    NZbounds = [-48., -33.0, 165.5, 180.0]
    dDeg = 0.5
    glats = []
    glons = []
    poly = shp.Polygon([(x[1], x[0]) for x in NZ_BB])
    for lat in np.arange(NZbounds[0], NZbounds[1], dDeg):
        for lon in np.arange(NZbounds[2], NZbounds[3], dDeg):
            if poly.contains(shp.Point(lon, lat)):
                glats.append(lat)
                glons.append(lon)
    land10m = cartopy.feature.NaturalEarthFeature('physical', 'land', '10m')
    extents = (NZbounds[2], NZbounds[3], NZbounds[0], NZbounds[1])
    land_polygons_raw = list(land10m.intersecting_geometries(extents))
    land_polygons = [prep(x) for x in land_polygons_raw]
    inNZ = [(x,y) for x,y in zip(glons, glats) if any([lp.contains(Point(x,y)) for lp in land_polygons])]
    boolNZ = [True if any([lp.contains(Point(x,y)) for lp in land_polygons]) else False for x,y in zip(glons, glats)]
    outNZ = [(x,y) for x,y,inpoly in zip(glons, glats, boolNZ) if not inpoly]

    ### JADEBUG
    #plt.scatter([x[0] for x in outNZ], [x[1] for x in outNZ])
    #plt.savefig('offshore.png')
    #exit()
    ### JADEBUG

    fin = open(calcconf['points']['points_file'], 'r')
    lats = []
    lons = []
    stnnames = []
    for l in fin:
        fs = l.split()
        lons.append(float(fs[1]))
        lats.append(float(fs[0]))
        stnnames.append(fs[-1])
    fin.close() 

    # Loop over epicenters
    ### symmetric: all strikes and inNZ locations
    ### asymmetric: restrict to relevant strikes and outNZ locations
    for locs, strikes in zip([inNZ, outNZ], [inStrikes, outStrikes]):
        for loc in locs: 
            epilat = loc[1]
            epilon = loc[0]
            evconf['evloc']['centroid_lat'] = epilat
            evconf['evloc']['centroid_lon'] = epilon
            logging.info(f'Epicenter: {epilat:.6f} {epilon:.6f}')
            # Loop over strikes
            for strike in strikes:
                evconf['evmech']['strike'] = strike
                gm, _, _ = woq.computeGM(gmpeconf, evconf, calcconf)
                if gm is None:
                    logging.critical('computeGM failed')
                    exit()
                istrike = int(strike)  # strike is a float; %d truncated it, :d would raise
                logging.info(f'Strike: {istrike:d}')
                for mag in gm:
                    for centroid_lat, centroid_lon in gm[mag]:
                        logging.info(f'Mag: {mag:.3f}')
                        lmean_mgmpe, faultplane, rjb, _, _ = gm[mag][(centroid_lat, centroid_lon)]
                        maxpga = max(lmean_mgmpe)
                        logging.info(f'Max PGA: {maxpga:.4f}')
                        if maxpga < log10(2.):
                            continue
                        oname = f'data_0_{imtstr}_{epilat:.2f}_{epilon:.2f}_{mag:.3f}_{istrike:03d}'
                        fout = open(oname, 'w')
                        fout.write(f'#  {epilat:.4f}  {epilon:.4f}  {mag:.3f}  {istrike:03d}\n')
                        for pga, lat, lon, stnn in zip(lmean_mgmpe, lats, lons, stnnames):
        #                    fout.write(f'{lat:.5f} {lon:.5f} {stnn} {pga:.5f}\n')
                            fout.write(f'{lat:.5f} {lon:.5f} {pga:.5f}\n')
                        fout.close()
                        # write data to file
                        if calcconf['plots']:
                            flat = []
                            flon = []
                            for x in [faultplane.top_left, faultplane.top_right, faultplane.bottom_right, 
                                    faultplane.bottom_left, faultplane.top_left]:
                                flat.append(x.latitude)
                                flon.append(x.longitude)
                            plt.scatter(lons, lats, c=lmean_mgmpe)
                            plt.plot(flon, flat)
                            plt.scatter(epilon, epilat, marker='*', s=80)
                            plt.colorbar()
                            plt.savefig(f'{oname}.png')
                            plt.close()

